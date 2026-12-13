/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2026 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: GPL-2.0-or-later                                 */
/*----------------------------------------------------------------------------*/

#include "../offload/offload_library.h"
#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cublas_v2.h>
#include <cuda.h>
#include <cuda_runtime.h>

#if defined(_OMP_H)
#error "OpenMP should not be used in .cu files to accommodate HIP."
#endif

namespace {
constexpr int threads = 256;

template <class T> void check(T status) {
  if (status != 0) {
    fprintf(stderr, "Semilocal ECP device execution failed (status %d)\n",
            int(status));
    abort();
  }
}

struct Workspace {
  cudaStream_t stream;
  cublasHandle_t handle;
  int device;
  double *data = nullptr, *host = nullptr;
  size_t capacity = 0, staging = 0;
  bool pooled = false;
  Workspace() {
    check(cudaGetDevice(&device));
    check(cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking));
    check(cublasCreate(&handle));
    check(cublasSetStream(handle, stream));
#if CUDA_VERSION >= 11020
    int available = 0;
    check(cudaDeviceGetAttribute(&available, cudaDevAttrMemoryPoolsSupported,
                                 device));
    pooled = available != 0;
#endif
  }
  ~Workspace() {
    clear();
    cublasDestroy(handle);
    cudaStreamDestroy(stream);
  }
  cudaError_t allocate(double **ptr, size_t bytes) {
#if CUDA_VERSION >= 11020
    if (pooled)
      return cudaMallocAsync(ptr, bytes, stream);
#endif
    return cudaMalloc(ptr, bytes);
  }
  void release(double *ptr) {
#if CUDA_VERSION >= 11020
    if (pooled) {
      check(cudaFreeAsync(ptr, stream));
      return;
    }
#endif
    check(cudaFree(ptr));
  }
  void clear() {
    if (data)
      release(data);
    std::free(host);
    data = nullptr;
    host = nullptr;
    capacity = staging = 0;
  }
  // The host waits for each batch before recycling the buffers. Registering
  // short-lived staging memory here is more expensive than the copies.
  bool reserve(size_t words, size_t transfer) {
    if (words > capacity) {
      if (data)
        release(data);
      data = nullptr;
      capacity = 0;
      auto status = allocate(&data, words * sizeof(double));
      if (status == cudaErrorMemoryAllocation) {
        cudaGetLastError();
        return false;
      }
      check(status);
      capacity = words;
    }
    if (transfer > staging) {
      std::free(host);
      staging = 0;
      host = static_cast<double *>(std::malloc(transfer * sizeof(double)));
      if (!host)
        return false;
      staging = transfer;
    }
    return true;
  }
};

// Mirrors ecp_device_job in semilocal_ecp.F. Host pointers are valid only
// during the call. Matrix blocks never escape the owning OpenMP thread.
struct Job {
  int nr, nh, order, k, np, nangle, nterm, forces;
  const double *nodes, *weights, *exps, *angles;
  const int *columns, *terms;
  const double *coeff, *density;
  double *v, *gradient;
  size_t rows() const { return size_t(nr) * nh; }
  size_t square() const { return size_t(k) * k; }
  size_t radial_size() const { return size_t(np) * nr * (order + 1); }
  size_t input() const {
    return nr + (weights ? rows() : 0) + 2 * size_t(np) + nangle +
           4 * size_t(nterm) + (size_t(k) + 1 + 4 * size_t(nterm) + 1) / 2;
  }
};

thread_local Workspace *active = nullptr;

Workspace &workspace() {
  offload_activate_chosen_device();
  static thread_local Workspace work;
  active = &work;
  return work;
}
// Scaled modified spherical Bessel functions, including the Gaussian envelope.
template <bool semilocal>
__global__ void radial(double *out, int np, int nr, int order, const double *r,
                       const double *zeta) {
  int id = blockDim.x * blockIdx.x + threadIdx.x;
  if (id >= np * nr)
    return;
  int p = id / nr, q = id % nr;
  double z = zeta[2 * p], d = zeta[2 * p + 1], e = z * (r[q] - d) * (r[q] - d);
  double t = 2 * z * r[q] * d;
  double fac = (z <= 0 || (semilocal && e > 80))
                   ? 0
                   : (semilocal ? 12.56637061435917295385 : 1.) * exp(-e);
  double *f = out + p * nr * (order + 1) + q;
  if (fac == 0 || t == 0) {
    for (int l = 0; l <= order; l++)
      f[nr * l] = l == 0 ? fac : 0;
  } else if (t < fmin(600., fmax(6., 0.5 * order * (order + 1)))) {
    double seed = exp(-t);
    // Same positive downward recurrence as the CPU bessel_sequence.
    if (order >= 2 && t >= (order <= 24 ? 1.e-10 : 1.e-4)) {
      for (int l = 0; l < order; ++l)
        seed *= t / (2 * l + 3);
      double term = seed, high = seed, low = seed * (2 * order + 1);
      for (int k = 1; term > high * 2.220446049250313e-16; ++k) {
        term *= t * t / (2 * k * (2 * order + 2 * k + 1));
        high += term;
        low += term * (2 * order + 2 * k + 1);
      }
      const double inv = 1. / t;
      low *= inv;
      f[nr * order] = fac * high;
      f[nr * (order - 1)] = fac * low;
      for (int l = order - 1; l > 0; --l) {
        double next = high + (2 * l + 1) * inv * low;
        f[nr * (l - 1)] = fac * next;
        high = low;
        low = next;
      }
      return;
    }
    for (int l = 0; l <= order; l++) {
      double term = seed, s = seed;
      for (int k = 1; term > s * 2.220446049250313e-16; k++) {
        term *= t * t / (2 * k * (2 * l + 2 * k + 1));
        s += term;
      }
      f[nr * l] = fac * s;
      seed *= t / (2 * l + 3);
    }
  } else {
    double inv = 1. / t, u = exp(-2 * t), p0 = (1 - u) * 0.5 * inv,
           p1 = ((1 + u) * 0.5 - p0) * inv;
    f[0] = fac * p0;
    if (order)
      f[nr] = fac * p1;
    for (int l = 1; l < order; l++) {
      double p2 = p0 - (2 * l + 1) * inv * p1;
      f[(l + 1) * nr] = fac * p2;
      p0 = p1;
      p1 = p2;
    }
  }
}

// Consecutive rows vary in radius, then (l,m). Every column is one
// contracted basis fragment. The same transform gives all three derivatives.
template <bool forces, bool single_l>
__global__ void project(int nr, int nh, int order, int k, const double *nodes,
                        const double *weights, const double *ang,
                        const double *rad, const int *columns, const int *terms,
                        const double *coeff, double *p, double *wp, int l) {
  const int n = nr * (single_l ? 2 * l + 1 : nh);
  const int blocks = (n + threads - 1) / threads;
  const int j = blockIdx.x / blocks,
            row = (blockIdx.x % blocks) * threads + threadIdx.x;
  if (row >= n)
    return;
  const int q = row % nr, h = row / nr + (single_l ? l * l : 0);
  const int ell = single_l ? l : int(sqrtf(float(h)));
  double v = 0., dx = 0., dy = 0., dz = 0.;
  for (int i = columns[j]; i < columns[j + 1]; i++) {
    auto t = terms + 4 * i;
    const double *f = rad + t[0] * nr * (order + 1) + q;
    if (f[0] == 0.)
      continue;
    const double *a = ang + t[1] + h * t[2];
    double factor = 0.;
    // A monomial of degree d connects ell to ell+d, ell+d-2, ...
    const int top = ell + t[3];
    for (int l = max(ell - t[3], top & 1); l <= top; l += 2)
      factor += a[l * nh * t[2]] * f[l * nr];
    for (int power = 0; power < t[3]; power++)
      factor *= nodes[q];
    v += factor * coeff[4 * i];
    if (forces) {
      dx += factor * coeff[4 * i + 1];
      dy += factor * coeff[4 * i + 2];
      dz += factor * coeff[4 * i + 3];
    }
  }
  p[row + j * n] = v;
  if (!single_l)
    wp[row + j * n] = v * weights[row];
  if (forces) {
    p[row + (j + k) * n] = dx;
    p[row + (j + 2 * k) * n] = dy;
    p[row + (j + 3 * k) * n] = dz;
  }
}

__global__ void reduce_gradient(int n, int k, const double *p,
                                double *gradient) {
  p += size_t(blockIdx.y) * 4 * n * k;
  gradient += size_t(blockIdx.y) * 3 * k;
  __shared__ double sums[threads];
  int j = blockIdx.x / 3, a = blockIdx.x % 3;
  double s = 0.;
  for (int i = threadIdx.x; i < n; i += threads)
    s += p[i + (j + (a + 1) * k) * n] * p[i + j * n];
  sums[threadIdx.x] = s;
  __syncthreads();
  for (int offset = threads / 2; offset; offset /= 2) {
    if (threadIdx.x < offset)
      sums[threadIdx.x] += sums[threadIdx.x + offset];
    __syncthreads();
  }
  if (threadIdx.x == 0)
    gradient[3 * j + a] = sums[0];
}

// Pack irregular input sizes but keep the dense products in strided groups.
void pack(double *dst, const Job &job) {
  auto append = [&](const double *src, size_t n) {
    std::memcpy(dst, src, n * sizeof(double));
    dst += n;
  };
  append(job.nodes, job.nr);
  if (job.weights)
    append(job.weights, job.rows());
  append(job.exps, 2 * job.np);
  append(job.angles, job.nangle);
  append(job.coeff, 4 * job.nterm);
  auto col = reinterpret_cast<int *>(dst);
  std::memcpy(col, job.columns, (job.k + 1) * sizeof(int));
  std::memcpy(col + job.k + 1, job.terms, 4 * job.nterm * sizeof(int));
}

template <bool single_l = false>
void launch(Workspace &work, const Job &job, const double *nodes, double *f,
            double *p, double *wp, int l = 0) {
  const auto w = nodes + job.nr, z = w + (single_l ? 0 : job.rows()),
             ang = z + 2 * job.np, c = ang + job.nangle;
  const auto col = reinterpret_cast<const int *>(c + 4 * job.nterm);
  const auto terms = col + job.k + 1;
  radial<true><<<(size_t(job.np) * job.nr + threads - 1) / threads, threads, 0,
                 work.stream>>>(f, job.np, job.nr, job.order, nodes, z);
  check(cudaGetLastError());
  const size_t rows = single_l ? size_t(job.nr) * (2 * l + 1) : job.rows();
  int grid = job.k * ((rows + threads - 1) / threads);
  if (job.forces)
    project<true, single_l><<<grid, threads, 0, work.stream>>>(
        job.nr, job.nh, job.order, job.k, nodes, w, ang, f, col, terms, c, p,
        wp, l);
  else
    project<false, single_l><<<grid, threads, 0, work.stream>>>(
        job.nr, job.nh, job.order, job.k, nodes, w, ang, f, col, terms, c, p,
        wp, l);
  check(cudaGetLastError());
}

void products(Workspace &work, int n, int k, int count, int forces, double *p,
              const double *wp, const double *density, double *v,
              double *gradient) {
  const double one = 1., zero = 0.;
  const size_t nk = size_t(n) * k, kk = size_t(k) * k,
               stride = nk * (1 + 3 * forces);
  if (count == 1) {
    check(cublasDgemm(work.handle, CUBLAS_OP_T, CUBLAS_OP_N, k, k, n, &one, p,
                      n, wp, n, &zero, v, k));
    if (forces)
      check(cublasDgemm(work.handle, CUBLAS_OP_N, CUBLAS_OP_N, n, k, k, &one,
                        wp, n, density, k, &zero, p, n));
  } else {
    check(cublasDgemmStridedBatched(work.handle, CUBLAS_OP_T, CUBLAS_OP_N, k, k,
                                    n, &one, p, n, stride, wp, n, nk, &zero, v,
                                    k, kk, count));
    if (forces)
      check(cublasDgemmStridedBatched(work.handle, CUBLAS_OP_N, CUBLAS_OP_N, n,
                                      k, k, &one, wp, n, nk, density, k, kk,
                                      &zero, p, n, stride, count));
  }
  // Projection values are dead after P^T WP. Their storage now holds WP D.
  if (forces) {
    reduce_gradient<<<dim3(3 * k, count), threads, 0, work.stream>>>(n, k, p,
                                                                     gradient);
    check(cudaGetLastError());
  }
}
} // namespace

extern "C" void cp2k_ecp_release() {
  if (active)
    active->clear();
}

// Separable UPF projectors reduce over the radial coordinate *before*
// the angular product, in contrast to the semilocal P^T W P.
namespace {
__global__ void moments(int nr, int nb, int powers, const double *nodes,
                        const double *beta, const double *f, double *out) {
  __shared__ double sums[threads];
  int id = blockIdx.x, k = id % powers, channel = (id / powers) % nb;
  const double *row = f + size_t(id / (powers * nb)) * nr;
  double sum = 0.;
  for (int q = threadIdx.x; q < nr; q += threads) {
    double v = row[q];
    for (int i = 0; i < k; ++i)
      v *= nodes[q];
    sum += v * beta[channel * nr + q];
  }
  sums[threadIdx.x] = sum;
  __syncthreads();
  for (int stride = threads / 2; stride > 0; stride /= 2) {
    if (threadIdx.x < stride)
      sums[threadIdx.x] += sums[threadIdx.x + stride];
    __syncthreads();
  }
  if (threadIdx.x == 0)
    out[id] = sums[0];
}
} // namespace

extern "C" int cp2k_upf_moments(int nr, int nb, int np, int degree, int order,
                                double distance, const double *nodes,
                                const double *beta, const double *exponents,
                                double *out) {
  const size_t nf = size_t(np) * nr * (order + 1);
  const size_t input = size_t(nr) * (1 + nb) + 2 * np;
  const size_t output = size_t(np) * (order + 1) * nb * (degree + 1);
  if (!output || !nf || input > INT_MAX || nf > INT_MAX || output > INT_MAX ||
      !offload_get_device_count())
    return 0;
  auto &work = workspace();
  if (work.device != offload_get_chosen_device() ||
      !work.reserve(input + nf + output, input + output))
    return 0;
  std::memcpy(work.host, nodes, nr * sizeof(double));
  std::memcpy(work.host + nr, beta, nr * nb * sizeof(double));
  for (int i = 0; i < np; ++i) {
    work.host[input - 2 * np + 2 * i] = exponents[i];
    work.host[input - 2 * np + 2 * i + 1] = distance;
  }
  auto base = work.data, f = base + input, result = f + nf;
  check(cudaMemcpyAsync(base, work.host, input * sizeof(double),
                        cudaMemcpyHostToDevice, work.stream));
  radial<false>
      <<<(size_t(np) * nr + threads - 1) / threads, threads, 0, work.stream>>>(
          f, np, nr, order, base, base + input - 2 * np);
  check(cudaGetLastError());
  moments<<<output, threads, 0, work.stream>>>(nr, nb, degree + 1, base,
                                               base + nr, f, result);
  check(cudaGetLastError());
  check(cudaMemcpyAsync(work.host + input, result, output * sizeof(double),
                        cudaMemcpyDeviceToHost, work.stream));
  check(cudaStreamSynchronize(work.stream));
  std::memcpy(out, work.host + input, output * sizeof(double));
  return 1;
}

namespace {
// Apply O (the identity or an angular momentum generator) to the ket.
// On the bra use O^T, so one transposed GEMM gives the ket derivative.
// The two sets of moments are <phi|P> and <U phi|P> with half of the
// Hermitian double projection already folded into the latter metric.
__global__ void relativistic_operator(int nr, int nm, int na, int nc, int k,
                                      const double *metric, const double *scale,
                                      const double *op, const double *p,
                                      const double *mom, double *out) {
  const int id = blockIdx.x * blockDim.x + threadIdx.x;
  const int stride = nr * nm * k;
  if (id >= stride)
    return;
  const int q = id % nr, m = (id / nr) % nm, col = id / (nr * nm);
  const int axis = blockIdx.y;
  double sum = 0.;
  for (int t = 0; t < nm; ++t) {
    const double rotation = op[m + nm * (t + nm * axis)];
    if (rotation == 0.)
      continue;
    const int row = t + nm * col;
    double v = axis ? metric[q] * p[q + nr * row] : 0.;
    for (int i = 0; i < nc; ++i) {
      const double s = scale[i + (axis ? nc : 0)];
      if (s == 0.)
        continue;
      v += s * (metric[q + nr * (1 + nc + i)] * mom[row + nm * k * i] +
                metric[q + nr * (1 + i)] * mom[row + nm * k * (nc + i)]);
    }
    sum += rotation * v;
  }
  out[id + stride * axis] = (axis && col < na) ? -sum : sum;
}
} // namespace

extern "C" int cp2k_ecp_relativistic(const Job *job, int l, int na, int nc,
                                     const double *metric, const double *scale,
                                     const double *op, double *out) {
  const auto &j = *job;
  const int nr = j.nr, nm = 2 * l + 1, nb = j.k - na;
  const size_t n = size_t(nr) * nm, nk = n * j.k, ab = size_t(na) * nb;
  const size_t nw = size_t(nr) * (1 + 2 * size_t(nc)), ns = 2 * size_t(nc),
               no = 4 * size_t(nm) * nm, nmom = ns * nm * j.k;
  const size_t input = j.input() + nw + ns + no;
  const size_t output = ab * 4 * (j.forces ? 7 : 1);
  // Recycle radial intermediates once all AO projections are resident.
  const size_t words = input + output + nk * (j.forces ? 4 : 1) +
                       std::max(j.radial_size(), nmom + 4 * nk);
  if (!na || !nb || nk > INT_MAX / 4 || j.radial_size() > INT_MAX ||
      nw > INT_MAX || nmom > INT_MAX || output > INT_MAX)
    return 0;
  auto &work = workspace();
  if (work.device != offload_get_chosen_device() ||
      !work.reserve(words, input + output))
    return 0;
  pack(work.host, j);
  auto host = work.host + j.input();
  std::memcpy(host, metric, nw * sizeof(double));
  std::memcpy(host + nw, scale, ns * sizeof(double));
  std::memcpy(host + nw + ns, op, no * sizeof(double));
  auto base = work.data, weights = base + j.input(), v = base + input,
       p = v + output, f = p + nk * (j.forces ? 4 : 1), mom = f,
       rotated = mom + nmom;
  check(cudaMemcpyAsync(base, work.host, input * sizeof(double),
                        cudaMemcpyHostToDevice, work.stream));
  launch<true>(work, j, base, f, p, nullptr, l);

  const double one = 1., zero = 0.;
  check(cublasDgemm(work.handle, CUBLAS_OP_T, CUBLAS_OP_N, nm * j.k, 2 * nc, nr,
                    &one, p, nr, weights + nr, nr, &zero, mom, nm * j.k));
  relativistic_operator<<<dim3((nk + threads - 1) / threads, 4), threads, 0,
                          work.stream>>>(nr, nm, na, nc, j.k, weights,
                                         weights + nw, weights + nw + ns, p,
                                         mom, rotated);
  check(cudaGetLastError());
  for (int d = 0; d < (j.forces ? 7 : 1); ++d) {
    const bool ket = d > 3;
    const double *left = ket ? rotated : p + nk * d;
    const double *right = (ket ? p + nk * (d - 3) : rotated) + n * na;
    check(cublasDgemmStridedBatched(work.handle, CUBLAS_OP_T, CUBLAS_OP_N, na,
                                    nb, n, &one, left, n, ket ? nk : 0, right,
                                    n, ket ? 0 : nk, &zero, v + d * 4 * ab, na,
                                    ab, 4));
  }
  check(cudaMemcpyAsync(out, v, output * sizeof(double), cudaMemcpyDeviceToHost,
                        work.stream));
  check(cudaStreamSynchronize(work.stream));
  return 1;
}

extern "C" int cp2k_ecp_batch(int count, const Job *jobs) {
  if (count <= 0)
    return 1;
  auto &work = workspace();
  if (work.device != offload_get_chosen_device())
    return 0;
  const int forces = jobs[0].forces;
  size_t packed = 0, kk = 0, nk = 0, nf = 0, grad = 0;
  for (int i = 0; i < count; ++i) {
    const auto &j = jobs[i];
    if (j.forces != forces || j.rows() * j.k > INT_MAX / 4 ||
        j.radial_size() > INT_MAX || j.nterm > INT_MAX / 4)
      return 0;
    packed += j.input();
    kk += j.square();
    nk += j.rows() * j.k;
    nf = std::max(nf, j.radial_size());
    grad += 3 * j.k * forces;
  }
  const size_t input = packed + forces * kk, output = kk + grad;
  const size_t words = input + output + nf + nk * (2 + 3 * forces);
  // Only batch small products. Large centres already fill the device;
  // do not multiply their scratch requirement by the batch size.
  constexpr size_t batch_limit = (64U << 20) / sizeof(double);
  if (count > 1 && words > batch_limit) {
    for (int i = 0; i < count; ++i)
      if (!cp2k_ecp_batch(1, jobs + i))
        return 0;
    return 1;
  }
  if (!work.reserve(words, input + output))
    return 0;
  auto base = work.data, density = base + packed, v = base + input,
       gradient = v + kk;
  auto f = gradient + grad, wp = f + nf, p = wp + nk;
  size_t pos = 0, sq = 0;
  for (int i = 0; i < count; ++i) {
    const auto &j = jobs[i];
    pack(work.host + pos, j);
    if (forces)
      std::memcpy(work.host + packed + sq, j.density,
                  j.square() * sizeof(double));
    pos += j.input();
    sq += j.square();
  }
  check(cudaMemcpyAsync(base, work.host, input * sizeof(double),
                        cudaMemcpyHostToDevice, work.stream));
  pos = 0;
  sq = 0;
  size_t cols = 0, offset = 0;
  for (int i = 0; i < count;) {
    const auto &j = jobs[i];
    const size_t size = j.rows() * j.k, stride = size * (1 + 3 * forces);
    int group = 0;
    while (i + group < count && jobs[i + group].rows() == j.rows() &&
           jobs[i + group].k == j.k) {
      const auto &item = jobs[i + group];
      launch(work, item, base + pos, f,
             p + offset * (1 + 3 * forces) + group * stride,
             wp + offset + group * size);
      pos += item.input();
      ++group;
    }
    products(work, j.rows(), j.k, group, forces, p + offset * (1 + 3 * forces),
             wp + offset, density + sq * forces, v + sq,
             gradient + 3 * cols * forces);
    sq += group * j.square();
    offset += group * size;
    cols += group * j.k;
    i += group;
  }
  check(cudaMemcpyAsync(work.host + input, v, output * sizeof(double),
                        cudaMemcpyDeviceToHost, work.stream));
  check(cudaStreamSynchronize(work.stream));
  sq = cols = 0;
  for (int i = 0; i < count; ++i) {
    const auto &j = jobs[i];
    std::memcpy(j.v, work.host + input + sq, j.square() * sizeof(double));
    if (forces)
      std::memcpy(j.gradient, work.host + input + kk + 3 * cols,
                  3 * j.k * sizeof(double));
    sq += j.square();
    cols += j.k;
  }
  return 1;
}
