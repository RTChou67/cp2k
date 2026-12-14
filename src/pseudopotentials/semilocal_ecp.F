!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Scalar semilocal ECPs using the UPF angular expansion and radial quadrature.
! **************************************************************************************************
MODULE semilocal_ecp
   USE ai_cartesian_operators, ONLY: cartesian_ladder_map
   USE basis_set_types, ONLY: gto_basis_set_type
   USE external_potential_types, ONLY: sgp_potential_type
   USE kinds, ONLY: dp
#if defined(__OFFLOAD_CUDA)
   USE iso_c_binding, ONLY: c_int, c_ptr, c_loc, c_null_ptr
   USE offload_api, ONLY: offload_get_device_count
#endif
   USE mathconstants, ONLY: fourpi
   USE mathlib, ONLY: gauss_legendre
   USE orbital_pointers, ONLY: indco, &
                               ncoset
   USE upf_projector_integrals, ONLY: bessel_sequence, projector_angular_factors, &
                                      upf_projector_angular_init, &
                                      upf_projector_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'semilocal_ecp'

   TYPE :: radial_channel
      INTEGER, ALLOCATABLE :: pick(:)
      REAL(dp), ALLOCATABLE :: metric(:, :)
   END TYPE radial_channel

   TYPE, PUBLIC :: ecp_plan
      TYPE(radial_channel), ALLOCATABLE :: channels(:)
      TYPE(upf_projector_type) :: angular
      REAL(dp), ALLOCATABLE :: x(:), w(:)
      REAL(dp), ALLOCATABLE :: nodes(:), metric(:, :)
      REAL(dp) :: radius = 0.0_dp, max_width = 0.0_dp, cutoff = 0.0_dp
      LOGICAL :: ready = .FALSE., use_device = .FALSE.
   END TYPE ecp_plan
   ! Only the displacement and angular degrees enter these two projections.
   TYPE image_projection
      REAL(dp) :: r(3) = 0.0_dp
      REAL(dp), ALLOCATABLE :: angular(:, :, :), shift(:, :)
   END TYPE image_projection

   TYPE, PUBLIC :: ecp_cache
      TYPE(image_projection), ALLOCATABLE :: images(:)
   END TYPE ecp_cache

   TYPE, PUBLIC :: ecp_work
      REAL(dp), ALLOCATABLE :: panel(:), primitive(:)
   END TYPE ecp_work

   TYPE primitive_group
      INTEGER :: iset = 0, first = 0, last = 0, start = 0, nsgf = 0, offset = 0
      REAL(dp) :: radius = 0.0_dp
      REAL(dp), ALLOCATABLE :: coeff(:, :, :, :)
   END TYPE primitive_group

   TYPE, PUBLIC :: ecp_neighbour
      INTEGER :: atom = 0, image(3) = 0
      REAL(dp) :: r(3) = 0.0_dp, gradient(3) = 0.0_dp, displacement(3) = 0.0_dp
      TYPE(gto_basis_set_type), POINTER :: basis => NULL()
      INTEGER, ALLOCATABLE :: split(:, :)
      TYPE(primitive_group), ALLOCATABLE :: groups(:)
      REAL(dp), ALLOCATABLE :: angular(:, :, :), shift(:, :)
      REAL(dp) :: dist = 0.0_dp
   END TYPE ecp_neighbour

   TYPE ecp_edge
      INTEGER :: a = 0, b = 0
      REAL(dp) :: distance = 0.0_dp
      REAL(dp), POINTER :: h(:, :) => NULL(), density(:, :) => NULL()
      REAL(dp), POINTER :: hy(:, :) => NULL(), hz(:, :) => NULL()
   END TYPE ecp_edge

   TYPE, PUBLIC :: ecp_center
      INTEGER :: kind = 0, count = 0, npair = 0
      TYPE(ecp_neighbour), ALLOCATABLE :: sites(:)
      TYPE(ecp_edge), ALLOCATABLE :: pairs(:)
   END TYPE ecp_center

   TYPE, PUBLIC :: ecp_request
      TYPE(ecp_center), POINTER :: center => NULL()
      TYPE(ecp_plan), POINTER :: plan => NULL()
      TYPE(sgp_potential_type), POINTER :: pot => NULL()
      TYPE(ecp_cache), POINTER :: cache => NULL()
      REAL(dp) :: energy = 0.0_dp
   END TYPE ecp_request

   TYPE ecp_packet
      REAL(dp), ALLOCATABLE :: nodes(:), quadrature(:, :)
#if defined(__OFFLOAD_CUDA)
      REAL(dp), ALLOCATABLE :: angles(:), coeff(:, :), d(:, :), exps(:, :), gradient(:, :), v(:, :), weights(:)
      INTEGER(c_int), ALLOCATABLE :: columns(:), terms(:, :)
#endif
   END TYPE ecp_packet

   INTERFACE
      SUBROUTINE dgeqp3(m, n, a, lda, jpvt, tau, work, lwork, info)
         IMPORT :: dp
         INTEGER, INTENT(IN) :: m, n, lda, lwork
         INTEGER, INTENT(INOUT) :: jpvt(*)
         INTEGER, INTENT(OUT) :: info
         REAL(dp), INTENT(INOUT) :: a(lda, *)
         REAL(dp), INTENT(OUT) :: tau(*), work(*)
      END SUBROUTINE dgeqp3
   END INTERFACE

#if defined(__OFFLOAD_CUDA)
   TYPE, BIND(C) :: ecp_device_job
      INTEGER(c_int) :: nr, nh, order, k, np, nangle, nterm, forces
      TYPE(c_ptr) :: nodes, weights, exps, angles, columns, terms, coeff, density, v, gradient
   END TYPE ecp_device_job
   INTERFACE
      INTEGER(c_int) FUNCTION device(count, jobs) BIND(C, name="cp2k_ecp_batch")
         IMPORT :: c_int, ecp_device_job
         INTEGER(c_int), VALUE :: count
         TYPE(ecp_device_job), INTENT(IN) :: jobs(*)
      END FUNCTION device
      SUBROUTINE release_workspace() BIND(C, name="cp2k_ecp_release")
      END SUBROUTINE release_workspace
   END INTERFACE
#endif
   PUBLIC :: ecp_batch, ecp_release
   PUBLIC :: ecp_compress
   PUBLIC :: ecp_project_basis
#if defined(__OFFLOAD_CUDA)
   PUBLIC :: ecp_rel_device
#endif
   PUBLIC :: ecp_init, ecp_collect, ecp_evaluate, ecp_prefer_device, ecp_cost, ecp_store_projection

CONTAINS

! **************************************************************************************************
!> \brief Prepare read-only angular data and a Gauss rule before entering OpenMP.
!> \param plan Data for one kind.
!> \param pot Semilocal Gaussian potential.
!> \param degree Maximum AO degree including derivatives.
!> \param tolerance Panel error per unit width and polynomial envelope, before screening and rounding.
!> \param prepare_forces Include the next angular order for later reuse in derivatives.
! **************************************************************************************************
   SUBROUTINE ecp_init(plan, pot, degree, tolerance, prepare_forces)
      TYPE(ecp_plan), INTENT(OUT)                        :: plan
      TYPE(sgp_potential_type), INTENT(IN)               :: pot
      INTEGER, INTENT(IN)                                :: degree
      REAL(dp), INTENT(IN), OPTIONAL                     :: tolerance
      LOGICAL, INTENT(IN), OPTIONAL                      :: prepare_forces

      INTEGER                                            :: angular_degree, j, l, m, nq, power
      REAL(dp)                                           :: budget, eps, lo, rho

      IF (.NOT. pot%ecp_semi_local) RETURN
      CPASSERT(pot%sl_lmax >= -1 .AND. pot%sl_lmax <= UBOUND(pot%npot, 1))
      lo = HUGE(1.0_dp)
      power = 0
      DO l = 0, pot%sl_lmax
         DO j = 1, pot%npot(l)
            IF (pot%apot(j, l) == 0.0_dp) CYCLE
            ! Each smooth AO projection vanishes as r**l at the origin.
            IF (pot%nrpot(j, l) < -2*l) THEN
               CPABORT("Nonintegrable radial power in semilocal ECP")
            END IF
            IF (.NOT. (pot%bpot(j, l) > 0.0_dp)) THEN
               CPABORT("Semilocal ECP requires positive Gaussian exponents")
            END IF
            lo = MIN(lo, pot%bpot(j, l))
            power = MAX(power, pot%nrpot(j, l))
         END DO
      END DO
      ! Local-only ECPs and zero placeholder channels have nothing to collect.
      IF (lo == HUGE(lo)) RETURN
      ! The energy and its derivative must use the same radial rule.
      angular_degree = degree
      IF (PRESENT(prepare_forces)) THEN
         IF (prepare_forces) angular_degree = degree + 1
      END IF

      ! At fixed bra and ket directions the radial integrand is a polynomial
      ! times a Gaussian of exponent gamma. A rule with nq nodes integrates
      ! that polynomial times the first m Chebyshev modes exactly. On the
      ! Bernstein ellipse of radius rho the Gaussian modulus is at most
      ! exp(gamma*(h*(rho-1/rho)/4)**2), h being the panel width. Bound its
      ! remaining modes by a geometric series, counting both the integral
      ! and the positive quadrature. This controls the absolute panel error
      ! in units of h*max|polynomial|, not the relative error after cancellation.
      eps = 1.0e-14_dp
      IF (PRESENT(tolerance)) eps = tolerance
      CPASSERT(eps >= EPSILON(1.0_dp) .AND. eps < 1.0_dp)
      nq = MAX(20, angular_degree + (power + 1)/2 + 16)
      m = 2*nq - 2*angular_degree - power
      rho = 4.0_dp
      budget = m*LOG(rho) + LOG(eps*(1.0_dp - 1.0_dp/rho)/4.0_dp)
      plan%max_width = 4.0_dp*SQRT(budget)/(rho - 1.0_dp/rho)
      plan%cutoff = 80.0_dp + 4*angular_degree + 2*power
      plan%radius = SQRT(plan%cutoff/lo)
      ALLOCATE (plan%x(nq), plan%w(nq))
      CALL upf_projector_angular_init([(l, l=0, pot%sl_lmax)], angular_degree, plan%angular)
      CALL gauss_legendre(nq, plan%x, plan%w)
#if defined(__OFFLOAD_CUDA)
      plan%use_device = offload_get_device_count() > 0
#endif
      plan%ready = .TRUE.
   END SUBROUTINE ecp_init

! **************************************************************************************************
!> \brief Register a basis atom relative to the potential centre in its home cell.
!> \param center Rank-local collection of pairs involving this potential.
!> \param atom Atom index.
!> \param image Cell of the potential relative to this basis atom.
!> \param r Displacement from the atom to the potential.
!> \param basis Orbital basis (lives until all centres have been assembled).
!> \param index_ Index of this periodic image in the centre's list.
! **************************************************************************************************
   SUBROUTINE add_site(center, atom, image, r, basis, index_)
      TYPE(ecp_center), INTENT(INOUT)                    :: center
      INTEGER, INTENT(IN)                                :: atom, image(3)
      REAL(dp), INTENT(IN)                               :: r(3)
      TYPE(gto_basis_set_type), INTENT(IN), TARGET       :: basis
      INTEGER, INTENT(OUT)                               :: index_

      TYPE(ecp_neighbour), ALLOCATABLE                   :: tmp(:)

      DO index_ = 1, center%count
         IF (center%sites(index_)%atom /= atom) CYCLE
         IF (ALL(center%sites(index_)%image == image)) RETURN
      END DO
      IF (index_ > SIZE(center%sites)) THEN
         ALLOCATE (tmp(2*center%count))
         tmp(:center%count) = center%sites
         CALL MOVE_ALLOC(tmp, center%sites)
      END IF
      center%count = index_
      ASSOCIATE (site => center%sites(index_))
         site%atom = atom
         site%image = image
         site%r = r
         site%dist = NORM2(r)
         site%basis => basis
         site%gradient = 0.0_dp
      END ASSOCIATE
   END SUBROUTINE add_site

! **************************************************************************************************
!> \brief Keep only the pairs owned by this rank. Never infer pairs from proximity to C.
!> \param center Potential centre, one per atom on this rank.
!> \param kind Kind of the potential.
!> \param atoms Local pair in neighbour-list order.
!> \param cell Image of B relative to A.
!> \param image Image of C relative to A.
!> \param rac Displacement A to C.
!> \param rbc Displacement B to C.
!> \param dab Distance between A and B.
!> \param a Basis on A.
!> \param b Basis on B.
!> \param h Hamiltonian block in canonical atom order.
!> \param density Density block in the same order, if present.
!> \param hy Second response block (h holds the first).
!> \param hz Third response block.
!> \param disp_a Displacement of A relative to C.
!> \param disp_b Displacement of B relative to C.
! **************************************************************************************************
   SUBROUTINE ecp_collect(center, kind, atoms, cell, image, rac, rbc, dab, a, b, h, density, hy, hz, disp_a, disp_b)
      TYPE(ecp_center), INTENT(INOUT)                    :: center
      INTEGER, INTENT(IN)                                :: kind, atoms(2), cell(3), image(3)
      REAL(dp), INTENT(IN)                               :: rac(3), rbc(3), dab
      TYPE(gto_basis_set_type), INTENT(IN), TARGET       :: a, b
      REAL(dp), INTENT(IN), POINTER                      :: h(:, :), density(:, :)
      REAL(dp), INTENT(IN), OPTIONAL, POINTER            :: hy(:, :), hz(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: disp_a(3), disp_b(3)

      INTEGER                                            :: left, right
      TYPE(ecp_edge), ALLOCATABLE                        :: tmp(:)

      IF (.NOT. ALLOCATED(center%pairs)) THEN
         center%kind = kind
         ALLOCATE (center%pairs(1), center%sites(2))
      ELSE IF (center%npair == SIZE(center%pairs)) THEN
         ALLOCATE (tmp(2*center%npair))
         tmp(:center%npair) = center%pairs
         CALL MOVE_ALLOC(tmp, center%pairs)
      END IF
      center%npair = center%npair + 1
      CALL add_site(center, atoms(1), image, rac, a, left)
      CALL add_site(center, atoms(2), image - cell, rbc, b, right)
      ASSOCIATE (pair => center%pairs(center%npair))
         pair%a = left
         pair%b = right
         pair%distance = dab
         pair%h => h
         pair%density => density
         IF (PRESENT(hy)) THEN
            CPASSERT(PRESENT(hz) .AND. PRESENT(disp_a) .AND. PRESENT(disp_b))
            pair%hy => hy
            pair%hz => hz
            center%sites(left)%displacement = disp_a
            center%sites(right)%displacement = disp_b
         END IF
      END ASSOCIATE
   END SUBROUTINE ecp_collect

! **************************************************************************************************
!> \brief Estimate whether the rank-local centre products amortise device setup and transfers.
!> \param centers Collected pairs with unique orbital images for each potential centre.
!> \param plans Angular channels of each potential kind.
!> \param workers Actual number of threads sharing the centre loop.
!> \return Whether to try device integration if a device is available.
! **************************************************************************************************
   PURE LOGICAL FUNCTION ecp_prefer_device(centers, plans, workers)
      TYPE(ecp_center), INTENT(IN)                       :: centers(:)
      TYPE(ecp_plan), INTENT(IN)                         :: plans(:)
      INTEGER, INTENT(IN)                                :: workers

      REAL(dp), PARAMETER                                :: crossover = 2.0_dp**21

      INTEGER                                            :: c
      REAL(dp)                                           :: largest, total, work

! Approximate dense product entries per worker, excluding the radial
! dimension. The crossover is a performance hint, not a memory limit.

      largest = 0.0_dp
      total = 0.0_dp
      DO c = 1, SIZE(centers)
         IF (centers(c)%npair == 0) CYCLE
         work = ecp_cost(centers(c), plans(centers(c)%kind))
         largest = MAX(largest, work)
         total = total + work
      END DO
      ! A centre is indivisible in the dynamic OpenMP loop.
      ecp_prefer_device = MAX(largest, total/workers) >= crossover
   END FUNCTION ecp_prefer_device

! **************************************************************************************************
!> \brief Estimate the relative cost of a centre before splitting screened basis sets.
!> \param center Rank-local orbital images and pairs.
!> \param plan Angular and radial integration plan for this kind.
!> \return Approximate number of dense product entries per radial point.
! **************************************************************************************************
   PURE REAL(dp) FUNCTION ecp_cost(center, plan)
      TYPE(ecp_center), INTENT(IN)                       :: center
      TYPE(ecp_plan), INTENT(IN)                         :: plan

      INTEGER                                            :: i
      REAL(dp)                                           :: width

      width = 0.0_dp
      DO i = 1, center%count
         width = width + center%sites(i)%basis%nsgf
      END DO
      ecp_cost = plan%angular%nproj*width**2
   END FUNCTION ecp_cost

! **************************************************************************************************
!> \brief Split consecutive primitives only where a partner distinguishes them.
!> \param a First basis image.
!> \param b Second basis image.
!> \param dab Pair distance.
! **************************************************************************************************
   SUBROUTINE mark_boundaries(a, b, dab)
      TYPE(ecp_neighbour), INTENT(INOUT)                 :: a, b
      REAL(dp), INTENT(IN)                               :: dab

      INTEGER                                            :: ia, ib, ip, jp
      LOGICAL                                            :: keep

      ASSOCIATE (ba => a%basis, bb => b%basis)
         DO ib = 1, bb%nset
            DO ia = 1, ba%nset
               IF (ba%set_radius(ia) + bb%set_radius(ib) < dab) CYCLE
               DO jp = 1, bb%npgf(ib)
                  IF (b%split(jp, ib) < 0) CYCLE
                  DO ip = 1, ba%npgf(ia)
                     IF (a%split(ip, ia) < 0) CYCLE
                     keep = ba%pgf_radius(ip, ia) + bb%pgf_radius(jp, ib) >= dab
                     IF (ip > 1) THEN
                        IF (keep .NEQV. (ba%pgf_radius(ip - 1, ia) + bb%pgf_radius(jp, ib) >= dab)) a%split(ip, ia) = 1
                     END IF
                     IF (jp > 1) THEN
                        IF (keep .NEQV. (ba%pgf_radius(ip, ia) + bb%pgf_radius(jp - 1, ib) >= dab)) b%split(jp, ib) = 1
                     END IF
                  END DO
               END DO
            END DO
         END DO
      END ASSOCIATE
   END SUBROUTINE mark_boundaries

! **************************************************************************************************
!> \brief Build compact groups that may be contracted before the radial product.
!> \param site Basis image.
!> \param plan Angular expansion at this centre.
!> \param extra One additional degree for forces.
! **************************************************************************************************
   SUBROUTINE prepare_site(site, plan, extra)
      TYPE(ecp_neighbour), INTENT(INOUT)                 :: site
      TYPE(ecp_plan), INTENT(IN)                         :: plan
      INTEGER, INTENT(IN)                                :: extra

      INTEGER                                            :: degree, i, ip, iset

      ASSOCIATE (basis => site%basis)
         degree = MAXVAL(basis%lmax(:basis%nset)) + extra
         IF (.NOT. ALLOCATED(site%angular)) THEN
            CALL projector_angular_factors(plan%angular, degree, site%r, site%angular, site%shift)
         END IF
         ALLOCATE (site%groups(COUNT(site%split == 1)))
         i = 0
         DO iset = 1, basis%nset
            DO ip = 1, basis%npgf(iset)
               IF (site%split(ip, iset) < 0) CYCLE
               IF (site%split(ip, iset) == 1) THEN
                  i = i + 1
                  site%groups(i) = primitive_group(iset, ip, ip, basis%first_sgf(1, iset), &
                                                   basis%nsgf_set(iset), -1, basis%pgf_radius(ip, iset))
               END IF
               site%groups(i)%last = ip
            END DO
         END DO
      END ASSOCIATE
      DEALLOCATE (site%split)
   END SUBROUTINE prepare_site

   ! The force pass may collect images in a different order. Only reuse
   ! geometric factors, never basis, density or matrix block pointers.
! **************************************************************************************************
!> \brief Take ownership of cached angular projections for matching periodic images.
!> \param cache Geometry-only projections indexed by orbital image.
!> \param center Rank-local orbital images and pairs.
!> \param plan Angular and radial integration plan for this kind.
!> \param forces Include first derivatives of the projectors.
! **************************************************************************************************
   SUBROUTINE load_projection(cache, center, plan, forces)
      TYPE(ecp_cache), INTENT(INOUT)                     :: cache
      TYPE(ecp_center), INTENT(INOUT)                    :: center
      TYPE(ecp_plan), INTENT(IN)                         :: plan
      LOGICAL, INTENT(IN)                                :: forces

      INTEGER                                            :: degree, i, j

      DO i = 1, center%count
         ASSOCIATE (site => center%sites(i), basis => center%sites(i)%basis)
            degree = MIN(MAXVAL(basis%lmax(:basis%nset)) + 1, plan%angular%degree)
            IF (ALLOCATED(cache%images)) THEN
               DO j = 1, SIZE(cache%images)
                  ASSOCIATE (image => cache%images(j))
                     IF (.NOT. ALLOCATED(image%angular)) CYCLE
                     IF (ANY(image%r /= site%r)) CYCLE
                     IF (SIZE(image%angular, 1) /= ncoset(degree)) CYCLE
                     IF (SIZE(image%angular, 2) /= plan%angular%nproj) CYCLE
                     CALL MOVE_ALLOC(image%angular, site%angular)
                     CALL MOVE_ALLOC(image%shift, site%shift)
                     EXIT
                  END ASSOCIATE
               END DO
            END IF
            IF (.NOT. forces .AND. .NOT. ALLOCATED(site%angular)) THEN
               CALL projector_angular_factors(plan%angular, degree, site%r, site%angular, site%shift)
            END IF
         END ASSOCIATE
      END DO
      IF (ALLOCATED(cache%images)) DEALLOCATE (cache%images)
   END SUBROUTINE load_projection

! **************************************************************************************************
!> \brief Retain only immutable geometry data for the subsequent force calculation.
!> \param cache Geometry-only projections indexed by orbital image.
!> \param center Rank-local orbital images and pairs.
! **************************************************************************************************
   SUBROUTINE ecp_store_projection(cache, center)
      TYPE(ecp_cache), INTENT(OUT)                       :: cache
      TYPE(ecp_center), INTENT(INOUT)                    :: center

      INTEGER                                            :: i

      ALLOCATE (cache%images(center%count))
      DO i = 1, center%count
         ASSOCIATE (image => cache%images(i), site => center%sites(i))
            image%r = site%r
            CALL MOVE_ALLOC(site%angular, image%angular)
            CALL MOVE_ALLOC(site%shift, image%shift)
         END ASSOCIATE
      END DO
   END SUBROUTINE ecp_store_projection

! **************************************************************************************************
!> \brief Test whether the primitive can contribute anywhere on this interval.
!> \param z Gaussian exponent.
!> \param d Distance from the potential.
!> \param lo Left endpoint.
!> \param hi Right endpoint.
!> \return True within the Gaussian tail cutoff.
! **************************************************************************************************
   ELEMENTAL LOGICAL FUNCTION active(z, d, lo, hi)
      REAL(dp), INTENT(IN)                               :: z, d, lo, hi

      active = z*MAX(0.0_dp, d - hi, lo - d)**2 <= 80.0_dp
   END FUNCTION active

! **************************************************************************************************
!> \brief Limit a shared panel by all active ECP and AO Gaussian products.
!> \param center Sites contributing to one ECP centre.
!> \param plan Rule and error budget.
!> \param pot Semilocal Gaussian potential.
!> \param lo Left endpoint.
!> \return Right endpoint.
! **************************************************************************************************
   REAL(dp) FUNCTION panel_end(center, plan, pot, lo) RESULT(hi)
      TYPE(ecp_center), INTENT(IN)                       :: center
      TYPE(ecp_plan), INTENT(IN)                         :: plan
      TYPE(sgp_potential_type), INTENT(IN)               :: pot
      REAL(dp), INTENT(IN)                               :: lo

      INTEGER                                            :: g, i, ip, j, l
      REAL(dp)                                           :: beta, reach, width, z

      beta = 0.0_dp
      DO l = 0, pot%sl_lmax
         DO j = 1, pot%npot(l)
            IF (pot%apot(j, l) == 0.0_dp) CYCLE
            IF (pot%bpot(j, l)*lo**2 <= plan%cutoff) beta = MAX(beta, pot%bpot(j, l))
         END DO
      END DO
      hi = plan%radius
      IF (beta > 0.0_dp) hi = MIN(hi, lo + plan%max_width/SQRT(beta))
      ! beta+2*max(z) bounds the exponent for any pair. A tight, distant
      ! primitive only constrains the panel once its near tail is reached.
      DO i = 1, center%count
         ASSOCIATE (site => center%sites(i))
            DO g = 1, SIZE(site%groups)
               ASSOCIATE (group => site%groups(g))
                  DO ip = group%first, group%last
                     z = site%basis%zet(ip, group%iset)
                     IF (.NOT. active(z, site%dist, lo, hi)) CYCLE
                     width = plan%max_width/SQRT(beta + 2*z)
                     reach = SQRT(80.0_dp/z)
                     hi = MIN(hi, MAX(lo + width, site%dist - reach))
                  END DO
               END ASSOCIATE
            END DO
         END ASSOCIATE
      END DO
   END FUNCTION panel_end

! **************************************************************************************************
!> \brief Translate the contracted polynomials and their centre derivatives once per primitive group.
!> \param basis Gaussian basis on the orbital image.
!> \param shift Cartesian translation from the ECP to the orbital centre.
!> \param rac ECP position minus orbital centre.
!> \param group Primitive range and its projection coefficients.
!> \param extra One additional degree for centre derivatives.
! **************************************************************************************************
   SUBROUTINE project_coefficients(basis, shift, rac, group, extra)
      TYPE(gto_basis_set_type), INTENT(IN)               :: basis
      REAL(dp), INTENT(IN)                               :: shift(:, :), rac(3)
      TYPE(primitive_group), INTENT(INOUT)               :: group
      INTEGER, INTENT(IN)                                :: extra

      INTEGER                                            :: axis, degree, first, i, ip, iset, j, k, &
                                                            lower, nc, raised
      REAL(dp)                                           :: scale, v
      INTEGER :: map(4, ncoset(basis%lmax(group%iset)))

      iset = group%iset
      degree = basis%lmax(iset)
      k = ncoset(degree)
      nc = ncoset(degree + extra)
      ALLOCATE (group%coeff(nc, group%nsgf, 0:3*extra, group%first:group%last))
      ASSOCIATE (coeff => group%coeff)
         ! A translated monomial only contains itself and lower degrees.
         DO ip = group%first, group%last
            first = (ip - 1)*k
            DO j = 1, group%nsgf
               coeff(:, j, 0, ip) = 0.0_dp
               DO i = 1, k
                  v = basis%sphi(first + i, group%start + j - 1)
                  IF (v == 0.0_dp) CYCLE
                  coeff(:i, j, 0, ip) = coeff(:i, j, 0, ip) + v*shift(i, :i)
               END DO
            END DO
         END DO

         ! For u measured from the ECP, apply 2*z*(u + rac) - d/du to
         ! the translated polynomial by scattering each monomial coefficient.
         DO axis = 1, 3*extra
            CALL cartesian_ladder_map(degree, 0, axis, map)
            DO ip = group%first, group%last
               scale = 2.0_dp*basis%zet(ip, iset)
               DO j = 1, group%nsgf
                  coeff(:, j, axis, ip) = (scale*rac(axis))*coeff(:, j, 0, ip)
                  DO i = 1, k
                     raised = map(2, i)
                     lower = map(3, i)
                     v = coeff(i, j, 0, ip)
                     coeff(raised, j, axis, ip) = coeff(raised, j, axis, ip) + scale*v
                     coeff(lower, j, axis, ip) = coeff(lower, j, axis, ip) - map(4, i)*v
                  END DO
               END DO
            END DO
         END DO
      END ASSOCIATE
   END SUBROUTINE project_coefficients

! **************************************************************************************************
!> \brief Evaluate a projected basis image once for all its partners on this interval.
!> \param site Basis image.
!> \param r Radial nodes.
!> \param panel Contracted columns, followed by Cartesian derivatives if requested.
!> \param scratch Reusable storage private to this worker.
!> \param channels Selected radii per angular momentum, if compressed.
! **************************************************************************************************
   SUBROUTINE project(site, r, panel, scratch, channels)
      TYPE(ecp_neighbour), INTENT(INOUT)                 :: site
      REAL(dp), INTENT(IN)                               :: r(:)
      REAL(dp), CONTIGUOUS, INTENT(INOUT)                :: panel(:, :, 0:)
      TYPE(ecp_work), INTENT(INOUT), TARGET              :: scratch
      TYPE(radial_channel), INTENT(IN), OPTIONAL         :: channels(0:)

      INTEGER                                            :: axis, degree, ell, extra, g, i, ip, &
                                                            iset, j, k, lambda, lmax, m, n, nc, &
                                                            ncells, nh, nharm, nr, ns, off, &
                                                            offset, q, rows, s
      REAL(dp)                                           :: fac, z
      REAL(dp), CONTIGUOUS, POINTER                      :: centered(:, :), f(:), powers(:, :), &
                                                            radial(:, :)

      nr = SIZE(r)
      nh = SIZE(site%angular, 2)
      n = SIZE(panel, 1)
      extra = MIN(1, UBOUND(panel, 3))
      ASSOCIATE (basis => site%basis)
         lmax = MAXVAL(basis%lmax(:basis%nset)) + extra
         ns = ncoset(lmax)
         nharm = lmax + NINT(SQRT(REAL(nh, dp)))
         ncells = (nr + 1)*nharm + nr*(lmax + 1) + n*ns
         CALL reserve(scratch%primitive, ncells)
         f(0:nharm - 1) => scratch%primitive(1:nharm)
         radial(1:nr, 0:nharm - 1) => scratch%primitive(nharm + 1:(nr + 1)*nharm)
         off = (nr + 1)*nharm
         powers(1:nr, 0:lmax) => scratch%primitive(off + 1:off + nr*(lmax + 1))
         off = off + nr*(lmax + 1)
         centered(1:n, 1:ns) => scratch%primitive(off + 1:off + n*ns)
         powers(:, 0) = 1.0_dp
         DO k = 1, UBOUND(powers, 2)
            powers(:, k) = powers(:, k - 1)*r
         END DO
         DO g = 1, SIZE(site%groups)
            ASSOCIATE (group => site%groups(g))
               IF (group%offset < 0) CYCLE
               iset = group%iset
               degree = basis%lmax(iset)
               nc = ncoset(degree + extra)
               k = ncoset(degree)
               IF (.NOT. ALLOCATED(group%coeff)) CALL project_coefficients(basis, site%shift, site%r, group, extra)
               DO ip = group%first, group%last
                  z = basis%zet(ip, iset)
                  IF (.NOT. active(z, site%dist, r(1), r(nr))) CYCLE
                  DO j = 1, nr
                     CALL bessel_sequence(2*z*site%dist*r(j), f)
                     fac = fourpi*EXP(-z*(r(j) - site%dist)**2)
                     DO lambda = 0, nharm - 1
                        radial(j, lambda) = fac*f(lambda)
                     END DO
                  END DO
                  DO s = 1, nc
                     i = SUM(indco(:, s))
                     ! Multiplying by i direction cosines changes ell by +/-1 at each step.
                     offset = 0
                     DO ell = 0, nharm - lmax - 1
                        rows = nr
                        IF (PRESENT(channels)) rows = SIZE(channels(ell)%pick)
                        DO m = ell**2 + 1, (ell + 1)**2
                           centered(offset + 1:offset + rows, s) = 0.0_dp
                           DO lambda = MAX(ell - i, MOD(ell + i, 2)), ell + i, 2
                              fac = site%angular(s, m, lambda)
                              IF (fac == 0.0_dp) CYCLE
                              IF (PRESENT(channels)) THEN
!$OMP SIMD
                                 DO q = 1, rows
                                    centered(offset + q, s) = centered(offset + q, s) + fac*radial(channels(ell)%pick(q), lambda)
                                 END DO
                              ELSE
!$OMP SIMD
                                 DO q = 1, nr
                                    centered(offset + q, s) = centered(offset + q, s) + fac*radial(q, lambda)
                                 END DO
                              END IF
                           END DO
                           IF (PRESENT(channels)) THEN
!$OMP SIMD
                              DO q = 1, rows
                                 centered(offset + q, s) = centered(offset + q, s)*powers(channels(ell)%pick(q), i)
                              END DO
                           ELSE
!$OMP SIMD
                              DO q = 1, nr
                                 centered(offset + q, s) = centered(offset + q, s)*powers(q, i)
                              END DO
                           END IF
                           offset = offset + rows
                        END DO
                     END DO
                  END DO
                  DO axis = 0, UBOUND(panel, 3)
                     CALL DGEMM("N", "N", n, group%nsgf, MERGE(k, nc, axis == 0), 1.0_dp, centered(1, 1), n, &
                                group%coeff(1, 1, axis, ip), nc, 1.0_dp, panel(1, group%offset + 1, axis), n)
                  END DO
               END DO
               ! Compressed channels use a single radial panel.
               IF (PRESENT(channels)) DEALLOCATE (group%coeff)
            END ASSOCIATE
         END DO
      END ASSOCIATE
   END SUBROUTINE project

! **************************************************************************************************
!> \brief Project all contracted functions and optionally their centre derivatives for one channel.
!> \param basis Gaussian basis.
!> \param rac Displacement from the AO centre to the ECP.
!> \param angular Angular products for the requested l.
!> \param r Radial nodes.
!> \param values Radial index first, then m, AO, derivative (zero for the integrals).
! **************************************************************************************************
   SUBROUTINE ecp_project_basis(basis, rac, angular, r, values)
      TYPE(gto_basis_set_type), INTENT(IN), TARGET       :: basis
      REAL(dp), INTENT(IN)                               :: rac(3)
      TYPE(upf_projector_type), INTENT(IN)               :: angular
      REAL(dp), INTENT(IN)                               :: r(:)
      REAL(dp), INTENT(OUT)                              :: values(:, :, :, 0:)

      INTEGER                                            :: degree, is, l, nd, nr
      REAL(dp), ALLOCATABLE                              :: panel(:, :, :)
      TYPE(ecp_neighbour)                                :: site
      TYPE(ecp_work)                                     :: scratch

      l = angular%lmax
      nr = SIZE(r)
      nd = UBOUND(values, 4)
      CPASSERT(nd == 0 .OR. nd == 3)
      CPASSERT(ALL(SHAPE(values) == [nr, 2*l + 1, basis%nsgf, nd + 1]))
      site%basis => basis
      site%r = rac
      site%dist = NORM2(rac)
      degree = MAXVAL(basis%lmax(:basis%nset)) + MIN(nd, 1)
      CALL projector_angular_factors(angular, degree, rac, site%angular, site%shift)
      ALLOCATE (site%groups(basis%nset))
      DO is = 1, basis%nset
         site%groups(is) = primitive_group(is, 1, basis%npgf(is), basis%first_sgf(1, is), &
                                           basis%nsgf_set(is), basis%first_sgf(1, is) - 1, 0.0_dp)
      END DO
      ALLOCATE (panel(nr*(l + 1)**2, basis%nsgf, 0:nd), SOURCE=0.0_dp)
      CALL project(site, r, panel, scratch)
      values = RESHAPE(panel(nr*l*l + 1:, :, :), SHAPE(values))
   END SUBROUTINE ecp_project_basis

! **************************************************************************************************
!> \brief Scatter an AO tile and form the adjoint of the two appearances of P in P^T W P.
!> \param center Rank-local centre and pair list.
!> \param first First column in this tile.
!> \param v Potential matrix, with the column range restricted to the tile.
!> \param d Symmetric density for the force contraction, empty for an energy build.
!> \param atom_energy Contribution to the per-atom core energy.
!> \param axis Optional displacement component. The tile then contains derivatives on its column index.
! **************************************************************************************************
   SUBROUTINE scatter(center, first, v, d, atom_energy, axis)
      TYPE(ecp_center), INTENT(IN)                       :: center
      INTEGER, INTENT(IN)                                :: first
      REAL(dp), INTENT(IN)                               :: v(:, :)
      REAL(dp), INTENT(OUT)                              :: d(:, :)
      REAL(dp), INTENT(INOUT)                            :: atom_energy
      INTEGER, INTENT(IN), OPTIONAL                      :: axis

      INTEGER                                            :: col, edge, i, ia, ib, j, last, mu, nu, &
                                                            row, x, y
      LOGICAL                                            :: in_a, in_b, need_b, outside_a, &
                                                            transpose_block
      REAL(dp)                                           :: factor, rho
      REAL(dp), POINTER                                  :: destination(:, :)

      last = first + MAX(SIZE(v, 2), SIZE(d, 2)) - 1
      d = 0.0_dp
      DO edge = 1, center%npair
         ASSOCIATE (pair => center%pairs(edge))
            ASSOCIATE (a => center%sites(pair%a), b => center%sites(pair%b))
               factor = MERGE(1.0_dp, 2.0_dp, a%atom == b%atom)
               destination => pair%h
               IF (PRESENT(axis)) THEN
                  IF (axis == 2) destination => pair%hy
                  IF (axis == 3) destination => pair%hz
               END IF
               ! Only the response and density adjoint also use columns on B.
               need_b = PRESENT(axis) .OR. (SIZE(d, 2) > 0 .AND. ASSOCIATED(pair%density))
               transpose_block = a%atom > b%atom
               DO ia = 1, SIZE(a%groups)
                  ASSOCIATE (ga => a%groups(ia))
                     IF (ga%offset < 0) CYCLE
                     outside_a = ga%offset >= last .OR. ga%offset + ga%nsgf < first
                     IF (outside_a .AND. .NOT. need_b) CYCLE
                     DO ib = 1, SIZE(b%groups)
                        ASSOCIATE (gb => b%groups(ib))
                           IF (gb%offset < 0) CYCLE
                           IF (outside_a .AND. (gb%offset >= last .OR. gb%offset + gb%nsgf < first)) CYCLE
                           IF (ga%radius + gb%radius < pair%distance) CYCLE
                           IF (a%basis%set_radius(ga%iset) + b%basis%set_radius(gb%iset) < pair%distance) CYCLE
                           DO j = 1, gb%nsgf
                              nu = gb%start + j - 1
                              y = gb%offset + j
                              in_b = y >= first .AND. y <= last
                              DO i = 1, ga%nsgf
                                 x = ga%offset + i
                                 in_a = x >= first .AND. x <= last
                                 IF (.NOT. (in_a .OR. in_b)) CYCLE
                                 mu = ga%start + i - 1
                                 row = MERGE(nu, mu, transpose_block)
                                 col = MERGE(mu, nu, transpose_block)
                                 IF (PRESENT(axis)) THEN
                                    rho = 0.0_dp
                                    IF (in_a) rho = rho + a%displacement(axis)*v(y, x - first + 1)
                                    IF (in_b) rho = rho + b%displacement(axis)*v(x, y - first + 1)
!$OMP ATOMIC UPDATE
                                    destination(row, col) = destination(row, col) + rho
                                    CYCLE
                                 END IF
                                 IF (in_a .AND. SIZE(v) > 0) THEN
!$OMP ATOMIC UPDATE
                                    destination(row, col) = destination(row, col) + v(y, x - first + 1)
                                 END IF
                                 IF (.NOT. ASSOCIATED(pair%density)) CYCLE
                                 rho = factor*pair%density(row, col)
                                 IF (in_a .AND. SIZE(v) > 0) atom_energy = atom_energy + rho*v(y, x - first + 1)
                                 IF (SIZE(d) == 0) CYCLE
                                 IF (in_a) d(y, x - first + 1) = d(y, x - first + 1) + rho
                                 IF (in_b) d(x, y - first + 1) = d(x, y - first + 1) + rho
                              END DO
                           END DO
                        END ASSOCIATE
                     END DO
                  END ASSOCIATE
               END DO
            END ASSOCIATE
         END ASSOCIATE
      END DO
   END SUBROUTINE scatter

! **************************************************************************************************
!> \brief Signed radial metric of each semilocal channel, including the radial Jacobian.
!> \param pot ECP channels.
!> \param r Radial nodes.
!> \param w Quadrature weights.
!> \param weights Potential times radial weights for each (l,m) channel.
! **************************************************************************************************
   SUBROUTINE radial_weights(pot, r, w, weights)
      TYPE(sgp_potential_type), INTENT(IN)               :: pot
      REAL(dp), INTENT(IN)                               :: r(:), w(:)
      REAL(dp), INTENT(OUT)                              :: weights(:, 0:)

      INTEGER                                            :: j, l
      REAL(dp)                                           :: u(SIZE(r))

      DO l = 0, pot%sl_lmax
         u = 0.0_dp
         DO j = 1, pot%npot(l)
            IF (pot%apot(j, l) == 0.0_dp) CYCLE
            u = u + pot%apot(j, l)*r**pot%nrpot(j, l)*EXP(-pot%bpot(j, l)*r*r)
         END DO
         weights(:, l) = w*u
      END DO
   END SUBROUTINE radial_weights

! **************************************************************************************************
!> \brief Replicate a radial metric for the 2*l+1 angular components.
!> \param metric Signed weights for each channel.
!> \param weights Radial index first, followed by the spherical harmonic.
! **************************************************************************************************
   SUBROUTINE expand_metric(metric, weights)
      REAL(dp), INTENT(IN)                               :: metric(:, 0:)
      REAL(dp), INTENT(OUT)                              :: weights(:)

      INTEGER                                            :: l, m, nr

      nr = SIZE(metric, 1)
      DO l = 0, UBOUND(metric, 2)
         DO m = l*l, (l + 1)**2 - 1
            weights(m*nr + 1:(m + 1)*nr) = metric(:, l)
         END DO
      END DO
   END SUBROUTINE expand_metric

! **************************************************************************************************
!> \brief Interpolate individual projections on the common product pivots.
!> \param basis Normalised radial monomials of parity l.
!> \param weight Signed weights on the common pivots.
!> \param budget Remaining absolute error budget for this channel.
!> \param channel Interpolation indices and signed bilinear form.
! **************************************************************************************************
   SUBROUTINE channel_qr(basis, weight, budget, channel)
      REAL(dp), INTENT(IN)                               :: basis(:, :), weight(:), budget
      TYPE(radial_channel), INTENT(OUT)                  :: channel

      INTEGER                                            :: i, info, k, m, n
      INTEGER, ALLOCATABLE                               :: pivot(:)
      REAL(dp)                                           :: norm, query(1), residual
      REAL(dp), ALLOCATABLE                              :: diff(:, :), dual(:, :), interp(:, :), &
                                                            qr(:, :), SCALE(:), tau(:), work(:)

      m = SIZE(basis, 1)
      n = SIZE(basis, 2)
      IF (m == 0 .OR. budget <= 0.0_dp) RETURN
      ALLOCATE (pivot(n), qr(m, n), tau(MIN(m, n)), SCALE(n))
      SCALE(:) = SQRT(ABS(weight))
      IF (MAXVAL(scale) == 0.0_dp) THEN
         ALLOCATE (channel%pick(0), channel%metric(0, 0))
         RETURN
      END IF
      DO i = 1, n
         qr(:, i) = basis(:, i)*SCALE(i)
      END DO
      pivot = 0
      CALL dgeqp3(m, n, qr, m, pivot, tau, query, -1, info)
      IF (info /= 0) RETURN
      ALLOCATE (work(CEILING(query(1))))
      CALL dgeqp3(m, n, qr, m, pivot, tau, work, SIZE(work), info)
      IF (info /= 0) RETURN
      k = 1
      DO WHILE (k < MIN(m, n))
         IF (ABS(qr(k + 1, k + 1)) <= EPSILON(1.0_dp)*ABS(qr(1, 1))) EXIT
         k = k + 1
      END DO
      IF (k == n) RETURN
      ALLOCATE (interp(k, n), dual(k, n), diff(m, n))
      interp = 0.0_dp
      DO i = 1, k
         interp(i, i) = 1.0_dp
      END DO
      interp(:, k + 1:) = qr(:k, k + 1:)
      CALL dtrsm('L', 'U', 'N', 'N', k, n - k, 1.0_dp, qr, m, interp(1, k + 1), k)
      DO i = 1, k
         interp(i, :) = interp(i, :)*SCALE(pivot(i))
      END DO

      ! Bound the L1 error in all products using A A^T - B B^T =
      ! (A-B) A^T + B (A-B)^T, with independent signs for each column.
      diff(:, :) = MATMUL(basis(:, pivot(:k)), interp)
      residual = 0.0_dp
      DO i = 1, n
         norm = SUM(ABS(diff(:, i))) + SUM(ABS(basis(:, pivot(i))))*SCALE(pivot(i))
         residual = residual + norm*SUM(ABS(diff(:, i) - basis(:, pivot(i))*SCALE(pivot(i))))
         dual(:, i) = SIGN(1.0_dp, weight(pivot(i)))*interp(:, i)
      END DO
      IF (.NOT. (residual <= budget)) RETURN
      ALLOCATE (channel%pick, SOURCE=pivot(:k))
      ALLOCATE (channel%metric(k, k))
      channel%metric(:, :) = MATMUL(interp, TRANSPOSE(dual))
      channel%metric(:, :) = 0.5_dp*(channel%metric + TRANSPOSE(channel%metric))
   END SUBROUTINE channel_qr

! **************************************************************************************************
!> \brief Interpolate Gaussian product moments on a subset of the radial grid.
!> \param plan Kind-specific angular data and original Gauss rule.
!> \param pot Unmodified semilocal ECP.
!> \param zmax Largest active orbital exponent.
!> \param work Estimated dense product entries per radial point.
!> \param tolerance Absolute moment residual relative to the channel's total variation.
! **************************************************************************************************
   SUBROUTINE ecp_compress(plan, pot, zmax, work, tolerance)
      TYPE(ecp_plan), INTENT(INOUT)                      :: plan
      TYPE(sgp_potential_type), INTENT(IN)               :: pot
      REAL(dp), INTENT(IN)                               :: zmax, work
      REAL(dp), INTENT(IN), OPTIONAL                     :: tolerance

      INTEGER                                            :: degree, i, info, j, l, lwork, m, n, nl, &
                                                            nq, rank
      INTEGER, ALLOCATABLE                               :: index_(:), pivot(:)
      REAL(dp)                                           :: a, beta, bound, eps, extent, h, limit, &
                                                            lo, query(1), ratio, residual, tail
      REAL(dp), ALLOCATABLE                              :: buffer(:), coeff(:, :), mass(:), &
                                                            metric(:, :), moments(:, :), qr(:, :), &
                                                            r(:), SCALE(:), tau(:), w(:), x(:)

      IF (ALLOCATED(plan%channels)) DEALLOCATE (plan%channels)
      IF (ALLOCATED(plan%nodes)) DEALLOCATE (plan%nodes, plan%metric)
      IF (.NOT. plan%ready .OR. zmax <= 0.0_dp) RETURN
      eps = 1.0e-12_dp
      IF (PRESENT(tolerance)) eps = tolerance
      CPASSERT(eps >= EPSILON(1.0_dp) .AND. eps < 1.0_dp)
      a = 2.0_dp*zmax
      degree = plan%angular%degree
      nq = SIZE(plan%x)
      nl = pot%sl_lmax + 1
      beta = 0.0_dp
      DO l = 0, pot%sl_lmax
         ! Singular weights are regular only after multiplication by both projections.
         IF (ANY(pot%nrpot(:pot%npot(l), l) < 0)) RETURN
         IF (pot%npot(l) > 0) beta = MAX(beta, MAXVAL(pot%bpot(:pot%npot(l), l), &
                                                      MASK=pot%apot(:pot%npot(l), l) /= 0.0_dp))
      END DO
      h = plan%max_width/SQRT(beta + a)
      IF (plan%radius/h > HUGE(n)/nq .OR. plan%radius/h*nq > SQRT(work)) RETURN
      n = CEILING(plan%radius/h)*nq
      h = plan%radius/(n/nq)
      ALLOCATE (r(n), w(n), metric(n, nl), mass(nl), SCALE(n))
      DO i = 1, n, nq
         lo = h*((i - 1)/nq)
         r(i:i + nq - 1) = lo + 0.5_dp*h*(1.0_dp + plan%x)
         w(i:i + nq - 1) = 0.5_dp*h*plan%w
      END DO
      CALL radial_weights(pot, r, w, metric)
      mass(:) = SUM(ABS(metric), DIM=1)
      WHERE (mass == 0.0_dp) mass = 1.0_dp
      scale = 0.0_dp
      DO l = 1, nl
         SCALE(:) = MAX(scale, ABS(metric(:, l))/mass(l))
      END DO
      ! Remove only the outer tail, charging its total variation to the
      ! same budget as the moment test. Do not truncate at a radial zero.
      tail = 0.0_dp
      DO WHILE (n > 0)
         IF (tail + SCALE(n) > EPSILON(1.0_dp)) EXIT
         tail = tail + SCALE(n)
         n = n - 1
      END DO
      IF (n <= nq) RETURN
      extent = a*r(n)**2
      limit = -LOG(EPSILON(1.0_dp)/plan%cutoff)
      bound = extent + SQRT(2.0_dp*extent*limit) + 2.0_dp*(limit + degree)
      ! Bound setup by the uncompressed product work. Very tight exponents
      ! are better handled by the original distance-screened panels.
      IF (bound > HUGE(m) - 1 .OR. extent <= 0.0_dp) RETURN
      m = CEILING(bound)
      IF (REAL(m, dp)*n > work) RETURN

      ! Each angular product is even in r. At fixed directions the two
      ! primitives give r^p exp(-b*r^2+c*r-d), b<=a and c^2<=4*b*d.
      ! Factor exp(-x), x=a*r^2, and expand the remaining exponential.
      ! Each even term, normalized at x=j, has coefficient at most
      ! max(1,j/extent)^degree for monomials (r/r(n))^p, p<=2*degree.
      ! Include this envelope in the residual, also for the raised shells.
      ALLOCATE (moments(m, n), qr(m, n), pivot(n), x(n), tau(MIN(m, n)))
      x(:) = a*r(:n)**2
      moments(1, :) = EXP(-x)
      DO j = 1, m - 1
         moments(j + 1, :) = EXP(j - x + j*LOG(x/REAL(j, dp)) + degree*LOG(MAX(1.0_dp, j/extent)))
      END DO
      ! The omitted moments decrease at least geometrically for j >= m.
      ratio = extent/m*EXP(REAL(degree, dp)/m)
      IF (ratio >= 1.0_dp) RETURN
      bound = EXP(m - extent + (m - degree)*LOG(extent/m))/(1.0_dp - ratio)
      DO i = 1, n
         qr(:, i) = moments(:, i)*SCALE(i)
      END DO
      pivot = 0
      CALL dgeqp3(m, n, qr, m, pivot, tau, query, -1, info)
      IF (info /= 0) RETURN
      lwork = CEILING(query(1))
      ALLOCATE (buffer(lwork))
      CALL dgeqp3(m, n, qr, m, pivot, tau, buffer, lwork, info)
      IF (info /= 0) RETURN
      rank = 1
      DO WHILE (rank < MIN(m, n))
         IF (ABS(qr(rank + 1, rank + 1)) <= eps*ABS(qr(1, 1))/SQRT(REAL(m, dp))) EXIT
         rank = rank + 1
      END DO
      IF (rank >= n .OR. ANY(SCALE(pivot(:rank)) == 0.0_dp)) RETURN
      ! R11^{-1} R12 interpolates weighted columns. Contract R12 with
      ! the signed channel weights first, then solve the small system.
      ALLOCATE (coeff(rank, nl), index_(rank))
      DO l = 1, nl
         WHERE (scale > 0.0_dp)
            w = metric(:, l)/scale
         ELSE WHERE
            w = 0.0_dp
         END WHERE
         coeff(:, l) = MATMUL(qr(:rank, rank + 1:), w(pivot(rank + 1:)))
      END DO
      CALL dtrsm('L', 'U', 'N', 'N', rank, nl, 1.0_dp, qr, m, coeff, rank)
      DO i = 1, rank
         j = pivot(i)
         coeff(i, :) = metric(j, :) + SCALE(j)*coeff(i, :)
      END DO
      residual = 0.0_dp
      DO l = 1, nl
         w(:) = metric(:, l)
         w(pivot(:rank)) = w(pivot(:rank)) - coeff(:, l)
         residual = MAX(residual, (SUM(ABS(MATMUL(moments, w(:n)))) + bound*SUM(ABS(w(:n))))/mass(l))
      END DO
      residual = residual + tail
      IF (.NOT. (residual <= eps)) RETURN
      ! Restore increasing radii for primitive screening in the CPU panels.
      index_(:) = pivot(:rank)
      ALLOCATE (plan%nodes(rank), plan%metric(rank, nl))
      DO i = 1, rank
         j = MINLOC(index_, DIM=1)
         plan%nodes(i) = r(index_(j))
         plan%metric(i, :) = coeff(j, :)
         pivot(i) = index_(j)
         index_(j) = HUGE(j)
      END DO

      ! On CPUs, reduce the projection rows as well as the product grid.
      ! For angular momentum l, only powers l,l+2,... occur. Their envelope
      ! is the square root of the corresponding Gaussian product moment.
      ! CUDA retains the regular, diagonal metric for batched products.
      IF (plan%use_device .OR. REAL(m, dp)*rank*nl > work) RETURN
      ALLOCATE (plan%channels(0:nl - 1))
      DO l = 0, nl - 1
         CALL channel_qr(SQRT(moments(l + 1:m:2, pivot(:rank))), plan%metric(:, l + 1), &
                         (eps - residual)*mass(l + 1), plan%channels(l))
         IF (.NOT. ALLOCATED(plan%channels(l)%pick)) THEN
            DEALLOCATE (plan%channels)
            RETURN
         END IF
      END DO
   END SUBROUTINE ecp_compress

! **************************************************************************************************
!> \brief Contract all active neighbours with a single reduction index (r,l,m).
!> \param center Rank-local potential centre.
!> \param pot Gaussian radial coefficients.
!> \param r Radial quadrature points.
!> \param w Radial weights.
!> \param forces Compute projection derivatives.
!> \param atom_energy Per-centre energy from the input density.
!> \param scratch Reusable storage private to this worker.
!> \param channels Optional compact radial rules.
!> \param panel_size Number of radial nodes in a full panel for the diagonal metric.
! **************************************************************************************************
   SUBROUTINE integrate(center, pot, r, w, forces, atom_energy, scratch, channels, panel_size)
      TYPE(ecp_center), INTENT(INOUT)                    :: center
      TYPE(sgp_potential_type), INTENT(IN)               :: pot
      REAL(dp), INTENT(IN)                               :: r(:), w(:, :)
      LOGICAL, INTENT(IN)                                :: forces
      REAL(dp), INTENT(INOUT)                            :: atom_energy
      TYPE(ecp_work), INTENT(INOUT), TARGET              :: scratch
      TYPE(radial_channel), INTENT(IN), OPTIONAL         :: channels(0:)
      INTEGER, INTENT(IN), OPTIONAL                      :: panel_size

      INTEGER                                            :: axis, extra, first, g, i, j, k, l, m, n, &
                                                            nr, nt, off, rows, tile, x
      LOGICAL                                            :: response
      REAL(dp), CONTIGUOUS, POINTER                      :: adj(:, :), d(:, :), p(:, :, :), v(:, :), &
                                                            weighted(:, :), weights(:)

      nr = SIZE(r)
      n = nr*(pot%sl_lmax + 1)**2
      IF (PRESENT(channels)) THEN
         n = 0
         DO l = 0, pot%sl_lmax
            n = n + (2*l + 1)*SIZE(channels(l)%pick)
         END DO
         IF (n == 0) RETURN
      END IF
      k = 0
      DO i = 1, center%count
         ASSOCIATE (site => center%sites(i))
            DO g = 1, SIZE(site%groups)
               ASSOCIATE (group => site%groups(g))
                  group%offset = -1
                  IF (.NOT. ANY(active(site%basis%zet(group%first:group%last, group%iset), &
                                       site%dist, r(1), r(nr)))) CYCLE
                  group%offset = k
                  k = k + group%nsgf
               END ASSOCIATE
            END DO
         END ASSOCIATE
      END DO
      IF (k == 0) RETURN
      ! Keep a full panel's AO tile width even for a short final radial panel.
      tile = MIN(n, k)
      IF (PRESENT(panel_size)) tile = MIN(k, panel_size*(pot%sl_lmax + 1)**2)
      response = ASSOCIATED(center%pairs(1)%hy)
      extra = MERGE(1, 0, forces .OR. response)
      off = n*k*(1 + 3*extra)
      extra = MERGE(1, 0, forces)
      CALL reserve(scratch%panel, off + n*k + n + k*tile + (k + n)*tile*extra)
      p(1:n, 1:k, 0:MERGE(3, 0, forces .OR. response)) => scratch%panel(1:off)
      weighted(1:n, 1:k) => scratch%panel(off + 1:off + n*k)
      off = off + n*k
      weights => scratch%panel(off + 1:off + n)
      off = off + n
      v(1:k, 1:tile) => scratch%panel(off + 1:off + k*tile)
      off = off + k*tile
      d(1:k, 1:tile*extra) => scratch%panel(off + 1:off + k*tile*extra)
      IF (forces) adj(1:n, 1:tile) => scratch%panel(off + k*tile + 1:off + (k + n)*tile)
      p = 0.0_dp
      DO i = 1, center%count
         IF (ANY(center%sites(i)%groups%offset >= 0)) CALL project(center%sites(i), r, p, scratch, channels)
      END DO
      IF (PRESENT(channels)) THEN
         off = 1
         DO l = 0, pot%sl_lmax
            rows = SIZE(channels(l)%pick)
            IF (rows == 0) CYCLE
            DO m = l*l, (l + 1)**2 - 1
               CALL DGEMM("N", "N", rows, k, rows, 1.0_dp, channels(l)%metric(1, 1), rows, &
                          p(off, 1, 0), n, 0.0_dp, weighted(off, 1), n)
               off = off + rows
            END DO
         END DO
      ELSE
         CALL expand_metric(w, weights)
         DO j = 1, k
!$OMP SIMD
            DO i = 1, n
               weighted(i, j) = p(i, j, 0)*weights(i)
            END DO
         END DO
      END IF

      ! Limit the quadratic intermediate to one panel's worth of storage.

      DO first = 1, k, tile
         nt = MIN(k - first + 1, tile)
         IF (response) THEN
            DO axis = 1, 3
               CALL DGEMM("T", "N", k, nt, n, 1.0_dp, weighted(1, 1), n, p(1, first, axis), n, 0.0_dp, v(1, 1), k)
               CALL scatter(center, first, v(:, :nt), d, atom_energy, axis)
            END DO
            CYCLE
         END IF
         CALL DGEMM("T", "N", k, nt, n, 1.0_dp, p(1, 1, 0), n, weighted(1, first), n, 0.0_dp, v(1, 1), k)
         CALL scatter(center, first, v(:, :nt), d(:, :MIN(nt, SIZE(d, 2))), atom_energy)
         IF (.NOT. forces) CYCLE
         CALL DGEMM("N", "N", n, nt, k, 1.0_dp, weighted(1, 1), n, d(1, 1), k, 0.0_dp, adj(1, 1), n)
         DO i = 1, center%count
            ASSOCIATE (site => center%sites(i))
               DO g = 1, SIZE(site%groups)
                  IF (site%groups(g)%offset < 0) CYCLE
                  DO j = 1, site%groups(g)%nsgf
                     x = site%groups(g)%offset + j
                     IF (x < first .OR. x >= first + nt) CYCLE
                     DO axis = 1, 3
                        site%gradient(axis) = site%gradient(axis) + DOT_PRODUCT(p(:, x, axis), adj(:, x - first + 1))
                     END DO
                  END DO
               END DO
            END ASSOCIATE
         END DO
      END DO
   END SUBROUTINE integrate

! **************************************************************************************************
!> \brief Grow a worker buffer without retaining pointers into previous allocations.
!> \param buf Worker scratch array.
!> \param n Minimum number of elements.
! **************************************************************************************************
   SUBROUTINE reserve(buf, n)
      REAL(dp), ALLOCATABLE, INTENT(INOUT)               :: buf(:)
      INTEGER, INTENT(IN)                                :: n

      IF (ALLOCATED(buf)) THEN
         IF (SIZE(buf) >= n) RETURN
         DEALLOCATE (buf)
      END IF
      ALLOCATE (buf(n))
   END SUBROUTINE reserve

! **************************************************************************************************
!> \brief Evaluate each image once per shared interval and accumulate all rank-local pairs.
!> \param center Rank-local centre, including Hamiltonian and density block pointers.
!> \param plan Immutable angular expansion for this kind.
!> \param pot ECP potential.
!> \param forces Compute the force on each basis image.
!> \param atom_energy Contribution to the per-atom core energy.
! **************************************************************************************************
   SUBROUTINE ecp_evaluate(center, plan, pot, forces, atom_energy)
      TYPE(ecp_center), INTENT(INOUT), TARGET            :: center
      TYPE(ecp_plan), INTENT(IN), TARGET                 :: plan
      TYPE(sgp_potential_type), INTENT(IN), TARGET       :: pot
      LOGICAL, INTENT(IN)                                :: forces
      REAL(dp), INTENT(OUT)                              :: atom_energy

      TYPE(ecp_request)                                  :: request(1)
      TYPE(ecp_work)                                     :: work

      request(1)%center => center
      request(1)%plan => plan
      request(1)%pot => pot
      CALL ecp_batch(request, forces, work)
      atom_energy = request(1)%energy
      CALL ecp_release()
   END SUBROUTINE ecp_evaluate

! **************************************************************************************************
!> \brief Release per-worker staging buffers at the end of the parallel region.
! **************************************************************************************************
   SUBROUTINE ecp_release()
#if defined(__OFFLOAD_CUDA)
      CALL release_workspace()
#endif
   END SUBROUTINE ecp_release

! **************************************************************************************************
!> \brief Evaluate a group of centres, falling back to CPU panels before any matrix updates.
!> \param requests Centre descriptors, with output energies.
!> \param forces Include first derivatives of the projectors.
!> \param scratch Reusable storage private to this worker.
! **************************************************************************************************
   SUBROUTINE ecp_batch(requests, forces, scratch)
      TYPE(ecp_request), INTENT(INOUT)                   :: requests(:)
      LOGICAL, INTENT(IN)                                :: forces
      TYPE(ecp_work), INTENT(INOUT)                      :: scratch
      TYPE(ecp_packet), TARGET                           :: data(SIZE(requests))
      INTEGER                                            :: i, j, last, nq
      LOGICAL                                            :: response
#if defined(__OFFLOAD_CUDA)
      TYPE(ecp_device_job)                               :: jobs(SIZE(requests))
      INTEGER                                            :: ndevice
      LOGICAL                                            :: queued(SIZE(requests)), completed
      queued = .FALSE.
      ndevice = 0
#endif
      DO j = 1, SIZE(requests)
         ASSOCIATE (item => requests(j), buf => data(j))
            item%energy = 0.0_dp
            IF (item%center%npair == 0) CYCLE
            response = ASSOCIATED(item%center%pairs(1)%hy)
            CPASSERT(.NOT. (response .AND. forces))
            CALL prepare_center(item%center, item%plan, item%pot, forces .OR. response, buf%nodes, buf%quadrature, item%cache)
#if defined(__OFFLOAD_CUDA)
            IF (item%plan%use_device .AND. .NOT. response) THEN
               queued(j) = pack_device(item%center, item%pot%sl_lmax, forces, buf, jobs(ndevice + 1))
               IF (queued(j)) ndevice = ndevice + 1
            END IF
#endif
         END ASSOCIATE
      END DO
#if defined(__OFFLOAD_CUDA)
      completed = .FALSE.
      IF (ndevice > 0) completed = device(ndevice, jobs) /= 0
#endif
      DO j = 1, SIZE(requests)
         ASSOCIATE (item => requests(j), buf => data(j))
            IF (item%center%npair == 0) CYCLE
#if defined(__OFFLOAD_CUDA)
            IF (completed .AND. queued(j)) THEN
               CALL unpack_device(item%center, forces, buf, item%energy)
               CYCLE
            END IF
#endif
            IF (ALLOCATED(item%plan%channels)) THEN
               CALL integrate(item%center, item%pot, buf%nodes, buf%quadrature, &
                              forces, item%energy, scratch, item%plan%channels)
               CYCLE
            END IF
            nq = SIZE(item%plan%x)
            DO i = 1, SIZE(buf%nodes), nq
               last = MIN(SIZE(buf%nodes), i + nq - 1)
               CALL integrate(item%center, item%pot, buf%nodes(i:last), buf%quadrature(i:last, :), &
                              forces, item%energy, scratch, panel_size=MIN(nq, SIZE(buf%nodes)))
            END DO
         END ASSOCIATE
      END DO
   END SUBROUTINE ecp_batch

! **************************************************************************************************
!> \brief Apply the original pair screening and assemble common radial intervals.
!> \param center Rank-local orbital images and pairs.
!> \param plan Angular and radial integration plan for this kind.
!> \param pot Semilocal potential channels.
!> \param forces Include first derivatives of the projectors.
!> \param nodes Shared radial quadrature points.
!> \param quadrature Radial integration weights.
!> \param cache Geometry-only projections indexed by orbital image.
! **************************************************************************************************
   SUBROUTINE prepare_center(center, plan, pot, forces, nodes, quadrature, cache)
      TYPE(ecp_center), INTENT(INOUT)                    :: center
      TYPE(ecp_plan), INTENT(IN)                         :: plan
      TYPE(sgp_potential_type), INTENT(IN)               :: pot
      LOGICAL, INTENT(IN)                                :: forces
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: nodes(:), quadrature(:, :)
      TYPE(ecp_cache), INTENT(INOUT), OPTIONAL           :: cache

      INTEGER                                            :: edge, i, interval, ip, iset, nq, nrad
      LOGICAL                                            :: first
      REAL(dp)                                           :: hi, lo
      REAL(dp), ALLOCATABLE                              :: boundaries(:), tmp(:), w(:)

      DO i = 1, center%count
         ASSOCIATE (site => center%sites(i))
            ASSOCIATE (basis => site%basis)
               ALLOCATE (site%split(MAXVAL(basis%npgf(:basis%nset)), basis%nset))
               site%split = -1
               DO iset = 1, basis%nset
                  IF (site%dist > basis%set_radius(iset) + pot%ppl_radius) CYCLE
                  first = .TRUE.
                  DO ip = 1, basis%npgf(iset)
                     IF (site%dist > basis%pgf_radius(ip, iset) + pot%ppl_radius) THEN
                        first = .TRUE.
                     ELSE
                        site%split(ip, iset) = MERGE(1, 0, first)
                        first = .FALSE.
                     END IF
                  END DO
               END DO
            END ASSOCIATE
         END ASSOCIATE
      END DO
      DO edge = 1, center%npair
         ASSOCIATE (pair => center%pairs(edge))
            IF (pair%a /= pair%b) CALL mark_boundaries(center%sites(pair%a), center%sites(pair%b), pair%distance)
         END ASSOCIATE
      END DO
      IF (PRESENT(cache)) CALL load_projection(cache, center, plan, forces)
      DO i = 1, center%count
         CALL prepare_site(center%sites(i), plan, MERGE(1, 0, forces))
      END DO

      IF (ALLOCATED(plan%nodes)) THEN
         ALLOCATE (nodes, SOURCE=plan%nodes)
         ALLOCATE (quadrature, SOURCE=plan%metric)
         RETURN
      END IF
      ALLOCATE (boundaries(0:1))
      boundaries(0) = 0.0_dp
      interval = 0
      lo = 0.0_dp
      DO WHILE (lo < plan%radius)
         hi = panel_end(center, plan, pot, lo)
         CPASSERT(hi > lo)
         interval = interval + 1
         IF (interval > UBOUND(boundaries, 1)) THEN
            ALLOCATE (tmp(0:2*(interval - 1)))
            tmp(:interval - 1) = boundaries
            CALL MOVE_ALLOC(tmp, boundaries)
         END IF
         boundaries(interval) = hi
         lo = hi
      END DO
      nq = SIZE(plan%x)
      nrad = interval*nq
      ALLOCATE (nodes(nrad), quadrature(nrad, 0:pot%sl_lmax), w(nrad))
      DO i = 1, interval
         lo = boundaries(i - 1)
         hi = boundaries(i)
         nodes((i - 1)*nq + 1:i*nq) = lo + 0.5_dp*(hi - lo)*(1.0_dp + plan%x)
         w((i - 1)*nq + 1:i*nq) = 0.5_dp*(hi - lo)*plan%w
      END DO
      CALL radial_weights(pot, nodes, w, quadrature)
   END SUBROUTINE prepare_center

#if defined(__OFFLOAD_CUDA)
! **************************************************************************************************
!> \brief Project bra and ket together and contract the relativistic operator on the GPU.
!> \param a Bra basis.
!> \param b Ket basis.
!> \param rac Displacement from bra to ECP.
!> \param rbc Displacement from ket to ECP.
!> \param angular Angular moments of one l channel.
!> \param r Shared nodes.
!> \param metric Spin-orbit weights and pairs of mixed outer-core overlap weights.
!> \param scale Scalar and vector projector prefactors.
!> \param op Identity and imaginary angular momentum generators.
!> \param block Scalar and vector blocks, with optional derivatives on each centre.
!> \return False when the job must be evaluated on the host.
! **************************************************************************************************
   LOGICAL FUNCTION ecp_rel_device(a, b, rac, rbc, angular, r, metric, scale, op, block)
      USE iso_c_binding, ONLY: c_double
      TYPE(gto_basis_set_type), INTENT(IN), TARGET       :: a, b
      REAL(dp), INTENT(IN)                               :: rac(3), rbc(3)
      TYPE(upf_projector_type), INTENT(IN)               :: angular
      REAL(dp), INTENT(IN)                               :: r(:), metric(:, 0:), SCALE(:, 0:), &
                                                            op(:, :, 0:)
      REAL(dp), INTENT(OUT)                              :: block(:, :, 0:, 0:)

      INTEGER                                            :: degree, i, is
      LOGICAL                                            :: forces
      TYPE(ecp_center)                                   :: center
      TYPE(ecp_device_job)                               :: job
      TYPE(ecp_packet), TARGET                           :: buf
      INTERFACE
         INTEGER(c_int) FUNCTION rel_device(job, l, na, nc, metric, scale, op, v) BIND(C, name="cp2k_ecp_relativistic")
            IMPORT :: c_int, c_double, ecp_device_job
            TYPE(ecp_device_job), INTENT(IN) :: job
            INTEGER(c_int), VALUE :: l, na, nc
            REAL(c_double), INTENT(IN) :: metric(*), SCALE(*), op(*)
            REAL(c_double), INTENT(OUT) :: v(*)
         END FUNCTION rel_device
      END INTERFACE

      ecp_rel_device = .FALSE.
      IF (offload_get_device_count() == 0) RETURN
      forces = UBOUND(block, 4) == 6
      center%count = 2
      ALLOCATE (center%sites(2))
      center%sites(1)%basis => a
      center%sites(2)%basis => b
      center%sites(1)%r = rac
      center%sites(2)%r = rbc
      DO i = 1, 2
         ASSOCIATE (site => center%sites(i), basis => center%sites(i)%basis)
            site%dist = NORM2(site%r)
            degree = MAXVAL(basis%lmax(:basis%nset)) + MERGE(1, 0, forces)
            CALL projector_angular_factors(angular, degree, site%r, site%angular, site%shift)
            ALLOCATE (site%groups(basis%nset))
            DO is = 1, basis%nset
               site%groups(is) = primitive_group(is, 1, basis%npgf(is), basis%first_sgf(1, is), &
                                                 basis%nsgf_set(is), basis%first_sgf(1, is) - 1, 0.0_dp)
            END DO
         END ASSOCIATE
      END DO
      ALLOCATE (buf%nodes, SOURCE=r)
      IF (.NOT. pack_device(center, angular%lmax, forces, buf, job)) RETURN
      CPASSERT(job%k == a%nsgf + b%nsgf)
      ecp_rel_device = rel_device(job, angular%lmax, a%nsgf, SIZE(scale, 1), metric, scale, op, block) == 1
   END FUNCTION ecp_rel_device

! **************************************************************************************************
!> \brief Pack active primitives and contracted polynomials into one device request.
!> \param center Rank-local orbital images and pairs.
!> \param lmax Maximum projector angular momentum.
!> \param forces Include first derivatives of the projectors.
!> \param buf Owning input and output buffers.
!> \param job Non-owning device-call descriptor.
!> \return Whether this centre fits the device interface.
! **************************************************************************************************
   LOGICAL FUNCTION pack_device(center, lmax, forces, buf, job)
      TYPE(ecp_center), INTENT(INOUT)                    :: center
      INTEGER, INTENT(IN)                                :: lmax
      LOGICAL, INTENT(IN)                                :: forces
      TYPE(ecp_packet), INTENT(INOUT), TARGET            :: buf
      TYPE(ecp_device_job), INTENT(OUT)                  :: job

      INTEGER                                            :: column, degree, extra, g, i, ip, iset, &
                                                            j, k, nangle, nc, nh, np, nr, ns, nt, &
                                                            offset, order, s, term
      REAL(dp)                                           :: empty(0, 0), unused

      pack_device = .FALSE.
      nr = SIZE(buf%nodes)
      nh = (lmax + 1)**2
      k = 0
      np = 0
      nt = 0
      nangle = 0
      order = 0
      extra = MERGE(1, 0, forces)
      DO i = 1, center%count
         ASSOCIATE (site => center%sites(i))
            degree = MAXVAL(site%basis%lmax(:site%basis%nset)) + extra
            order = MAX(order, degree + lmax)
            nangle = nangle + ncoset(degree)*nh*(degree + lmax + 1)
            DO g = 1, SIZE(site%groups)
               ASSOCIATE (group => site%groups(g))
                  group%offset = k
                  k = k + group%nsgf
                  nc = ncoset(site%basis%lmax(group%iset) + extra)
                  np = np + group%last - group%first + 1
                  nt = nt + group%nsgf*nc*(group%last - group%first + 1)
               END ASSOCIATE
            END DO
         END ASSOCIATE
      END DO
      IF (k == 0) RETURN
      ! Both the projection and the centre block use 32-bit BLAS dimensions.
      ! Avoid quadratic host staging larger than the projection itself.
      ! Fall back to the tiled CPU path for very wide or oversized centres.
      IF (nr > ((HUGE(k)/4)/k)/nh) RETURN
      IF (ALLOCATED(buf%quadrature) .AND. k > nr*nh) RETURN
      IF (nt > HUGE(k)/4 .OR. np > (HUGE(k)/nr)/(order + 1)) RETURN
      ALLOCATE (buf%angles(nangle), buf%columns(0:k), buf%terms(4, nt), buf%coeff(0:3, nt), buf%exps(2, np))
      IF (ALLOCATED(buf%quadrature)) THEN
         ALLOCATE (buf%v(k, k), buf%d(k, k*extra), buf%gradient(3, k*extra), buf%weights(nr*nh))
         CALL expand_metric(buf%quadrature, buf%weights)
         unused = 0.0_dp
         IF (forces) CALL scatter(center, 1, empty, buf%d, unused)
      END IF
      offset = 0
      np = 0
      term = 0
      DO i = 1, center%count
         ASSOCIATE (site => center%sites(i))
            ASSOCIATE (basis => site%basis)
               ! The cache may include a derivative order not needed in this pass.
               degree = MAXVAL(basis%lmax(:basis%nset)) + extra
               ns = ncoset(degree)
               nangle = ns*nh*(degree + lmax + 1)
               buf%angles(offset + 1:offset + nangle) = RESHAPE(site%angular(:ns, :, :degree + lmax), [nangle])
               DO g = 1, SIZE(site%groups)
                  ASSOCIATE (group => site%groups(g))
                     iset = group%iset
                     CALL project_coefficients(basis, site%shift, site%r, group, extra)
                     nc = SIZE(group%coeff, 1)
                     DO ip = group%first, group%last
                        buf%exps(:, np + ip - group%first + 1) = [basis%zet(ip, iset), site%dist]
                     END DO
                     DO j = 1, group%nsgf
                        column = group%offset + j
                        buf%columns(column - 1) = term
                        DO ip = group%first, group%last
                           DO s = 1, nc
                              IF (ALL(group%coeff(s, j, :, ip) == 0.0_dp)) CYCLE
                              term = term + 1
                              buf%terms(:, term) = [np + ip - group%first, offset + s - 1, ns, SUM(indco(:, s))]
                              buf%coeff(:, term) = 0.0_dp
                              buf%coeff(0:3*extra, term) = group%coeff(s, j, :, ip)
                           END DO
                        END DO
                     END DO
                     DEALLOCATE (group%coeff)
                     np = np + group%last - group%first + 1
                  END ASSOCIATE
               END DO
               offset = offset + nangle
            END ASSOCIATE
         END ASSOCIATE
      END DO
      buf%columns(k) = term
      nangle = offset
      IF (term == 0) RETURN
      job = ecp_device_job(nr, nh, order, k, np, nangle, term, extra, C_LOC(buf%nodes), c_null_ptr, &
                           C_LOC(buf%exps), C_LOC(buf%angles), C_LOC(buf%columns), C_LOC(buf%terms), &
                           C_LOC(buf%coeff), c_null_ptr, c_null_ptr, c_null_ptr)
      IF (ALLOCATED(buf%quadrature)) THEN
         job%weights = C_LOC(buf%weights)
         job%v = C_LOC(buf%v)
      END IF
      IF (ALLOCATED(buf%d) .AND. forces) THEN
         job%density = C_LOC(buf%d)
         job%gradient = C_LOC(buf%gradient)
      END IF
      pack_device = .TRUE.
   END FUNCTION pack_device

! **************************************************************************************************
!> \brief Scatter the returned matrix and accumulate the gradient for each orbital image.
!> \param center Rank-local orbital images and pairs.
!> \param forces Include first derivatives of the projectors.
!> \param buf Completed device request.
!> \param atom_energy Contribution to the per-atom core energy.
! **************************************************************************************************
   SUBROUTINE unpack_device(center, forces, buf, atom_energy)
      TYPE(ecp_center), INTENT(INOUT)                    :: center
      LOGICAL, INTENT(IN)                                :: forces
      TYPE(ecp_packet), INTENT(IN)                       :: buf
      REAL(dp), INTENT(INOUT)                            :: atom_energy

      INTEGER                                            :: g, i
      REAL(dp)                                           :: empty(0, 0)

      CALL scatter(center, 1, buf%v, empty, atom_energy)
      IF (forces) THEN
         DO i = 1, center%count
            ASSOCIATE (site => center%sites(i))
               DO g = 1, SIZE(site%groups)
                  ASSOCIATE (group => site%groups(g))
                     site%gradient = site%gradient + SUM(buf%gradient(:, group%offset + 1:group%offset + group%nsgf), DIM=2)
                  END ASSOCIATE
               END DO
            END ASSOCIATE
         END DO
      END IF
   END SUBROUTINE unpack_device
#endif
END MODULE semilocal_ecp
