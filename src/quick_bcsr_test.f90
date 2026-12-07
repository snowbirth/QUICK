!---------------------------------------------------------------------!
! quick_bcsr_test                                                     !
!                                                                     !
! Unit tests of quick_bcsr_module against dense reference matrices,   !
! on synthetic divide and conquer partitions:                         !
!   1. a 14-atom chain with mixed atom sizes (1, 5 and 9 AOs) and      !
!      cores of one to three atoms, buffer = atoms within 2 positions  !
!   2. 250 atoms at random positions in a box, one core per atom,     !
!      buffer = atoms within a radius                                 !
! For each, both pattern kinds are checked block by block against a   !
! brute-force mask, and every operation against the dense result.     !
!                                                                     !
! Exits with status 1 on the first failure.                           !
!---------------------------------------------------------------------!
program quick_bcsr_test

   use iso_fortran_env, only: int64, real64
   use quick_bcsr_module

   implicit none

   integer :: nfail = 0

   call chain_case()
   call cluster_case()

   if (nfail > 0) then
      write(*,'(a,i0,a)') 'quick_bcsr_test: ', nfail, ' check(s) FAILED'
      stop 1
   endif
   write(*,'(a)') 'quick_bcsr_test: all checks passed'

contains

   subroutine chain_case()
      integer, parameter :: natom = 14
      integer :: nbf(natom) = [5, 1, 1, 5, 1, 5, 1, 1, 5, 9, 1, 5, 1, 1]
      ! cores: {1,2} {3} {4,5,6} {7} {8} {9,10} {11} {12,13,14}
      integer, parameter :: ncore = 8
      integer :: core_first(ncore+1) = [1, 3, 4, 7, 8, 9, 11, 12, 15]
      integer, allocatable :: sub_ptr(:), sub_atoms(:)
      logical, allocatable :: sub_core(:)
      integer :: k, a, n, p

      allocate(sub_ptr(ncore+1), sub_atoms(ncore*natom), sub_core(ncore*natom))
      p = 0
      sub_ptr(1) = 1
      do k = 1, ncore
         do a = 1, natom
            ! in the subsystem if within 2 positions of any core atom
            if (minval(abs(a - [(n, n = core_first(k), core_first(k+1)-1)])) <= 2) then
               p = p + 1
               sub_atoms(p) = a
               sub_core(p) = a >= core_first(k) .and. a < core_first(k+1)
            endif
         enddo
         sub_ptr(k+1) = p + 1
      enddo
      call run_case('chain', natom, nbf, ncore, sub_ptr, sub_atoms(1:p), sub_core(1:p))
   end subroutine chain_case


   subroutine cluster_case()
      integer, parameter :: natom = 250
      real(real64), parameter :: box = 18.0_real64, rbuf = 4.0_real64
      real(real64) :: xyz(3,natom), r(natom)
      integer :: nbf(natom), seed_size
      integer, allocatable :: seed(:), sub_ptr(:), sub_atoms(:)
      logical, allocatable :: sub_core(:)
      integer :: k, a, p

      call random_seed(size=seed_size)
      allocate(seed(seed_size))
      seed = 12345
      call random_seed(put=seed)
      call random_number(xyz)
      xyz = box * xyz
      call random_number(r)
      nbf = merge(5, 1, r < 0.55_real64)          ! heavy atom (5 AOs) or H (1 AO)

      allocate(sub_ptr(natom+1), sub_atoms(natom*natom), sub_core(natom*natom))
      p = 0
      sub_ptr(1) = 1
      do k = 1, natom
         do a = 1, natom
            if (norm2(xyz(:,a) - xyz(:,k)) <= rbuf) then
               p = p + 1
               sub_atoms(p) = a
               sub_core(p) = a == k
            endif
         enddo
         sub_ptr(k+1) = p + 1
      enddo
      call run_case('cluster', natom, nbf, natom, sub_ptr, sub_atoms(1:p), sub_core(1:p))
   end subroutine cluster_case


   subroutine run_case(name, natom, nbf, nsub, sub_ptr, sub_atoms, sub_core)
      character(len=*), intent(in) :: name
      integer, intent(in) :: natom, nsub, nbf(natom), sub_ptr(nsub+1), sub_atoms(:)
      logical, intent(in) :: sub_core(:)
      integer :: kind
      character(len=7) :: kname

      do kind = BCSR_DENSITY_PATTERN, BCSR_FOCK_PATTERN
         kname = merge('density', 'fock   ', kind == BCSR_DENSITY_PATTERN)
         call run_kind(name//'/'//trim(kname), kind, natom, nbf, nsub, sub_ptr, sub_atoms, sub_core)
      enddo
   end subroutine run_case


   subroutine run_kind(name, kind, natom, nbf, nsub, sub_ptr, sub_atoms, sub_core)
      character(len=*), intent(in) :: name
      integer, intent(in) :: kind, natom, nsub, nbf(natom), sub_ptr(nsub+1), sub_atoms(:)
      logical, intent(in) :: sub_core(:)

      type(bcsr_pattern), target :: pat
      type(bcsr_matrix) :: x, y
      logical, allocatable :: mask(:,:), aomask(:,:)
      real(real64), allocatable :: dx(:,:), dy(:,:), dd(:,:), blk(:,:)
      integer, allocatable :: first(:)
      integer :: nbasis, a, b, k, i, j, p, q, mu, nu, nblk_ref, nbad
      integer(int64) :: nval_ref
      logical :: ok, sorted
      real(real64) :: ref, got, alpha

      ! brute-force reference pattern
      allocate(mask(natom,natom), first(natom))
      mask = .false.
      do k = 1, nsub
         do p = sub_ptr(k), sub_ptr(k+1)-1
            do q = sub_ptr(k), sub_ptr(k+1)-1
               if (kind == BCSR_FOCK_PATTERN .or. sub_core(p) .or. sub_core(q)) &
                  mask(sub_atoms(p), sub_atoms(q)) = .true.
            enddo
         enddo
      enddo
      nbasis = sum(nbf)
      first(1) = 1
      do a = 2, natom
         first(a) = first(a-1) + nbf(a-1)
      enddo
      allocate(aomask(nbasis,nbasis))
      nblk_ref = 0
      nval_ref = 0
      do b = 1, natom
         do a = 1, natom
            aomask(first(a):first(a)+nbf(a)-1, first(b):first(b)+nbf(b)-1) = mask(a,b)
            if (mask(a,b)) then
               nblk_ref = nblk_ref + 1
               nval_ref = nval_ref + nbf(a)*nbf(b)
            endif
         enddo
      enddo

      call bcsr_pattern_from_subsystems(pat, natom, nbf, nsub, sub_ptr, sub_atoms, sub_core, kind)

      ! 1. pattern
      call expect(name, 'nbasis', pat%nbasis == nbasis)
      call expect(name, 'block count', pat%nblk == nblk_ref)
      call expect(name, 'value count', pat%nval == nval_ref)
      nbad = 0
      sorted = .true.
      do a = 1, natom
         do b = 1, natom
            if ((bcsr_find(pat, a, b) /= 0) .neqv. mask(a,b)) nbad = nbad + 1
         enddo
         do k = pat%row_ptr(a)+1, pat%row_ptr(a+1)-1
            if (pat%col_atom(k) <= pat%col_atom(k-1)) sorted = .false.
         enddo
      enddo
      call expect(name, 'find() agrees with mask on every atom pair', nbad == 0)
      call expect(name, 'columns strictly ascending in every row', sorted)
      call expect(name, 'pattern symmetric', all(mask .eqv. transpose(mask)))

      ! 2. dense round trip
      allocate(dx(nbasis,nbasis), dy(nbasis,nbasis), dd(nbasis,nbasis))
      call random_number(dx)
      call random_number(dy)
      dx = dx - 0.5_real64
      dy = dy - 0.5_real64
      call bcsr_create(x, pat)
      call bcsr_create(y, pat)
      call bcsr_from_dense(x, dx)
      call bcsr_from_dense(y, dy)
      dx = merge(dx, 0.0_real64, aomask)
      dy = merge(dy, 0.0_real64, aomask)
      call bcsr_to_dense(x, dd)
      call expect(name, 'from_dense/to_dense round trip', maxval(abs(dd - dx)) == 0.0_real64)

      ! 3. element access by global AO labels, inside and outside the pattern
      nbad = 0
      do nu = 1, nbasis
         do mu = 1, nbasis
            if (bcsr_get(x, mu, nu) /= dx(mu,nu)) nbad = nbad + 1
         enddo
      enddo
      call expect(name, 'get() equals the dense element everywhere', nbad == 0)

      nbad = 0
      do nu = 1, nbasis, 3
         do mu = 1, nbasis, 2
            call bcsr_add_element(x, mu, nu, 0.25_real64, ok)
            if (ok .neqv. aomask(mu,nu)) nbad = nbad + 1
            if (ok) dx(mu,nu) = dx(mu,nu) + 0.25_real64
         enddo
      enddo
      call bcsr_to_dense(x, dd)
      call expect(name, 'add_element() inside updates, outside refuses', &
                  nbad == 0 .and. maxval(abs(dd - dx)) < 1.0e-15_real64)

      ! 4. axpy, dot, scale, maxabs
      alpha = -1.75_real64
      call bcsr_axpy(alpha, x, y)
      dy = dy + alpha*dx
      call bcsr_to_dense(y, dd)
      call expect(name, 'axpy', maxval(abs(dd - dy)) < 1.0e-14_real64)
      ref = sum(dx*dy)
      got = bcsr_dot(x, y)
      call expect(name, 'dot', abs(got - ref) < 1.0e-12_real64 * max(1.0_real64, abs(ref)))
      call bcsr_scale(y, 0.5_real64)
      dy = 0.5_real64*dy
      call expect(name, 'maxabs', abs(bcsr_maxabs(y) - maxval(abs(dy))) < 1.0e-15_real64)

      ! 5. block add (as the density scatter does) and block maxabs (as the
      !    per-shell-pair density bound does)
      nbad = 0
      do a = 1, natom, 3
         do b = 1, natom, 2
            allocate(blk(nbf(a), nbf(b)))
            call random_number(blk)
            call bcsr_add_block(y, a, b, blk, 0.5_real64, ok)
            if (ok .neqv. mask(a,b)) nbad = nbad + 1
            if (ok) dy(first(a):first(a)+nbf(a)-1, first(b):first(b)+nbf(b)-1) = &
                    dy(first(a):first(a)+nbf(a)-1, first(b):first(b)+nbf(b)-1) + 0.5_real64*blk
            deallocate(blk)
         enddo
      enddo
      call bcsr_to_dense(y, dd)
      call expect(name, 'add_block() inside updates, outside refuses', &
                  nbad == 0 .and. maxval(abs(dd - dy)) < 1.0e-14_real64)

      nbad = 0
      do a = 1, natom
         do b = 1, natom
            ! a sub-block standing in for one shell pair
            i = min(2, nbf(a)); j = min(4, nbf(b))
            got = bcsr_block_maxabs(y, a, b, 1, i, min(2,j), j)
            ref = maxval(abs(dy(first(a):first(a)+i-1, first(b)+min(2,j)-1:first(b)+j-1)))
            if (abs(got - ref) > 0.0_real64) nbad = nbad + 1
         enddo
      enddo
      call expect(name, 'block_maxabs() on every atom pair', nbad == 0)

      write(*,'(a,a,a,i0,a,i0,a,i0,a,f6.2,a)') '  ', name, ': ', natom, ' atoms, ', nbasis, ' AOs, ', &
           pat%nblk, ' blocks, ', 100.0_real64*real(pat%nval,real64)/real(nbasis,real64)**2, &
           '% of the dense matrix stored'

      call bcsr_free(x)
      call bcsr_free(y)
      call bcsr_pattern_free(pat)
   end subroutine run_kind


   subroutine expect(name, what, cond)
      character(len=*), intent(in) :: name, what
      logical, intent(in) :: cond
      if (.not. cond) then
         nfail = nfail + 1
         write(*,'(a,a,a,a)') '  FAIL ', name, ': ', what
      endif
   end subroutine expect

end program quick_bcsr_test
