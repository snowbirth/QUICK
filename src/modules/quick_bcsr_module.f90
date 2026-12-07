!---------------------------------------------------------------------!
! quick_bcsr_module                                                   !
!                                                                     !
! Block compressed sparse row (BCSR) storage for AO matrices whose    !
! nonzeros come in dense atom-pair blocks, as the divide and conquer  !
! density and Fock matrices do.                                       !
!                                                                     !
! The pattern says which atom pairs (A,B) have a stored block; the    !
! values of every stored block are kept back to back in one array,    !
! each block column-major, nbf(A) x nbf(B):                           !
!                                                                     !
!   row_ptr(A) .. row_ptr(A+1)-1   blocks of row A                    !
!   col_atom(k)                    column atom B of block k           !
!   blk_off(k)                     values of block k start at         !
!                                  val(blk_off(k)+1)                  !
!                                                                     !
! Element (mu, nu) of block k, with mu the i-th AO of A and nu the    !
! j-th AO of B, is val(blk_off(k) + (j-1)*nbf(A) + i). A pair that is  !
! not stored is an exact zero.                                        !
!                                                                     !
! Both triangles are stored. Offsets and value counts are 64-bit: at  !
! 10^5 atoms the number of stored values passes 2^31.                 !
!                                                                     !
! The patterns themselves (type, builder from plain arrays, lookup)   !
! are in quick_dnc_pattern_module, which the screening and CFMM use   !
! without this module. Tested on its own by src/quick_bcsr_test.f90.  !
!---------------------------------------------------------------------!
module quick_bcsr_module

   use iso_fortran_env, only: int64, real64
   ! the patterns (which atom pairs are stored) come from the DnC pattern
   ! module; this module adds the stored values
   use quick_dnc_pattern_module, only: bcsr_pattern => dnc_pattern, &
        bcsr_pattern_from_subsystems => dnc_pattern_from_subsystems, &
        bcsr_pattern_free => dnc_pattern_free, bcsr_find => dnc_pattern_find, &
        BCSR_DENSITY_PATTERN => DNC_DENSITY_PATTERN, BCSR_FOCK_PATTERN => DNC_FOCK_PATTERN

   implicit none
   private

   public :: bcsr_pattern, bcsr_matrix
   public :: bcsr_pattern_from_subsystems, bcsr_pattern_free
   public :: bcsr_create, bcsr_free, bcsr_zero, bcsr_copy, bcsr_scale, bcsr_axpy, bcsr_dot
   public :: bcsr_find, bcsr_get, bcsr_add_element, bcsr_add_block, bcsr_block_maxabs, bcsr_maxabs
   public :: bcsr_from_dense, bcsr_to_dense
   public :: BCSR_DENSITY_PATTERN, BCSR_FOCK_PATTERN



   type :: bcsr_matrix
      type(bcsr_pattern), pointer :: pat => null()
      real(real64), allocatable :: val(:)           ! (nval)
   end type bcsr_matrix

contains





   ! A matrix on a pattern, all zeros. The pattern must outlive the matrix.
   subroutine bcsr_create(m, pat)
      type(bcsr_matrix), intent(inout) :: m
      type(bcsr_pattern), target, intent(in) :: pat
      call bcsr_free(m)
      m%pat => pat
      allocate(m%val(pat%nval))
      m%val = 0.0_real64
   end subroutine bcsr_create


   subroutine bcsr_free(m)
      type(bcsr_matrix), intent(inout) :: m
      if (allocated(m%val)) deallocate(m%val)
      m%pat => null()
   end subroutine bcsr_free


   subroutine bcsr_zero(m)
      type(bcsr_matrix), intent(inout) :: m
      m%val = 0.0_real64
   end subroutine bcsr_zero


   ! y = x (same pattern)
   subroutine bcsr_copy(x, y)
      type(bcsr_matrix), intent(in) :: x
      type(bcsr_matrix), intent(inout) :: y
      call require_same_pattern(x, y)
      y%val = x%val
   end subroutine bcsr_copy


   subroutine bcsr_scale(m, alpha)
      type(bcsr_matrix), intent(inout) :: m
      real(real64), intent(in) :: alpha
      m%val = alpha * m%val
   end subroutine bcsr_scale


   ! y = alpha*x + y (same pattern)
   subroutine bcsr_axpy(alpha, x, y)
      real(real64), intent(in) :: alpha
      type(bcsr_matrix), intent(in) :: x
      type(bcsr_matrix), intent(inout) :: y
      call require_same_pattern(x, y)
      y%val = y%val + alpha * x%val
   end subroutine bcsr_axpy


   ! sum over all stored elements of x(mu,nu)*y(mu,nu) (same pattern)
   real(real64) function bcsr_dot(x, y) result(d)
      type(bcsr_matrix), intent(in) :: x, y
      call require_same_pattern(x, y)
      d = dot_product(x%val, y%val)
   end function bcsr_dot


   real(real64) function bcsr_maxabs(m) result(r)
      type(bcsr_matrix), intent(in) :: m
      r = 0.0_real64
      if (size(m%val) > 0) r = maxval(abs(m%val))
   end function bcsr_maxabs




   ! Element (mu,nu) by global AO labels; zero outside the pattern.
   real(real64) function bcsr_get(m, mu, nu) result(x)
      type(bcsr_matrix), intent(in) :: m
      integer, intent(in) :: mu, nu
      integer(int64) :: idx
      idx = element_index(m%pat, mu, nu)
      if (idx == 0) then
         x = 0.0_real64
      else
         x = m%val(idx)
      endif
   end function bcsr_get


   ! m(mu,nu) += x. ok = .false. (and nothing added) if (mu,nu) is outside
   ! the pattern; the caller decides whether that is an error.
   subroutine bcsr_add_element(m, mu, nu, x, ok)
      type(bcsr_matrix), intent(inout) :: m
      integer, intent(in) :: mu, nu
      real(real64), intent(in) :: x
      logical, intent(out) :: ok
      integer(int64) :: idx
      idx = element_index(m%pat, mu, nu)
      ok = idx /= 0
      if (ok) m%val(idx) = m%val(idx) + x
   end subroutine bcsr_add_element


   ! m[A,B] += w * blk, blk dense nbf(A) x nbf(B). ok = .false. if the
   ! block is not stored.
   subroutine bcsr_add_block(m, a, b, blk, w, ok)
      type(bcsr_matrix), intent(inout) :: m
      integer, intent(in) :: a, b
      real(real64), intent(in) :: blk(:,:), w
      logical, intent(out) :: ok
      integer :: k, j, na
      integer(int64) :: off
      k = bcsr_find(m%pat, a, b)
      ok = k /= 0
      if (.not. ok) return
      na = m%pat%nbf(a)
      off = m%pat%blk_off(k)
      do j = 1, m%pat%nbf(b)
         m%val(off+int(j-1,int64)*na+1 : off+int(j-1,int64)*na+na) = &
              m%val(off+int(j-1,int64)*na+1 : off+int(j-1,int64)*na+na) + w * blk(1:na, j)
      enddo
   end subroutine bcsr_add_block


   ! max |m| over rows i1..i2 of atom A and columns j1..j2 of atom B (local
   ! AO indices within the atoms), e.g. one shell pair. Zero if not stored.
   real(real64) function bcsr_block_maxabs(m, a, b, i1, i2, j1, j2) result(r)
      type(bcsr_matrix), intent(in) :: m
      integer, intent(in) :: a, b, i1, i2, j1, j2
      integer :: k, i, j, na
      integer(int64) :: off
      r = 0.0_real64
      k = bcsr_find(m%pat, a, b)
      if (k == 0) return
      na = m%pat%nbf(a)
      off = m%pat%blk_off(k)
      do j = j1, j2
         do i = i1, i2
            r = max(r, abs(m%val(off + int(j-1,int64)*na + i)))
         enddo
      enddo
   end function bcsr_block_maxabs


   ! Copy the stored blocks of a dense nbasis x nbasis matrix. Elements
   ! outside the pattern are ignored.
   subroutine bcsr_from_dense(m, dense)
      type(bcsr_matrix), intent(inout) :: m
      real(real64), intent(in) :: dense(:,:)
      integer :: a, b, k, i0, j0, na, nb, j
      integer(int64) :: off
      do a = 1, m%pat%natom
         na = m%pat%nbf(a)
         i0 = m%pat%ao_first(a) - 1
         do k = m%pat%row_ptr(a), m%pat%row_ptr(a+1)-1
            b = m%pat%col_atom(k)
            nb = m%pat%nbf(b)
            j0 = m%pat%ao_first(b) - 1
            off = m%pat%blk_off(k)
            do j = 1, nb
               m%val(off+int(j-1,int64)*na+1 : off+int(j-1,int64)*na+na) = dense(i0+1:i0+na, j0+j)
            enddo
         enddo
      enddo
   end subroutine bcsr_from_dense


   ! Dense nbasis x nbasis copy; zero outside the pattern. For testing and
   ! for small systems only.
   subroutine bcsr_to_dense(m, dense)
      type(bcsr_matrix), intent(in) :: m
      real(real64), intent(out) :: dense(:,:)
      integer :: a, b, k, i0, j0, na, nb, j
      integer(int64) :: off
      dense = 0.0_real64
      do a = 1, m%pat%natom
         na = m%pat%nbf(a)
         i0 = m%pat%ao_first(a) - 1
         do k = m%pat%row_ptr(a), m%pat%row_ptr(a+1)-1
            b = m%pat%col_atom(k)
            nb = m%pat%nbf(b)
            j0 = m%pat%ao_first(b) - 1
            off = m%pat%blk_off(k)
            do j = 1, nb
               dense(i0+1:i0+na, j0+j) = m%val(off+int(j-1,int64)*na+1 : off+int(j-1,int64)*na+na)
            enddo
         enddo
      enddo
   end subroutine bcsr_to_dense


   !------------------------------------------------------------------
   ! internal
   !------------------------------------------------------------------

   ! 1-based index into val of element (mu,nu), 0 if not stored
   integer(int64) function element_index(pat, mu, nu) result(idx)
      type(bcsr_pattern), intent(in) :: pat
      integer, intent(in) :: mu, nu
      integer :: a, b, k
      a = pat%ao_atom(mu)
      b = pat%ao_atom(nu)
      k = bcsr_find(pat, a, b)
      if (k == 0) then
         idx = 0
      else
         idx = pat%blk_off(k) + int(nu - pat%ao_first(b), int64) * pat%nbf(a) + (mu - pat%ao_first(a) + 1)
      endif
   end function element_index


   subroutine require_same_pattern(x, y)
      type(bcsr_matrix), intent(in) :: x, y
      if (.not. associated(x%pat, y%pat)) then
         if (size(x%val) /= size(y%val)) error stop 'quick_bcsr_module: matrices on different patterns'
      endif
   end subroutine require_same_pattern


   ! insertion sort; rows hold O(100) columns

end module quick_bcsr_module
