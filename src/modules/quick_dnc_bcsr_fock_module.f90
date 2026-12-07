!---------------------------------------------------------------------!
! quick_dnc_bcsr_fock_module                                          !
!                                                                     !
! Two-electron Fock digestion of the divide and conquer pair-list     !
! driver into block-sparse (BCSR) storage: P is read from a BCSR copy  !
! on the density pattern (core-core and core-buffer atom pairs), and   !
! G = J - x/2 K (closed shell) or G^a,b = J - x K^a,b (open shell) is  !
! added into a BCSR buffer on the Fock pattern (every atom pair inside !
! a subsystem, the blocks Odivided slices out).                        !
!                                                                     !
! Every unique AO quartet (ij|kl) the integral code produces is        !
! digested with the usual degeneracy factor, deg = 1/2 for each of     !
! i = j, k = l and (ij) = (kl):                                        !
!                                                                     !
!   G_ij += 4 v P_kl     G_kl += 4 v P_ij              v = deg (ij|kl) !
!   G_ik -= c v P_jl     G_il -= c v P_jk                              !
!   G_jk -= c v P_il     G_jl -= c v P_ik                              !
!                                                                     !
! with c = x for a closed shell (P the total density) and c = 2x per   !
! spin for an open shell. G is accumulated as it comes, not symmetric, !
! and dnc_bcsr_end_build symmetrizes it, G <- (G + G^T)/2.             !
!                                                                     !
! The six atom-pair blocks a shell quartet touches are looked up once  !
! per quartet (dnc_bcsr_set_quartet); an element is then one index     !
! computation. A block outside the pattern reads as zero (P) or drops  !
! the contribution (G); the largest dropped contribution is recorded.  !
!---------------------------------------------------------------------!
module quick_dnc_bcsr_fock_module

   use iso_fortran_env, only: int64
   use quick_bcsr_module
   use quick_dnc_pattern_module, only: patP, patF, dnc_patterns_setup

   implicit none
   private

   public :: dnc_bcsr_on, dnc_bcsr_setup, dnc_bcsr_begin_build, dnc_bcsr_end_build
   public :: dnc_bcsr_set_quartet, dnc_bcsr_digest_cshell, dnc_bcsr_digest_oshell
   public :: dnc_bcsr_compare
   public :: patP, patF, Pa, Pb, Ga, Gb

   logical, save :: dnc_bcsr_on = .false.

   type(bcsr_matrix), save :: Pa, Pb, Ga, Gb
   logical, save :: is_open = .false.
   double precision, save :: xfac = 1.0d0
   double precision, save :: dropped = 0.0d0

   ! slots of the current quartet, atoms (A,B,C,D) of shells (I,J,K,L):
   ! 1 = AB, 2 = CD, 3 = AC, 4 = AD, 5 = BC, 6 = BD
   ! element (mu,nu) of slot s is val(base + nu*nrow + mu); valid = block stored
   integer(int64), save :: pbase(6), gbase(6)
   integer, save :: pnrow(6), gnrow(6)
   logical, save :: pvalid(6), gvalid(6)

contains

   !------------------------------------------------------------------
   ! Patterns from the DnC partition (quick_dnc_pattern_module), and
   ! whether the build digests both spins.
   !------------------------------------------------------------------
   subroutine dnc_bcsr_setup(open_shell)
      logical, intent(in) :: open_shell
      is_open = open_shell
      call dnc_patterns_setup()
   end subroutine dnc_bcsr_setup


   !------------------------------------------------------------------
   ! Start one Fock build: P (and P^b) from the dense density the build
   ! uses (P or delta P), G zeroed. x = exact-exchange coefficient.
   !------------------------------------------------------------------
   subroutine dnc_bcsr_begin_build(dense, x, denseb)
      double precision, intent(in) :: dense(:,:)
      double precision, intent(in) :: x
      double precision, intent(in), optional :: denseb(:,:)

      xfac = x
      dropped = 0.0d0
      if (.not. allocated(Pa%val)) then
         call bcsr_create(Pa, patP)
         call bcsr_create(Ga, patF)
         if (is_open) then
            call bcsr_create(Pb, patP)
            call bcsr_create(Gb, patF)
         endif
      endif
      call bcsr_from_dense(Pa, dense)
      call bcsr_zero(Ga)
      if (is_open) then
         call bcsr_from_dense(Pb, denseb)
         call bcsr_zero(Gb)
      endif
      dnc_bcsr_on = .true.
   end subroutine dnc_bcsr_begin_build


   ! Symmetrize G (and G^b); returns the largest dropped contribution.
   subroutine dnc_bcsr_end_build(maxdrop)
      double precision, intent(out) :: maxdrop
      dnc_bcsr_on = .false.
      call symmetrize(Ga)
      if (is_open) call symmetrize(Gb)
      maxdrop = dropped
   end subroutine dnc_bcsr_end_build


   subroutine symmetrize(g)
      type(bcsr_matrix), intent(inout) :: g
      integer :: a, b, k, kt, i, j, na, nb
      integer(int64) :: o1, o2
      double precision :: s

      do a = 1, g%pat%natom
         na = g%pat%nbf(a)
         do k = g%pat%row_ptr(a), g%pat%row_ptr(a+1)-1
            b = g%pat%col_atom(k)
            if (b < a) cycle
            nb = g%pat%nbf(b)
            kt = bcsr_find(g%pat, b, a)
            o1 = g%pat%blk_off(k)
            o2 = g%pat%blk_off(kt)
            do j = 1, nb
               do i = 1, na
                  if (b == a .and. i > j) cycle
                  ! (i,j) of block (a,b) and (j,i) of block (b,a)
                  s = 0.5d0 * (g%val(o1 + int(j-1,int64)*na + i) + g%val(o2 + int(i-1,int64)*nb + j))
                  g%val(o1 + int(j-1,int64)*na + i) = s
                  g%val(o2 + int(i-1,int64)*nb + j) = s
               enddo
            enddo
         enddo
      enddo
   end subroutine symmetrize


   !------------------------------------------------------------------
   ! Block lookups for a shell quartet on atoms (A,B,C,D).
   !------------------------------------------------------------------
   subroutine dnc_bcsr_set_quartet(ia, ib, ic, id)
      integer, intent(in) :: ia, ib, ic, id
      integer :: s, x(6), y(6)

      x = [ia, ic, ia, ia, ib, ib]
      y = [ib, id, ic, id, ic, id]
      do s = 1, 6
         call slot(patP, x(s), y(s), pbase(s), pnrow(s), pvalid(s))
         call slot(patF, x(s), y(s), gbase(s), gnrow(s), gvalid(s))
      enddo
   end subroutine dnc_bcsr_set_quartet


   subroutine slot(pat, a, b, base, nrow, valid)
      type(bcsr_pattern), intent(in) :: pat
      integer, intent(in) :: a, b
      integer(int64), intent(out) :: base
      integer, intent(out) :: nrow
      logical, intent(out) :: valid
      integer :: k

      k = bcsr_find(pat, a, b)
      valid = k > 0
      nrow = pat%nbf(a)
      if (valid) then
         ! val(blk_off + (nu - first(b))*nrow + (mu - first(a)) + 1)
         base = pat%blk_off(k) + 1 - int(pat%ao_first(b),int64)*nrow - pat%ao_first(a)
      else
         base = 0
      endif
   end subroutine slot


   double precision function pget(m, s, mu, nu) result(v)
      type(bcsr_matrix), intent(in) :: m
      integer, intent(in) :: s, mu, nu
      if (pvalid(s)) then
         v = m%val(pbase(s) + int(nu,int64)*pnrow(s) + mu)
      else
         v = 0.0d0
      endif
   end function pget


   subroutine gadd(m, s, mu, nu, v)
      type(bcsr_matrix), intent(inout) :: m
      integer, intent(in) :: s, mu, nu
      double precision, intent(in) :: v
      integer(int64) :: idx
      if (gvalid(s)) then
         idx = gbase(s) + int(nu,int64)*gnrow(s) + mu
         m%val(idx) = m%val(idx) + v
      else
         dropped = max(dropped, abs(v))
      endif
   end subroutine gadd


   ! degeneracy factor of the unique quartet (ij|kl)
   pure double precision function degen(i, j, k, l) result(d)
      integer, intent(in) :: i, j, k, l
      d = 1.0d0
      if (i == j) d = 0.5d0*d
      if (k == l) d = 0.5d0*d
      if (i == k .and. j == l) d = 0.5d0*d
   end function degen


   !------------------------------------------------------------------
   ! Digest one unique AO quartet (ij|kl) = y, global AO labels.
   !------------------------------------------------------------------
   subroutine dnc_bcsr_digest_cshell(i, j, k, l, y)
      integer, intent(in) :: i, j, k, l
      double precision, intent(in) :: y
      double precision :: v, cx

      v = degen(i, j, k, l) * y
      cx = xfac * v
      call gadd(Ga, 1, i, j, 4.0d0*v*pget(Pa, 2, k, l))
      call gadd(Ga, 2, k, l, 4.0d0*v*pget(Pa, 1, i, j))
      call gadd(Ga, 3, i, k, -cx*pget(Pa, 6, j, l))
      call gadd(Ga, 4, i, l, -cx*pget(Pa, 5, j, k))
      call gadd(Ga, 5, j, k, -cx*pget(Pa, 4, i, l))
      call gadd(Ga, 6, j, l, -cx*pget(Pa, 3, i, k))
   end subroutine dnc_bcsr_digest_cshell


   subroutine dnc_bcsr_digest_oshell(i, j, k, l, y)
      integer, intent(in) :: i, j, k, l
      double precision, intent(in) :: y
      double precision :: v, cx, jij, jkl

      v = degen(i, j, k, l) * y
      cx = 2.0d0 * xfac * v
      jkl = 4.0d0*v*(pget(Pa, 2, k, l) + pget(Pb, 2, k, l))
      jij = 4.0d0*v*(pget(Pa, 1, i, j) + pget(Pb, 1, i, j))
      call gadd(Ga, 1, i, j, jkl)
      call gadd(Ga, 2, k, l, jij)
      call gadd(Gb, 1, i, j, jkl)
      call gadd(Gb, 2, k, l, jij)
      call gadd(Ga, 3, i, k, -cx*pget(Pa, 6, j, l))
      call gadd(Ga, 4, i, l, -cx*pget(Pa, 5, j, k))
      call gadd(Ga, 5, j, k, -cx*pget(Pa, 4, i, l))
      call gadd(Ga, 6, j, l, -cx*pget(Pa, 3, i, k))
      call gadd(Gb, 3, i, k, -cx*pget(Pb, 6, j, l))
      call gadd(Gb, 4, i, l, -cx*pget(Pb, 5, j, k))
      call gadd(Gb, 5, j, k, -cx*pget(Pb, 4, i, l))
      call gadd(Gb, 6, j, l, -cx*pget(Pb, 3, i, k))
   end subroutine dnc_bcsr_digest_oshell


   !------------------------------------------------------------------
   ! Compare G with a dense two-electron increment gd whose lower
   ! triangle is authoritative (the old digestion; copySym later copies
   ! it up). Returns, all as max abs values:
   !   dg     |G - gd| over the stored blocks
   !   gmax   |gd| over the stored blocks
   !   gout   |gd| outside the Fock pattern (lost by the pattern)
   !   pout   |dense| outside the density pattern (not read from BCSR)
   !------------------------------------------------------------------
   subroutine dnc_bcsr_compare(g, gd, dense, dg, gmax, gout, pout)
      type(bcsr_matrix), intent(in) :: g
      double precision, intent(in) :: gd(:,:), dense(:,:)
      double precision, intent(out) :: dg, gmax, gout, pout
      integer :: mu, nu, a, b, n

      dg = 0.0d0
      gmax = 0.0d0
      gout = 0.0d0
      pout = 0.0d0
      n = g%pat%nbasis
      do nu = 1, n
         b = g%pat%ao_atom(nu)
         do mu = 1, n
            a = g%pat%ao_atom(mu)
            if (bcsr_find(patP, a, b) == 0) pout = max(pout, abs(dense(mu,nu)))
            if (bcsr_find(g%pat, a, b) == 0) then
               gout = max(gout, abs(gd(max(mu,nu), min(mu,nu))))
            else
               gmax = max(gmax, abs(gd(max(mu,nu), min(mu,nu))))
               dg = max(dg, abs(bcsr_get(g, mu, nu) - gd(max(mu,nu), min(mu,nu))))
            endif
         enddo
      enddo
   end subroutine dnc_bcsr_compare

end module quick_dnc_bcsr_fock_module
