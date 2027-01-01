!
! (C) Copyright 2026 QUICK contributors
! All rights reserved.
!
! This Source Code Form is subject to the terms of the Mozilla Public
! License, v. 2.0. If a copy of the MPL was not distributed with this
! file, You can obtain one at http://mozilla.org/MPL/2.0/.
!
#include "util.fh"
!---------------------------------------------------------------------!
! quick_dnc_pattern_module                                            !
!                                                                     !
! The divide and conquer patterns: which atom pairs (A,B) matter.     !
!                                                                     !
!   patP  density pattern: core-core and core-buffer pairs of some    !
!         subsystem. The DnC density is exactly zero outside it.      !
!   patF  Fock pattern: every pair of atoms inside some subsystem,    !
!         buffer-buffer included -- the Fock blocks the subsystems    !
!         read.                                                       !
!                                                                     !
! Stored per atom as a sorted list of partner atoms (CSR), so the     !
! size is linear in the number of atoms:                              !
!                                                                     !
!   row_ptr(A) .. row_ptr(A+1)-1   pairs of row A                     !
!   col_atom(k)                    partner atom B of pair k           !
!                                                                     !
! Used by the pair-list integral screening (quick_dnc_screen_module)   !
! and the CFMM exchange safety (quick_cfmm_module). Holds no matrix    !
! values. blk_off and nval give where each block's values would start  !
! in a block-sparse matrix on the pattern (reported, not used here).   !
!---------------------------------------------------------------------!
module quick_dnc_pattern_module

   use iso_fortran_env, only: int64

   implicit none
   private

   public :: dnc_pattern, dnc_pattern_from_subsystems, dnc_pattern_free, dnc_pattern_find
   public :: dnc_sparse_vec, dnc_pattern_gather, dnc_pattern_scatter, dnc_pattern_outside, dnc_sparse_dot
   public :: DNC_DENSITY_PATTERN, DNC_FOCK_PATTERN
   public :: patP, patF, dnc_patterns_setup

   ! Which atom pairs of a subsystem enter the pattern.
   !   density: core-core and core-buffer, the blocks the partition matrix
   !            keeps when assembling the global density (He & Merz eq 4)
   !   fock:    every pair inside a subsystem, buffer-buffer included, the
   !            blocks every subsystem Fock matrix needs
   integer, parameter :: DNC_DENSITY_PATTERN = 1
   integer, parameter :: DNC_FOCK_PATTERN    = 2

   type :: dnc_pattern
      integer :: natom = 0                          ! atoms (block rows/columns)
      integer :: nbasis = 0                         ! AOs in total
      integer :: nblk = 0                           ! stored blocks
      integer(int64) :: nval = 0                    ! stored values
      integer, allocatable :: nbf(:)                ! (natom)   AOs on atom A
      integer, allocatable :: ao_first(:)           ! (natom)   first global AO of A
      integer, allocatable :: ao_atom(:)            ! (nbasis)  atom of each global AO
      integer, allocatable :: row_ptr(:)            ! (natom+1)
      integer, allocatable :: col_atom(:)           ! (nblk)    ascending within a row
      integer(int64), allocatable :: blk_off(:)     ! (nblk)    0-based offset into val
   end type dnc_pattern

   type(dnc_pattern), target, save :: patP, patF

   ! elements of a dense matrix that are not on a pattern (nonzero ones only),
   ! key = (i-1)*n + j in ascending order (rows of atom A, then columns)
   type :: dnc_sparse_vec
      integer :: n = 0
      integer(int64), allocatable :: key(:)
      double precision, allocatable :: val(:)
   end type dnc_sparse_vec

contains

   !------------------------------------------------------------------
   ! patP and patF from the DnC partition (dcsub, dccore), once per run.
   !------------------------------------------------------------------
   subroutine dnc_patterns_setup()
      use quick_basis_module, only: quick_basis
      use quick_molspec_module, only: natom
      use quick_divcon_module, only: np, dcsub, dcsubn, dccore, dccoren

      integer, allocatable :: nbf(:), sub_ptr(:), sub_atoms(:)
      logical, allocatable :: sub_core(:)
      integer :: a, k, i, n

      if (patF%nblk > 0) return

      allocate(nbf(natom), sub_ptr(np+1))
      do a = 1, natom
         nbf(a) = quick_basis%last_basis_function(a) - quick_basis%first_basis_function(a) + 1
      enddo
      sub_ptr(1) = 1
      do k = 1, np
         sub_ptr(k+1) = sub_ptr(k) + dcsubn(k)
      enddo
      n = sub_ptr(np+1) - 1
      allocate(sub_atoms(n), sub_core(n))
      do k = 1, np
         do i = 1, dcsubn(k)
            sub_atoms(sub_ptr(k)+i-1) = dcsub(k,i)
            sub_core(sub_ptr(k)+i-1) = any(dccore(k,1:dccoren(k)) == dcsub(k,i))
         enddo
      enddo

      call dnc_pattern_from_subsystems(patP, natom, nbf, np, sub_ptr, sub_atoms, sub_core, DNC_DENSITY_PATTERN)
      call dnc_pattern_from_subsystems(patF, natom, nbf, np, sub_ptr, sub_atoms, sub_core, DNC_FOCK_PATTERN)
   end subroutine dnc_patterns_setup


   !------------------------------------------------------------------
   ! Build the pattern from a divide and conquer partition.
   !
   ! nbf(A)            AOs on atom A; AOs of an atom are contiguous and
   !                   atoms are in order, as in QUICK's basis
   ! sub_ptr(1:nsub+1) subsystem k holds sub_atoms(sub_ptr(k):sub_ptr(k+1)-1)
   ! sub_core(:)       .true. for core atoms, aligned with sub_atoms
   ! kind              DNC_DENSITY_PATTERN or DNC_FOCK_PATTERN
   !------------------------------------------------------------------
   subroutine dnc_pattern_from_subsystems(pat, natom, nbf, nsub, sub_ptr, sub_atoms, sub_core, kind)
      type(dnc_pattern), intent(inout) :: pat
      integer, intent(in) :: natom, nsub, kind
      integer, intent(in) :: nbf(natom), sub_ptr(nsub+1), sub_atoms(:)
      logical, intent(in) :: sub_core(:)

      integer, allocatable :: nsub_of(:), atom_sub_ptr(:), atom_sub(:), fill(:), mark(:), cols(:)
      integer :: a, b, k, p, q, ka, kb, ncol, nb, i
      logical :: a_core

      call dnc_pattern_free(pat)
      pat%natom = natom
      allocate(pat%nbf(natom), pat%ao_first(natom))
      pat%nbf = nbf
      pat%nbasis = 0
      do a = 1, natom
         pat%ao_first(a) = pat%nbasis + 1
         pat%nbasis = pat%nbasis + nbf(a)
      enddo
      allocate(pat%ao_atom(pat%nbasis))
      do a = 1, natom
         pat%ao_atom(pat%ao_first(a):pat%ao_first(a)+nbf(a)-1) = a
      enddo

      ! atom -> subsystems that contain it (CSR)
      allocate(nsub_of(natom), atom_sub_ptr(natom+1))
      nsub_of = 0
      do k = 1, nsub
         do p = sub_ptr(k), sub_ptr(k+1)-1
            nsub_of(sub_atoms(p)) = nsub_of(sub_atoms(p)) + 1
         enddo
      enddo
      atom_sub_ptr(1) = 1
      do a = 1, natom
         atom_sub_ptr(a+1) = atom_sub_ptr(a) + nsub_of(a)
      enddo
      allocate(atom_sub(atom_sub_ptr(natom+1)-1), fill(natom))
      fill = atom_sub_ptr(1:natom)
      do k = 1, nsub
         do p = sub_ptr(k), sub_ptr(k+1)-1
            a = sub_atoms(p)
            atom_sub(fill(a)) = p          ! position of a inside subsystem k
            fill(a) = fill(a) + 1
         enddo
      enddo

      ! Two passes over the rows: count, then fill. mark(b) == a means b is
      ! already a column of row a, so every block is stored once however
      ! many subsystems contain the pair.
      allocate(mark(natom), cols(natom), pat%row_ptr(natom+1))
      pat%row_ptr(1) = 1
      do i = 1, 2
         mark = 0
         if (i == 2) allocate(pat%col_atom(pat%row_ptr(natom+1)-1))
         do a = 1, natom
            ncol = 0
            do q = atom_sub_ptr(a), atom_sub_ptr(a+1)-1
               ka = atom_sub(q)
               k = subsystem_of(ka)
               a_core = sub_core(ka)
               do kb = sub_ptr(k), sub_ptr(k+1)-1
                  b = sub_atoms(kb)
                  if (kind == DNC_DENSITY_PATTERN .and. .not.(a_core .or. sub_core(kb))) cycle
                  if (mark(b) == a) cycle
                  mark(b) = a
                  ncol = ncol + 1
                  cols(ncol) = b
               enddo
            enddo
            if (i == 1) then
               pat%row_ptr(a+1) = pat%row_ptr(a) + ncol
            else
               call sort_ints(cols(1:ncol))
               pat%col_atom(pat%row_ptr(a):pat%row_ptr(a+1)-1) = cols(1:ncol)
            endif
         enddo
      enddo
      pat%nblk = pat%row_ptr(natom+1) - 1

      allocate(pat%blk_off(pat%nblk))
      pat%nval = 0
      do a = 1, natom
         do k = pat%row_ptr(a), pat%row_ptr(a+1)-1
            pat%blk_off(k) = pat%nval
            nb = pat%nbf(pat%col_atom(k))
            pat%nval = pat%nval + int(pat%nbf(a), int64) * int(nb, int64)
         enddo
      enddo

   contains

      ! subsystem index of position p in sub_atoms (sub_ptr is ascending)
      integer function subsystem_of(p) result(ks)
         integer, intent(in) :: p
         integer :: lo, hi, mid
         lo = 1; hi = nsub
         do while (lo < hi)
            mid = (lo + hi + 1)/2
            if (sub_ptr(mid) <= p) then
               lo = mid
            else
               hi = mid - 1
            endif
         enddo
         ks = lo
      end function subsystem_of

   end subroutine dnc_pattern_from_subsystems


   subroutine dnc_pattern_free(pat)
      type(dnc_pattern), intent(inout) :: pat
      if (allocated(pat%nbf))      deallocate(pat%nbf)
      if (allocated(pat%ao_first)) deallocate(pat%ao_first)
      if (allocated(pat%ao_atom))  deallocate(pat%ao_atom)
      if (allocated(pat%row_ptr))  deallocate(pat%row_ptr)
      if (allocated(pat%col_atom)) deallocate(pat%col_atom)
      if (allocated(pat%blk_off))  deallocate(pat%blk_off)
      pat%natom = 0; pat%nbasis = 0; pat%nblk = 0; pat%nval = 0
   end subroutine dnc_pattern_free


   ! Block index of atom pair (A,B), 0 if the block is not stored.
   integer function dnc_pattern_find(pat, a, b) result(k)
      type(dnc_pattern), intent(in) :: pat
      integer, intent(in) :: a, b
      integer :: lo, hi, mid
      k = 0
      lo = pat%row_ptr(a)
      hi = pat%row_ptr(a+1) - 1
      do while (lo <= hi)
         mid = (lo + hi)/2
         if (pat%col_atom(mid) == b) then
            k = mid
            return
         else if (pat%col_atom(mid) < b) then
            lo = mid + 1
         else
            hi = mid - 1
         endif
      enddo
   end function dnc_pattern_find


   subroutine sort_ints(v)
      integer, intent(inout) :: v(:)
      integer :: i, j, t
      do i = 2, size(v)
         t = v(i)
         j = i - 1
         do while (j >= 1)
            if (v(j) <= t) exit
            v(j+1) = v(j)
            j = j - 1
         enddo
         v(j+1) = t
      enddo
   end subroutine sort_ints

   !------------------------------------------------------------------
   ! Dense (n x n) matrix <-> values on the blocks of a pattern, in the
   ! blk_off layout: block k = (A, B) at blk_off(k), element (i of A, j of
   ! B) at blk_off(k) + (j-1)*nbf(A) + i. For a symmetric pattern (patP,
   ! patF) the sum over all pattern values of a product equals the sum
   ! over the pattern's elements of the dense matrices.
   !------------------------------------------------------------------
   subroutine dnc_pattern_gather(pat, n, m, v)
      type(dnc_pattern), intent(in) :: pat
      integer, intent(in) :: n
      double precision, intent(in) :: m(n,n)
      double precision, intent(out) :: v(*)
      integer :: a, b, k, i, j, na, nb, i0, j0
      integer(int64) :: off
      do a = 1, pat%natom
         na = pat%nbf(a)
         i0 = pat%ao_first(a) - 1
         do k = pat%row_ptr(a), pat%row_ptr(a+1)-1
            b = pat%col_atom(k)
            nb = pat%nbf(b)
            j0 = pat%ao_first(b) - 1
            off = pat%blk_off(k)
            do j = 1, nb
               do i = 1, na
                  v(off + int(j-1,int64)*na + i) = m(i0+i, j0+j)
               enddo
            enddo
         enddo
      enddo
   end subroutine dnc_pattern_gather


   ! m = the pattern values, zero elsewhere
   subroutine dnc_pattern_scatter(pat, n, v, m)
      type(dnc_pattern), intent(in) :: pat
      integer, intent(in) :: n
      double precision, intent(in) :: v(*)
      double precision, intent(out) :: m(n,n)
      integer :: a, b, k, i, j, na, nb, i0, j0
      integer(int64) :: off
      m = 0.0d0
      do a = 1, pat%natom
         na = pat%nbf(a)
         i0 = pat%ao_first(a) - 1
         do k = pat%row_ptr(a), pat%row_ptr(a+1)-1
            b = pat%col_atom(k)
            nb = pat%nbf(b)
            j0 = pat%ao_first(b) - 1
            off = pat%blk_off(k)
            do j = 1, nb
               do i = 1, na
                  m(i0+i, j0+j) = v(off + int(j-1,int64)*na + i)
               enddo
            enddo
         enddo
      enddo
   end subroutine dnc_pattern_scatter


   ! the nonzero elements of m that are not on the pattern
   subroutine dnc_pattern_outside(pat, n, m, sv)
      type(dnc_pattern), intent(in) :: pat
      integer, intent(in) :: n
      double precision, intent(in) :: m(n,n)
      type(dnc_sparse_vec), intent(inout) :: sv
      integer, allocatable :: mark(:)
      integer :: a, k, i, j, pass, cnt
      allocate(mark(pat%natom))
      mark = 0
      if (allocated(sv%key)) deallocate(sv%key)
      if (allocated(sv%val)) deallocate(sv%val)
      sv%n = 0
      do pass = 1, 2
         cnt = 0
         do a = 1, pat%natom
            do k = pat%row_ptr(a), pat%row_ptr(a+1)-1
               mark(pat%col_atom(k)) = a
            enddo
            do i = pat%ao_first(a), pat%ao_first(a) + pat%nbf(a) - 1
               do j = 1, n
                  if (mark(pat%ao_atom(j)) == a) cycle
                  if (m(i,j) == 0.0d0) cycle
                  cnt = cnt + 1
                  if (pass == 2) then
                     sv%key(cnt) = int(i-1,int64)*int(n,int64) + j
                     sv%val(cnt) = m(i,j)
                  endif
               enddo
            enddo
         enddo
         if (pass == 1) then
            if (cnt == 0) exit
            allocate(sv%key(cnt), sv%val(cnt))
            mark = 0
         endif
      enddo
      sv%n = cnt
      deallocate(mark)
   end subroutine dnc_pattern_outside


   ! sum of the products of two such element lists (matching keys)
   double precision function dnc_sparse_dot(x, y) result(d)
      type(dnc_sparse_vec), intent(in) :: x, y
      integer :: p, q
      d = 0.0d0
      p = 1
      q = 1
      do while (p <= x%n .and. q <= y%n)
         if (x%key(p) == y%key(q)) then
            d = d + x%val(p)*y%val(q)
            p = p + 1
            q = q + 1
         else if (x%key(p) < y%key(q)) then
            p = p + 1
         else
            q = q + 1
         endif
      enddo
   end function dnc_sparse_dot

end module quick_dnc_pattern_module
