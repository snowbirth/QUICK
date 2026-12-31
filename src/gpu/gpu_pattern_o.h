/*
  !---------------------------------------------------------------------!
  ! Copyright (C) 2026 QUICK contributors                               !
  !                                                                     !
  ! This Source Code Form is subject to the terms of the Mozilla Public !
  ! License, v. 2.0. If a copy of the MPL was not distributed with this !
  ! file, You can obtain one at http://mozilla.org/MPL/2.0/.            !
  !---------------------------------------------------------------------!

  GPUPAIRCUT with compact-O (DnC RHF energies): the operator on the Fock
  pattern ("pattern O"), stored once per element.

  Compact-O keeps one block per subsystem, and every Fock contribution is
  added in the kernel to each subsystem block holding the element (up to
  ~28 on trypsin, after a search over both functions' subsystem lists).
  Here the kernels add each contribution once, to the element's slot on the
  Fock pattern patF (atom pairs inside some subsystem), and a gather pass
  after the kernel fills the subsystem blocks (oCompact) from the slots, so
  everything downstream of oCompact is unchanged.

  Slot of element (row, col), 0-based basis functions:
    canonical order: atom(r) > atom(c), or the same atom and r >= c
    (each element is one slot; a contribution written as (row, col) or
    (col, row) lands in the same slot, as compact-O adds it to both
    triangles of its blocks);
    bit A*natom + C of the Fock-pattern bit mask, A = atom(r), C = atom(c):
    not set -> the pair is in no subsystem, nothing reads it (compact-O
    drops it too);
    k = rank of that bit = the patF CSR entry of (A, C);
    slot = off[k] + local(c) * nbf(A) + local(r).
  Only entries with A >= C have a block (off[k] >= 0).
*/
#ifndef QUICK_GPU_PATTERN_O_H
#define QUICK_GPU_PATTERN_O_H

__device__ static inline long long pattern_o_slot(int r, int c,
        const int* basAtom, const int* basLocal, const int* atomNbf,
        const unsigned int* fbits, const unsigned int* rank, const long long* off,
        const unsigned long long nat)
{
    int A = basAtom[r];
    int C = basAtom[c];
    if (A < C || (A == C && r < c)) {
        const int t = r; r = c; c = t;
        const int u = A; A = C; C = u;
    }
    const unsigned long long bit = (unsigned long long) A * nat + (unsigned long long) C;
    const unsigned int w = fbits[bit >> 5];
    const unsigned int b = (unsigned int) (bit & 31ull);
    if (((w >> b) & 1u) == 0u) {
        return -1;
    }
    const unsigned int k = rank[bit >> 5] + (unsigned int) __popc(w & ((1u << b) - 1u));
    return off[k] + (long long) basLocal[c] * (long long) atomNbf[A] + (long long) basLocal[r];
}

#endif
