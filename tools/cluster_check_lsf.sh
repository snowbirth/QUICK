#!/bin/bash
#----------------------------------------------------------------------
# Build one QUICK variant from this checkout and run the regression
# suite, as an LSF job. Meant to confirm that a branch builds and runs
# cleanly in every configuration (serial, MPI, CUDA, CUDA+MPI).
#
# Create the log folder once (LSF does not): mkdir -p logs
# Submit once per variant, from the top of the QUICK checkout:
#
#   KIND=serial  bsub < tools/cluster_check_lsf.sh
#   KIND=mpi     bsub < tools/cluster_check_lsf.sh
#   KIND=cuda    bsub -gpu "num=1" < tools/cluster_check_lsf.sh
#   KIND=cudampi bsub -gpu "num=2" < tools/cluster_check_lsf.sh
#
# CPU builds with GNU compilers, MPICH and OpenBLAS instead of the SDK:
#
#   KIND=serial TOOLCHAIN=gnu bsub < tools/cluster_check_lsf.sh
#   KIND=mpi    TOOLCHAIN=gnu bsub < tools/cluster_check_lsf.sh
#
# GPU builds with GNU compilers and a stand-alone CUDA toolkit (QUICK wants
# CUDA <= 12.4.1 on A100/H100):
#
#   KIND=cuda TOOLCHAIN=gnu CUDA_HOME=/opt/share/cuda-12.4 bsub -gpu "num=1" < tools/cluster_check_lsf.sh
#
# bsub passes the submitting shell's environment, so KIND reaches the
# job; options on the bsub command line override the #BSUB lines below
# (for example -q for a CPU queue for serial and mpi). Each job writes
# build-$KIND/, install-$KIND/ and check-$KIND.summary in this checkout.
#
# The CUDA build targets both GPU models of the cluster (A100: ampere,
# H100: hopper), so it runs on whichever node LSF picks.
#
# Lines marked EDIT depend on your cluster.
#----------------------------------------------------------------------
#BSUB -J quick-check
# EDIT: queue
#BSUB -q normal
#BSUB -n 8
#BSUB -R "span[hosts=1]"
# EDIT: wall time (hh:mm); the full suite takes about 1-2 h on one core
#BSUB -W 06:00
#BSUB -o logs/quick-check.%J.log
#BSUB -e logs/quick-check.%J.log

# --- EDIT: environment. QUICK does not use conda; an active conda
# environment (even "base") puts its own linker, compiler variables and
# libraries first and breaks the link, so it is removed below. Only the
# NVIDIA HPC SDK module is needed (compilers, CUDA, Open MPI).
# GPU builds use the CUDA 12 module: with plain "nvhpc" the SDK compilers
# default to CUDA 13.4 and pick up its cuBLAS/cuSOLVER headers
# (math_libs/include), which do not match the CUDA 12.9 runtime.
case ${KIND:-serial} in
  cuda|cudampi) NVHPC_MODULE=${NVHPC_MODULE:-nvhpc-hpcx-cuda12} ;;
  *)            NVHPC_MODULE=${NVHPC_MODULE:-nvhpc} ;;
esac
for v in CC CXX FC F77 F90 CPP LD AR NM RANLIB STRIP CFLAGS CXXFLAGS FFLAGS FCFLAGS \
         CPPFLAGS LDFLAGS DEBUG_CFLAGS DEBUG_CXXFLAGS DEBUG_FFLAGS CMAKE_ARGS CMAKE_PREFIX_PATH \
         CONDA_PREFIX CONDA_DEFAULT_ENV CONDA_SHLVL CONDA_BUILD_SYSROOT; do unset $v; done
strip_conda() { echo "$1" | tr ':' '\n' | grep -v -e conda -e miniforge -e mamba | paste -sd: -; }
PATH=$(strip_conda "$PATH")
LD_LIBRARY_PATH=$(strip_conda "${LD_LIBRARY_PATH:-}")
export PATH LD_LIBRARY_PATH
type module > /dev/null 2>&1 || source /etc/profile.d/modules.sh 2> /dev/null || true
# TOOLCHAIN=gnu: system gcc/gfortran, MPICH from the cluster module and an
# external OpenBLAS, instead of the NVIDIA SDK. For GPU builds also
# CUDA_HOME=<toolkit folder> (e.g. /opt/share/cuda-12.4: QUICK supports
# CUDA <= 12.4.1 on Hopper and older GPUs; later 12.x are slower there).
TOOLCHAIN=${TOOLCHAIN:-nvhpc}
if [ "$TOOLCHAIN" = gnu ]; then
  case ${KIND:-serial} in cuda|cudampi)
    [ -n "${CUDA_HOME:-}" ] && [ -x "$CUDA_HOME/bin/nvcc" ] \
      || { echo "TOOLCHAIN=gnu with KIND=${KIND} needs CUDA_HOME=<CUDA toolkit folder>"; exit 1; } ;;
  esac
  GNU_MPI_MODULE=${GNU_MPI_MODULE:-mpi/mpich-x86_64}
  OPENBLAS_DIR=${OPENBLAS_DIR:-$HOME/local/lib}
  case ${KIND:-serial} in mpi|cudampi) module load "$GNU_MPI_MODULE" ;; esac
  export LD_LIBRARY_PATH=$OPENBLAS_DIR${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
  NVHPC_MODULE="none ($(case ${KIND:-serial} in mpi|cudampi) echo "$GNU_MPI_MODULE" ;; esac))"
  : "${COMPILER_FAMILY:=GNU}" "${CC_BIN:=gcc}" "${CXX_BIN:=g++}" "${FC_BIN:=gfortran}"
else
  module use "$HOME/nvhpc/modulefiles"
  module load "$NVHPC_MODULE"
fi

set -uo pipefail
cd "${LS_SUBCWD:-$(pwd)}"
KIND=${KIND:-serial}

COMPILER_FAMILY=${COMPILER_FAMILY:-PGI}   # PGI = NVIDIA HPC SDK (nvfortran); GNU for gcc/gfortran
# QUICK's build system sets pgcc/pgc++/pgf90 (the SDK's other names for
# nvc/nvc++/nvfortran) for COMPILER=PGI; passing the same names keeps a
# second configure of an existing build folder from resetting its cache.
CC_BIN=${CC_BIN:-pgcc}
CXX_BIN=${CXX_BIN:-pgc++}
FC_BIN=${FC_BIN:-pgf90}
CUDA_ARCH=${CUDA_ARCH:-"ampere hopper"}
NPROC_BUILD=${NPROC_BUILD:-${LSB_DJOB_NUMPROC:-8}}
MPI_LAUNCH=${MPI_LAUNCH:-"mpirun -np 2"}

TOP=$(pwd)
TAG=$KIND; [ "$TOOLCHAIN" = gnu ] && TAG=$KIND-gnu   # keeps GNU and NVIDIA results apart
B=$TOP/build-$TAG
I=$TOP/install-$TAG
SUM=$TOP/check-$TAG.summary
: > "$SUM"
log() { echo "$*" | tee -a "$SUM"; }
# a job that ends early (error, wall-time limit) still says so in the summary
trap 'rc=$?; [ $rc -ne 0 ] && echo "job ended early (exit $rc) $(date); see logs/quick-check.${LSB_JOBID:-?}.log" >> "$SUM"' EXIT

OPTS=(-DCOMPILER=$COMPILER_FAMILY -DCMAKE_BUILD_TYPE=RELEASE -DENABLEF=FALSE
      -DCMAKE_C_COMPILER=$CC_BIN -DCMAKE_CXX_COMPILER=$CXX_BIN -DCMAKE_Fortran_COMPILER=$FC_BIN
      -DCMAKE_INSTALL_PREFIX=$I)
if [ "$TOOLCHAIN" = gnu ]; then
  OB=$(ls "$OPENBLAS_DIR"/libopenblas.so 2>/dev/null || ls "$OPENBLAS_DIR"/libopenblas*.so* 2>/dev/null | head -1)
  if [ -n "$OB" ]; then
    OPTS+=(-DFORCE_EXTERNAL_LIBS="blas;lapack" -DTRUST_SYSTEM_LIBS=TRUE -DBLAS_LIBRARIES=$OB -DLAPACK_LIBRARIES=$OB)
  else
    case $KIND in
      cuda|cudampi) log "OpenBLAS not found in $OPENBLAS_DIR: QUICK's own BLAS/LAPACK on the CPU side" ;;
      *) log "OpenBLAS not found in $OPENBLAS_DIR"; exit 1 ;;
    esac
  fi
fi
# The SDK keeps cuBLAS/cuSOLVER in math_libs/, not in the CUDA folder, so
# CMake does not find them on its own. QUICK supports CUDA <= 13.2; the
# SDK default (13.4) is newer, so the newest CUDA 12 of the SDK is used.
# Override with CUDA_VER=13.0 etc.
CUDA_OPTS=()
case $KIND in cuda|cudampi)
  if [ "$TOOLCHAIN" = gnu ]; then
    # a stand-alone toolkit: cuBLAS/cuSOLVER are in its lib64
    CUDA_DIR=$CUDA_HOME
    NVROOT=$CUDA_HOME
    CUDA_VER=${CUDA_VER:-$("$CUDA_DIR/bin/nvcc" --version | sed -n 's/.*release \([0-9.]*\),.*/\1/p')}
  else
    NVROOT=${NVHPC_ROOT:-$(dirname "$(dirname "$(dirname "$(command -v nvfortran)")")")}
    CUDA_VER=${CUDA_VER:-$(ls "$NVROOT/cuda" | grep '^12\.' | sort -V | tail -1)}
    CUDA_DIR=$NVROOT/cuda/$CUDA_VER
  fi
  # cuBLAS/cuSOLVER of the same CUDA major version; the SDK layout varies
  # (math_libs/12.9/..., math_libs/12/..., only libcublas.so.12, ...)
  findlib() {
    local maj=${CUDA_VER%%.*} d f
    for d in "$NVROOT/math_libs/$CUDA_VER" "$NVROOT"/math_libs/$maj* "$CUDA_DIR"; do
      [ -d "$d" ] || continue
      f=$(find -L "$d" \( -name "lib$1.so" -o -name "lib$1.so.[0-9]*" \) 2>/dev/null | sort | head -1)
      [ -n "$f" ] && { echo "$f"; return; }
    done
  }
  CUBLAS=${CUBLAS:-$(findlib cublas)}
  CUSOLVER=${CUSOLVER:-$(findlib cusolver)}
  if [ -z "$CUBLAS" ] || [ -z "$CUSOLVER" ]; then
    echo "cuBLAS/cuSOLVER for CUDA $CUDA_VER not found; math_libs has: $(ls "$NVROOT/math_libs" 2>/dev/null | tr '\n' ' ')" >> "$TOP/check-$KIND.summary"
  fi
  export PATH=$CUDA_DIR/bin:$PATH
  export LD_LIBRARY_PATH=$(dirname "${CUBLAS:-/x}"):$CUDA_DIR/lib64:$LD_LIBRARY_PATH
  # CMake's FindCUDA discards -DCUDA_cublas_LIBRARY=... on the first
  # configure (it resets its library cache when it sees a new toolkit
  # folder), so give it the library folders to search instead.
  MATHLIB_DIRS="$(dirname "${CUBLAS:-/x/x}");$(dirname "${CUSOLVER:-/x/x}")"
  export CUDA_LIB_PATH=$(dirname "${CUBLAS:-/x/x}")
  CUDA_OPTS=(-DCUDA_TOOLKIT_ROOT_DIR=$CUDA_DIR "-DCMAKE_LIBRARY_PATH=$MATHLIB_DIRS") ;;
esac

case $KIND in
  serial)  OPTS+=(-DMPI=FALSE -DCUDA=FALSE);                                RT="--serial" ;;
  mpi)     OPTS+=(-DMPI=TRUE  -DCUDA=FALSE);                                RT="--mpi" ;;
  cuda)    OPTS+=(-DMPI=FALSE -DCUDA=TRUE "-DQUICK_USER_ARCH=$CUDA_ARCH");  RT="--cuda" ; OPTS+=("${CUDA_OPTS[@]}") ;;
  cudampi) OPTS+=(-DMPI=TRUE  -DCUDA=TRUE "-DQUICK_USER_ARCH=$CUDA_ARCH");  RT="--cudampi" ; OPTS+=("${CUDA_OPTS[@]}") ;;
  *) echo "unknown KIND=$KIND (serial, mpi, cuda, cudampi)"; exit 1 ;;
esac

log "QUICK check: KIND=$KIND, TOOLCHAIN=$TOOLCHAIN, commit $(git rev-parse --short HEAD 2>/dev/null), host $(hostname), $(date)"
log "module: $NVHPC_MODULE | tools: $(command -v $FC_BIN) ($($FC_BIN --version 2>&1 | head -1)) | ld: $(command -v ld) | mpicc: $(command -v mpicc || echo none) | nvcc: $(command -v nvcc || echo none)"
case $KIND in cuda|cudampi)
  log "CUDA $CUDA_VER: $CUDA_DIR | cublas: ${CUBLAS:-NOT FOUND} | cusolver: ${CUSOLVER:-NOT FOUND}"
  log "GPU(s): ${CUDA_VISIBLE_DEVICES:-?} $(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null | sort -u | tr '\n' ' ')" ;;
esac

# ---- build -------------------------------------------------------------
cmake -S "$TOP" -B "$B" "${OPTS[@]}" > "$TOP/check-$TAG.configure.log" 2>&1 \
  || { log "CONFIGURE FAILED (see check-$TAG.configure.log)"; exit 1; }
cmake --build "$B" --parallel "$NPROC_BUILD" > "$TOP/check-$TAG.build.log" 2>&1 \
  || { log "BUILD FAILED (see check-$TAG.build.log)"; grep -m20 -i "error" "$TOP/check-$TAG.build.log" >> "$SUM"; exit 1; }
cmake --install "$B" > /dev/null 2>&1 || { log "INSTALL FAILED"; exit 1; }
log "build: OK"

# ---- full regression suite ----------------------------------------------
cd "$I"
set +u; source ./quick.rc; set -u   # quick.rc uses LIBRARY_PATH, unset outside the SDK module
case $KIND in mpi|cudampi) export DO_PARALLEL="$MPI_LAUNCH" ;; esac
# HPC-X (UCX) on one node: use shared memory (and GPU copies) only. On some
# nodes UCX's /proc shared-memory links are refused and its InfiniBand UD
# transport times out inside MPI_Init. Override with UCX_TLS=... if needed.
if [ "$TOOLCHAIN" != gnu ]; then
  case $KIND in
    mpi)     export UCX_POSIX_USE_PROC_LINK=${UCX_POSIX_USE_PROC_LINK:-n} UCX_TLS=${UCX_TLS:-self,sm} ;;
    cudampi) export UCX_POSIX_USE_PROC_LINK=${UCX_POSIX_USE_PROC_LINK:-n} UCX_TLS=${UCX_TLS:-self,sm,cuda_copy} ;;
  esac
  [ -n "${UCX_TLS:-}" ] && log "UCX: UCX_TLS=$UCX_TLS UCX_POSIX_USE_PROC_LINK=$UCX_POSIX_USE_PROC_LINK"
fi
# runtest appends to hidden per-build logs in the install folder and deletes
# them only when a run ends normally; a crashed earlier run would otherwise
# have its failures counted in this run's summary
clear_runtest_leftovers() { rm -f "$I"/.quick.*.runtest.log "$I"/.quick.*.runtest-verbose.log "$I"/.quick.*.runtest.log.lock "$I"/.quick.runtest.summary.log; }
clear_runtest_leftovers
./runtest $RT --full > "$TOP/check-$TAG.runtest.log" 2>&1
log "regression suite:"
grep -A9 "Test Summary" "$TOP/check-$TAG.runtest.log" >> "$SUM" || log "  (no summary - see check-$TAG.runtest.log)"
# GPU builds: the suite again with the per-pair GPU cutoffs (GPUPAIRCUT) on
# for every DnC HF energy test; they must match the same saved outputs.
# PAIRCUT_SUITE=0 skips this second pass.
case $KIND in
  cuda|cudampi)
    if [ "${PAIRCUT_SUITE:-1}" != 0 ]; then
      clear_runtest_leftovers
      QUICK_GPUPAIRCUT=1 ./runtest $RT --full > "$TOP/check-$TAG.paircut.runtest.log" 2>&1
      log "regression suite with QUICK_GPUPAIRCUT=1 (per-pair GPU cutoffs for DnC HF energies):"
      grep -A9 "Test Summary" "$TOP/check-$TAG.paircut.runtest.log" >> "$SUM" || log "  (no summary - see check-$TAG.paircut.runtest.log)"
      log "  test outputs saying GPUPAIRCUT ACTIVE: $(grep -rl 'GPUPAIRCUT ACTIVE' "$I/test/runs" 2>/dev/null | wc -l)" \
          "(with DnC-pattern screening: $(grep -rl 'GPUPAIRCUT ACTIVE.*DnC-pattern' "$I/test/runs" 2>/dev/null | wc -l))"
    fi ;;
esac

# ---- smoke test of the new DnC features ---------------------------------
# gly6: plain DnC (the shell loops, as before), PAIRLIST (shell-pair list
# and pattern screening), CFMM (far field; implies PAIRLIST), and CFMM with
# the far field overlapped with the GPU kernels (QUICK_CFMM_OVERLAP=1; on
# CPU builds the same as CFMM). All must give the plain DnC energy. The pattern screening runs on
# CPU builds only; the GPU keeps its own screening.
S=$TOP/check-$TAG.smoke
mkdir -p "$S" && cd "$S"
G="$TOP/test/ene_gly6_rhf_sto3g_divcon_atom.in"
cp "$G" plain.in
sed '1s/$/ PAIRLIST/' "$G" > pairlist.in
sed '1s/$/ CFMM/' "$G" > cfmm.in
cp cfmm.in cfmmov.in
# option 1 + harmonic-reduced form with the quartet statistics (under MPI
# the statistics are summed over the ranks)
sed '1s/$/ CFMM CFMM_GROUPS=1 CFMM_HRED=1/' "$G" > cfmmst.in
# per-pair GPU cutoffs (GPUPAIRCUT; on CPU builds the keyword has no effect)
sed '1s/$/ GPUPAIRCUT/' "$G" > paircut.in
sed '1s/$/ CFMM GPUPAIRCUT/' "$G" > cfmmpc.in
case $KIND in
  serial)  RUN="quick" ;;
  mpi)     RUN="$MPI_LAUNCH quick.MPI" ;;
  cuda)    RUN="quick.cuda" ;;
  cudampi) RUN="$MPI_LAUNCH quick.cuda.MPI" ;;
esac
for n in plain pairlist cfmm paircut cfmmpc; do $RUN $n.in > $n.log 2>&1; done
# GPUPAIRCUT with the dense tables kept (A/B), and with the per-cycle check
# of the pattern values against the dense cutmatrix
cp paircut.in paircutd.in
cp paircut.in paircutck.in
cp paircut.in paircutdt.in
QUICK_GPUPAIRCUT_DENSEP=1 $RUN paircutd.in > paircutd.log 2>&1
QUICK_SCREEN_CHECK=1 $RUN paircutck.in > paircutck.log 2>&1
# GPUPAIRCUT normally takes the Schwarz bounds and primitive cutoffs from the
# shell-pair list (no dense host tables); paircutdt keeps the dense tables (A/B)
QUICK_GPU_DENSE_TABLES=1 $RUN paircutdt.in > paircutdt.log 2>&1
QUICK_CFMM_OVERLAP=1 $RUN cfmmov.in > cfmmov.log 2>&1
QUICK_CFMM_STATS=1 $RUN cfmmst.in > cfmmst.log 2>&1
# compact-O (DENSDIIS: the subsystem blocks of the operator on the GPU; no
# suite test uses DnC with DENSDIIS): with GPUPAIRCUT the kernels write the
# operator once on the Fock pattern (pato), against the old per-block writes
# (patoold, QUICK_PATTERN_O=0), the dense operator (patodense,
# QUICK_COMPACT_O=0), both writes compared every gather (patock,
# QUICK_PATTERN_O_CHECK=1), the subsystem blocks gathered on the GPU instead
# of the host (patogpu, QUICK_PATTERN_O_GATHER=gpu), and with CFMM (patocf, patocfold)
sed '1s/$/ DENSDIIS GPUPAIRCUT/' "$G" > pato.in
for n in patoold patodense patock patogpu; do cp pato.in $n.in; done
sed '1s/$/ DENSDIIS CFMM GPUPAIRCUT/' "$G" > patocf.in
cp patocf.in patocfold.in
# CFMM with the far field added while the GPU kernels run (QUICK_CFMM_OVERLAP=1),
# with pattern O (patocfov), old compact-O (patocfovold) and dense O
# (patocfovd): the compact fold must keep the far field already in the Fock
# matrix; all three must equal patocf
for n in patocfov patocfovold patocfovd; do cp patocf.in $n.in; done
$RUN pato.in > pato.log 2>&1
QUICK_PATTERN_O=0 $RUN patoold.in > patoold.log 2>&1
QUICK_COMPACT_O=0 $RUN patodense.in > patodense.log 2>&1
QUICK_PATTERN_O_CHECK=1 $RUN patock.in > patock.log 2>&1
QUICK_PATTERN_O_GATHER=gpu $RUN patogpu.in > patogpu.log 2>&1
$RUN patocf.in > patocf.log 2>&1
QUICK_PATTERN_O=0 $RUN patocfold.in > patocfold.log 2>&1
QUICK_CFMM_OVERLAP=1 $RUN patocfov.in > patocfov.log 2>&1
QUICK_CFMM_OVERLAP=1 QUICK_PATTERN_O=0 $RUN patocfovold.in > patocfovold.log 2>&1
QUICK_CFMM_OVERLAP=1 QUICK_COMPACT_O=0 $RUN patocfovd.in > patocfovd.log 2>&1
REF=$(grep 'TOTAL ENERGY' "$TOP/test/saved/ene_gly6_rhf_sto3g_divcon_atom.out" | awk '{print $NF}')
log "smoke test (gly6 DnC, reference $REF):"
for n in plain pairlist cfmm cfmmov cfmmst paircut cfmmpc paircutd paircutck paircutdt; do
  log "  $n: E=$(grep 'TOTAL ENERGY' $n.out | awk '{print $NF}')  normal=$(grep -c 'Normal Termination' $n.out)" \
      "  pair-screening line: $(grep -c 'DnC PAIR SCREENING' $n.out)  CFMM lines: $(grep -c '^ CFMM' $n.out)" \
      "  GPUPAIRCUT line: $(grep -c 'GPU PAIR CUTOFFS' $n.out)  active: $(grep -c 'GPUPAIRCUT ACTIVE' $n.out)"
done
log "  cfmmst, last cycle: $(grep '^ CFMM: exact quartets' cfmmst.out | tail -1 | sed 's/, max |P|.*//')"
log "  paircut: $(grep -m1 'DnC PAIR SCREENING' paircut.out)"
log "  paircutck, largest pattern-vs-cutmatrix difference over the cycles: $(grep 'PAIR SCREENING CHECK' paircutck.out | sed 's/.*cutmatrix| = *\([0-9.E+-]*\),.*/\1/' | sort -g | tail -1)" \
    "($(grep -c 'PAIR SCREENING CHECK' paircutck.out) checks; Fock-pattern disagreements: $(grep 'PAIR SCREENING CHECK' paircutck.out | sed 's/.*disagree = *\([0-9]*\),.*/\1/' | sort -n | tail -1))"
log "  cfmmst, last cycle: $(grep '^ CFMM STATS' cfmmst.out | tail -1 | sed 's/; exchange bound.*//')"
log "compact-O / pattern O (gly6 DnC DENSDIIS; E must agree to ~1e-9 within pato..patock and within patocf..patocfovd; CPU DENSDIIS gives -1299.501837953, ~6e-6 from the Fock-DIIS reference):"
for n in pato patogpu patoold patodense patock patocf patocfold patocfov patocfovold patocfovd; do
  log "  $n: E=$(grep 'TOTAL ENERGY' $n.out | awk '{print $NF}')  normal=$(grep -c 'Normal Termination' $n.out)" \
      "  cycles=$(grep -c '^|  *[0-9][0-9]*  *-[0-9]' $n.out)  pattern-O line: $(grep -c 'operator on the Fock pattern' $n.out)" \
      "  compact-O on: $(grep -c 'GPUUseCompactO=T' $n.out)  compact-O off by env: $(grep -c 'compact-O disabled' $n.log)"
done
log "  pato: $(grep -m1 'operator on the Fock pattern' pato.out)"
log "  patock, largest pattern-vs-block difference over all gathers: $(grep 'PATTERN O CHECK' patock.log | sed 's/.*max |diff| = *\([0-9.e+-]*\),.*/\1/' | sort -g | tail -1)" \
    "($(grep -c 'PATTERN O CHECK' patock.log) gathers; largest |O|: $(grep 'PATTERN O CHECK' patock.log | sed 's/.*max |O| = *\([0-9.e+-]*\) .*/\1/' | sort -g | tail -1))"
log "done $(date)"
