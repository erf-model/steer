#!/usr/bin/env bash
# Build STEER on NLR Kestrel.
#
#   tools/kestrel/build_kestrel.sh cpu   # on a CPU login node
#   tools/kestrel/build_kestrel.sh gpu   # on a GPU login node (kestrel-gpu.hpc.nrel.gov)
#
# Modules: tools/kestrel/kestrel_env.sh (ERF's Kestrel profiles at the pinned
# commit). CUDA compiles need memory; on a shared node, build inside an
# allocation with enough of it, e.g.
#   salloc -A <account> --gpus=1 --mem=240G -t 01:00:00
#
# Not yet run on Kestrel.
set -euo pipefail
# The solver was called GUST until December 2026: a GUST_* variable that is set
# still sets its STEER_* variable, unless that one is set too.
for _old in $(compgen -v GUST_); do
    _old=${_old#GUST_}
    case "$_old" in ''|[!A-Za-z_]*|*[!A-Za-z0-9_]*) continue ;; esac
    eval "[ -n \"\${STEER_${_old}+x}\" ] || export STEER_${_old}=\"\${GUST_${_old}-}\""
done
unset _old

target=${1:-}
case "$target" in
    cpu|gpu) ;;
    *) echo "usage: $0 cpu|gpu" >&2; exit 2 ;;
esac

here=$(cd "$(dirname "$0")" && pwd)
src=$(cd "$here/../.." && pwd)
build="$src/build-kestrel-$target"

# shellcheck source=kestrel_env.sh
source "$here/kestrel_env.sh" "$target"

opts=(-DCMAKE_BUILD_TYPE=Release
      -DSTEER_MPI=ON
      -DCMAKE_C_COMPILER=cc
      -DCMAKE_CXX_COMPILER=CC
      -DMPIEXEC_EXECUTABLE="$(command -v srun)"
      -DMPIEXEC_NUMPROC_FLAG=-n)
if [ "$target" = gpu ]; then
    # H100: compute capability 9.0.
    opts+=(-DSTEER_GPU_BACKEND=CUDA
           -DAMReX_CUDA_ARCH=9.0
           -DCMAKE_CUDA_HOST_COMPILER=CC)
fi

git -C "$src" submodule update --init --recursive
# ABLSTEADY_BUILD_JOBS: the name before the rename to GUST (October 2026); it is still read.
cmake -S "$src" -B "$build" "${opts[@]}"
cmake --build "$build" -j "${STEER_BUILD_JOBS:-${ABLSTEADY_BUILD_JOBS:-16}}"
echo "Built $build/steer and $build/steer_refavg"
