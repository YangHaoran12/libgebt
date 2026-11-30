#!/bin/sh
# Builds one kynema-fmb golden generator against the installed kynema-fmb library.
#
#   ./build.sh xval/kynema/gen_dynamic_composite.cpp /tmp/gen_dynamic_composite
#
# The install is the spack build described in STATUS.md, which carries the local
# KokkosBatched rank patch (patches/README.md). It installs the COMPLETE internal header tree,
# so the interface headers used by the generators are available even though they are not part
# of the public install contract.
#
# Override any prefix through the environment if the install moves:
#   KYNEMA_FMB_PREFIX, GEBT_SPACK_TPL_ROOT (scanned for the TPL versions below), CXX.
set -eu

SRC=${1:?usage: build.sh <generator.cpp> <output-binary>}
OUT=${2:?usage: build.sh <generator.cpp> <output-binary>}

KYNEMA_FMB_PREFIX=${KYNEMA_FMB_PREFIX:-/home/yhr/spack/opt/spack/linux-skylake/kynema-fmb-main-local}
# NB: SPACK_ROOT is already exported by every spack shell as the spack *installation*
# root; using it here would silently scan the wrong directory. Own variable instead.
GEBT_SPACK_TPL_ROOT=${GEBT_SPACK_TPL_ROOT:-/home/yhr/spack/opt/spack/linux-skylake}
CXX=${CXX:-g++}

# Versions pinned to the ones the kynema-fmb install was built against (STATUS.md). They must be
# pinned, not globbed: this machine has older Kokkos trees (4.6/4.7) that lack
# libkokkosalgorithms and would be picked up by an unpinned `kokkos-*` glob.
find_pkg() {  # find_pkg <name>-<version>-<hash>
    ls -d "$GEBT_SPACK_TPL_ROOT/$1"* 2>/dev/null | head -1
}

KOKKOS=$(find_pkg kokkos-5.0.2-)
KOKKOS_KERNELS=$(find_pkg kokkos-kernels-5.0.2-)
EIGEN=$(find_pkg eigen-5.0.1-)
NETCDF=$(find_pkg netcdf-c-4.9.3-)
YAML=$(find_pkg yaml-cpp-0.8.0-)
SUITESPARSE=$(find_pkg suite-sparse-7.8.3-)

for pkg in KOKKOS KOKKOS_KERNELS EIGEN NETCDF YAML SUITESPARSE; do
    eval "value=\$$pkg"
    if [ -z "$value" ]; then
        echo "build.sh: could not find $pkg under $GEBT_SPACK_TPL_ROOT (set GEBT_SPACK_TPL_ROOT)" >&2
        exit 1
    fi
done

exec "$CXX" -std=c++20 -O2 \
    -I"$KYNEMA_FMB_PREFIX/include/KynemaFMB" \
    -I"$KOKKOS/include" -I"$KOKKOS_KERNELS/include" -I"$EIGEN/include/eigen3" \
    -I"$NETCDF/include" -I"$YAML/include" -I"$SUITESPARSE/include/suitesparse" \
    "$SRC" \
    -L"$KYNEMA_FMB_PREFIX/lib" -lkynema_fmb_library \
    -L"$KOKKOS/lib" -lkokkoscore -lkokkosalgorithms -lkokkoscontainers \
    -L"$KOKKOS_KERNELS/lib" -lkokkoskernels \
    -L"$NETCDF/lib" -lnetcdf -L"$YAML/lib" -lyaml-cpp \
    -L"$SUITESPARSE/lib" -lklu -lamd -lcolamd -lsuitesparseconfig \
    -Wl,-rpath,"$KOKKOS/lib" -Wl,-rpath,"$KOKKOS_KERNELS/lib" -Wl,-rpath,"$NETCDF/lib" \
    -Wl,-rpath,"$YAML/lib" -Wl,-rpath,"$SUITESPARSE/lib" \
    -o "$OUT"
