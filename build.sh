#!/bin/bash
set -e

case "${PRECISION:-double}" in
    single)
        PRECISION_DEFINE="-DAPAME_SINGLE_PRECISION"
        ;;
    double)
        PRECISION_DEFINE=""
        ;;
    *)
        echo "ERROR: PRECISION must be 'single' or 'double'." >&2
        exit 1
        ;;
esac

clean() {
    rm -f *.o *.mod ApameRun
    rm -f potential.dat added_mass.dat *.log
}

case "${1:-build}" in
    clean)
        clean
        ;;
    *)
        clean
        echo "Compiling six-DOF potential and added-mass solver (${PRECISION:-double} precision)..."
        # CXX/OPENMP_FLAGS/MKL_FLAGS can be overridden to use another oneAPI
        # installation or compiler wrapper.
        CXX="${CXX:-icpx}"
        OPENMP_FLAGS="${OPENMP_FLAGS:--qopenmp}"
        MKL_FLAGS="${MKL_FLAGS:--qmkl=parallel}"
        MKL_INCLUDE=""
        if [ -n "${MKLROOT:-}" ]; then
            MKL_INCLUDE="-I${MKLROOT}/include"
        fi
        RPATH_FLAGS=""
        if [ -n "${MKLROOT:-}" ]; then
            RPATH_FLAGS="${RPATH_FLAGS} -Wl,-rpath,${MKLROOT}/lib"
        fi
        if [ -n "${CMPLR_ROOT:-}" ]; then
            RPATH_FLAGS="${RPATH_FLAGS} -Wl,-rpath,${CMPLR_ROOT}/lib"
        fi
        "${CXX}" -std=c++17 -O2 ${OPENMP_FLAGS} ${PRECISION_DEFINE}         \
            ${MKL_FLAGS} ${MKL_INCLUDE}                                      \
            src/main.cpp src/logger.cpp src/panel_geometry.cpp               \
            src/panel_influence.cpp src/mesh.cpp src/panel_solver.cpp        \
            src/field.cpp src/tecplot_ascii.cpp src/tecplot_binary.cpp       \
            src/mkl_mkl.cpp                                                  \
            -o ApameRun                                                      \
            -Wl,--disable-new-dtags ${RPATH_FLAGS}
        ;;
esac
