#!/bin/bash
set -e

case "${PRECISION:-double}" in
    single)
        REAL_SIZE=32
        ;;
    double)
        REAL_SIZE=64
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
        ifx -qopenmp -real-size "${REAL_SIZE}" -c module_utils.f90 module_mkl.f90
        ifx -qopenmp -real-size "${REAL_SIZE}" -c module_influence.f90
        ifx -qopenmp -real-size "${REAL_SIZE}" -c module_mesh.f90
        ifx -qopenmp -real-size "${REAL_SIZE}" -c                         \
            module_rhs.f90 module_addedmass.f90
        ifx -qopenmp -real-size "${REAL_SIZE}" -c apame.f90
        ifx -qopenmp -real-size "${REAL_SIZE}" -qmkl=parallel *.o         \
            -Wl,--disable-new-dtags                                      \
            -Wl,-rpath,"${MKLROOT}/lib"                                  \
            -Wl,-rpath,"${CMPLR_ROOT}/lib"                               \
            -o ApameRun
        ;;
esac
