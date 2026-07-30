#!/bin/bash
set -e

MKL=/apps/intel/oneapi/mkl/2024.1/lib
OMP=/apps/intel/oneapi/compiler/2024.1/lib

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
        echo "Compiling six-DOF potential and added-mass solver..."
        ifort -qopenmp -c module_utils.f90
        ifort -qopenmp -c module_grid.f90 module_input.f90
        ifort -qopenmp -c module_influence.f90 module_rhs.f90 module_addedmass.f90
        ifort -qopenmp -c apame.f90
        ifort -qopenmp *.o \
            "${MKL}/libmkl_intel_lp64.so" \
            "${MKL}/libmkl_intel_thread.so" \
            "${OMP}/libiomp5.so" \
            "${MKL}/libmkl_core.so" \
            -Wl,-rpath,"${MKL}" -Wl,-rpath,"${OMP}" -o ApameRun
        ;;
esac
