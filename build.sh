#!/bin/bash
set -e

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
        ifx -qopenmp -c module_utils.f90
        ifx -qopenmp -c module_mesh.f90
        ifx -qopenmp -c module_influence.f90 module_rhs.f90 module_addedmass.f90
        ifx -qopenmp -c apame.f90
        ifx -qopenmp -qmkl=parallel *.o                                  \
            -Wl,--disable-new-dtags                                      \
            -Wl,-rpath,"${MKLROOT}/lib"                                  \
            -Wl,-rpath,"${CMPLR_ROOT}/lib"                               \
            -o ApameRun
        ;;
esac
