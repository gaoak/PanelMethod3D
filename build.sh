#!/bin/bash
MKL=/apps/intel/oneapi/mkl/2024.1/lib
OMP=/apps/intel/oneapi/compiler/2024.1/lib

clean() {
    rm -f *.o *.mod ApameRun
    rm -f surface_*.vtp volume_*.vts *.vtm flow_*.vtm flow_*_*.vt?
    rm -f off_body_velocity_*.vtk off_body_velocity.pos
    rm -f velocity.pos remesh.pos *.log fort.2
}

case "${1:-build}" in
    clean) clean ;;
    *)     clean 2>/dev/null  # clean old objects first
           echo "Compiling..."
           # 1. compile utility functions (no module dependencies)
           ifort -qopenmp -c func_*.f90
           # 2. compile modules in dependency order
           ifort -qopenmp -c module_grid.f90 module_input.f90
           ifort -qopenmp -c module_influence.f90 module_rhs.f90 module_velocity.f90 module_pressure.f90 module_addedmass.f90
           # 3. compile subroutines and main (depend on modules)
           ifort -qopenmp -c subr_*.f90 apame.f90
           # 4. link
           ifort -qopenmp *.o ${MKL}/libmkl_intel_lp64.so ${MKL}/libmkl_intel_thread.so ${OMP}/libiomp5.so ${MKL}/libmkl_core.so -Wl,-rpath,${MKL} -Wl,-rpath,${OMP} -o ApameRun ;; 
esac
