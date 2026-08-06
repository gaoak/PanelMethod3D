#!/usr/bin/env bash
set -euo pipefail
# USAGE:
# WING_INPUT=BodiesVirtual_0000125000.dat \
#  WING_THICKNESS=0.03 \
#  ./make_wing_mesh.sh
# User-overridable thickness; the CAD workflow intentionally has no fillet.
export WING_INPUT="${WING_INPUT:-wing1.dat}"
WING_STEM="${WING_INPUT%.dat}"
export WING_BREP="${WING_BREP:-${WING_STEM}_thickened.brep}"
export WING_FCSTD="${WING_FCSTD:-${WING_STEM}_thickened.FCStd}"
WING_OUTPUT="${WING_OUTPUT:-${WING_STEM}.msh}"
export WING_THICKNESS="${WING_THICKNESS:-0.02}"
WING_QUAD_MIN_ANGLE="${WING_QUAD_MIN_ANGLE:-45}"
WING_QUAD_MAX_ANGLE="${WING_QUAD_MAX_ANGLE:-135}"
export XDG_CONFIG_HOME="${TMPDIR:-/tmp}/wing-freecad-config"
export XDG_CACHE_HOME="${TMPDIR:-/tmp}/wing-freecad-cache"
mkdir -p "$XDG_CONFIG_HOME" "$XDG_CACHE_HOME"

module load freeCAD
# The host has no FUSE device, so ask the AppImage to extract and run itself.
freeCAD --appimage-extract-and-run freecadcmd -c < run_freecad_console.py

module load gmsh/2.14.1
gmsh "$WING_BREP" wing.geo -2 -format msh2 -o "$WING_OUTPUT"
python3 filter_quad_angles.py "$WING_OUTPUT" \
    --min-angle "$WING_QUAD_MIN_ANGLE" \
    --max-angle "$WING_QUAD_MAX_ANGLE"
python3 check_surface_mesh.py "$WING_OUTPUT" \
    --min-quad-angle "$WING_QUAD_MIN_ANGLE" \
    --max-quad-angle "$WING_QUAD_MAX_ANGLE"
