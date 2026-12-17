#pragma once

#include "types.hpp"

namespace panel {

// User-defined Neumann boundary condition for LaplaceSolver.
//
// point  : equivalent point of the panel (panel center) in global coordinates.
// normal : unit outward normal of the panel.
// Return : prescribed d(phi)/dn on the body surface.
//
// Edit the implementation in laplaceBoundaryCondition.cpp to impose the
// boundary condition required by the application.
Real laplaceBoundaryNeumannValue(const Vec3& point, const Vec3& normal);

} // namespace panel
