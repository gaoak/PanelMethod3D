#include "laplaceBoundaryCondition.hpp"

namespace panel {

Real laplaceBoundaryNeumannValue(const Vec3& point, const Vec3& normal) {
    // EDIT HERE: replace the expression below with the required d(phi)/dn.
    // The default example returns normal.x, which is the Neumann condition
    // for unit translation along +x and can be checked against the Phi_Tx
    // solution of AddedMassSolver.
    static_cast<void>(point);
    return normal.x;
}

} // namespace panel
