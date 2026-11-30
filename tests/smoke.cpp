// Contract smoke test: every module must link and satisfy the pinned conventions.
// This is the first gate; it does not validate physics (see cantilever.cpp).
#include <cmath>
#include <cstdio>
#include <cstdlib>

#include "gebt/math/quaternion.hpp"
#include "gebt/math/quadrature.hpp"
#include "gebt/math/types.hpp"
#include "gebt/model/model.hpp"

namespace {
int failures = 0;
void Check(bool ok, const char* what) {
    if (!ok) {
        std::printf("FAIL: %s\n", what);
        ++failures;
    }
}
}  // namespace

int main() {
    using namespace gebt;

    // --- quadrature ---
    auto gll = math::GetGllLocations(4);
    Check(gll.size() == 5, "GLL(4) has 5 points");
    Check(std::abs(gll.front() + 1.) < 1e-14 && std::abs(gll.back() - 1.) < 1e-14,
          "GLL includes both endpoints");
    auto w = math::GetGllWeights(4);
    double sw = 0.;
    for (double x : w) sw += x;
    Check(std::abs(sw - 2.) < 1e-12, "GLL weights sum to 2");

    // Lagrange interpolation reproduces nodal values (per-point API, as in kynema).
    std::vector<double> phi;
    math::LagrangeInterpWeights(gll[2], gll, phi);
    for (int j = 0; j < 5; ++j)
        Check(std::abs(phi[j] - (j == 2 ? 1. : 0.)) < 1e-12, "Lagrange is a delta at nodes");

    // --- quaternion ---
    Quat q = math::RotationVectorToQuaternion(Vec3{0.3, -0.2, 0.5});
    Mat3 R = math::QuaternionToRotationMatrix(q);
    Check((R * R.transpose() - Mat3::Identity()).norm() < 1e-12, "R(q) is orthogonal");
    Check(std::abs(R.determinant() - 1.) < 1e-12, "R(q) has det 1");

    Vec3 vec{1.2, -0.4, 2.0};
    Check(std::abs(math::RotateVectorByQuaternion(Quat{1., 0., 0., 0.}, vec) .norm() - vec.norm())
              < 1e-12, "identity quaternion preserves length");

    // E(q) q = 0 and axial(R'R^T) = 2E(q) q' at first order.
    Mat34 E = math::QuaternionDerivative(q);
    Check((E * q).norm() < 1e-12, "E(q) q = 0");

    // --- model / dof layout ---
    Model model;
    Node n0, n1;
    n0.s = 0.; n1.s = 1.; n1.x0 = Vec3{1., 0., 0.};
    auto i0 = model.AddNode(n0);
    auto i1 = model.AddNode(n1);
    Check(i0 == 0 && i1 == 1, "node ids are 0-based sequential");

    BeamElement beam;
    beam.node_ids = {i0, i1};
    beam.sections.resize(2);
    beam.quadrature = {{-1., 1.}, {1., 1.}};
    model.AddBeamElement(beam);
    model.AddFixedBC(i0);

    const auto& layout = model.Finalize();
    Check(layout.n_nodes == 2, "layout sees 2 nodes");
    Check(layout.n_system_dofs == 12, "2 beam nodes -> 12 system dofs");
    Check(layout.n_constraint_dofs == 6, "FixedBC contributes 6 rows");
    Check(layout.n_dofs == 18, "n_dofs = system + constraints");
    Check(model.IsFinalized(), "model is finalized");

    if (failures == 0) std::printf("smoke: ALL OK\n");
    return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
