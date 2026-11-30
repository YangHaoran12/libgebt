#pragma once
// Shared fixture for the rotating-beam cross-validation tests.
//
// Source of every number: kynema-fmb tests/regression_tests/regression/test_rotating_beam.cpp
//   node_s             :75-77
//   7-pt GL quadrature :79-85
//   section matrices   :21-58
// The beam is 6 GLL nodes along x over [0,10], then rigidly translated so its root sits at
// (kHubSize, 0, 0) -- the tests that need a hub add that node themselves.
//
// Used by tests/xval_rotating_beam.cpp (StepConvergence), xval_compound_rotation.cpp
// (CompoundRotationControlConstraint), xval_rotation_control.cpp (RotationControlConstraint) and
// xval_revolute_joint.cpp (RevoluteJointConstraint). Keeping one fixture is what makes those four
// tests comparable: they differ only in the constraints, never in the beam.
#include <array>
#include <cstdint>
#include <vector>

#include "gebt/elements/beams.hpp"
#include "gebt/model/model.hpp"

namespace gebt::test {

inline constexpr int kBeamNodes = 6;
inline constexpr double kHubSize = 2.;
inline constexpr double kTimeStep = 0.01;

inline constexpr std::array<double, kBeamNodes> kNodeS{
    0., 0.11747233803526763, 0.35738424175967748, 0.64261575824032247, 0.88252766196473242, 1.};

inline Mat6 BeamMassMatrix() {
    Mat6 M = Mat6::Zero();
    M(0, 0) = M(1, 1) = M(2, 2) = 8.538e-2;
    M(3, 3) = 1.4433e-2;
    M(4, 4) = 0.40972e-2;
    M(5, 5) = 1.0336e-2;
    return M;
}

inline Mat6 BeamStiffnessMatrix() {
    Mat6 C = Mat6::Zero();
    C(0, 0) = 1368.17e3;
    C(1, 1) = 88.56e3;
    C(2, 2) = 38.78e3;
    C(3, 3) = 16.9600e3; C(3, 4) = 17.6100e3; C(3, 5) = -0.3510e3;
    C(4, 3) = 17.6100e3; C(4, 4) = 59.1200e3; C(4, 5) = -0.3700e3;
    C(5, 3) = -0.3510e3; C(5, 4) = -0.3700e3; C(5, 5) = 141.470e3;
    return C;
}

inline std::vector<std::array<double, 2>> BeamQuadrature() {
    return {{-0.9491079123427585, 0.1294849661688697},
            {-0.7415311855993943, 0.27970539148927664},
            {-0.40584515137739696, 0.3818300505051189},
            {6.123233995736766e-17, 0.4179591836734694},
            {0.4058451513773971, 0.3818300505051189},
            {0.7415311855993945, 0.27970539148927664},
            {0.9491079123427585, 0.1294849661688697}};
}

// Adds the translated 6-node beam. `omega_z` reproduces kynema's
// SetBeamVelocityAboutPoint(origin, {0,0,0,0,0,omega}): v = omega x r, w = omega z-hat.
inline std::vector<std::uint32_t> AddRotatingBeam(Model& model, double omega_z = 0.) {
    std::vector<std::uint32_t> ids;
    ids.reserve(kBeamNodes);
    for (int n = 0; n < kBeamNodes; ++n) {
        Node node;
        node.s = kNodeS[n];
        const double x = kHubSize + 10. * kNodeS[n];
        node.x0 = Vec3{x, 0., 0.};
        if (omega_z != 0.) node.v0 = Vec6{0., omega_z * x, 0., 0., 0., omega_z};
        ids.push_back(model.AddNode(node));
    }
    BeamElement beam;
    beam.node_ids = ids;
    beam.sections.push_back(BeamSection{0., BeamMassMatrix(), BeamStiffnessMatrix()});
    beam.sections.push_back(BeamSection{1., BeamMassMatrix(), BeamStiffnessMatrix()});
    beam.quadrature = BeamQuadrature();
    model.AddBeamElement(beam);
    return ids;
}

// Packs (u, r) of `nodes` into one golden row. Quaternion signs are aligned with the reference
// row so q and -q compare equal (a 2*pi wrap must not read as an error).
inline std::vector<double> PackNodes(const State& state, const std::vector<std::uint32_t>& nodes,
                                     const std::vector<double>& reference) {
    std::vector<double> row;
    row.reserve(nodes.size() * 7);
    for (std::size_t n = 0; n < nodes.size(); ++n) {
        const auto id = nodes[n];
        row.push_back(state.u[id](0));
        row.push_back(state.u[id](1));
        row.push_back(state.u[id](2));
        Quat q = state.r[id];
        double dot = 0.;
        for (int k = 0; k < 4; ++k) dot += q(k) * reference[7 * n + 3 + static_cast<std::size_t>(k)];
        if (dot < 0.) q = Quat{-q};
        for (int k = 0; k < 4; ++k) row.push_back(q(k));
    }
    return row;
}

}  // namespace gebt::test
