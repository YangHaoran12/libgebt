#pragma once
// The dynamic_composite case, in one place, because two tests drive it:
//   tests/dynamic_composite.cpp      - kynema-fmb's own assertion (BeamDyn reference, 20% tol)
//   tests/xval_dynamic_composite.cpp - machine-level cross-check against kynema-fmb itself
//
// Case source: kynema-fmb tests/regression_tests/regression/verification/
//   dynamic_composite_beam_bending.cpp:13-93
//   clamped straight composite beam, 5 nodes, 5-pt Gauss-Legendre over the whole beam,
//   uniform section, transverse tip force 150, dt = 0.005, rho_inf = 0 (max damping),
//   max 15 Newton iterations, atol 1e-7, rtol 1e-5, 200 steps (1 s).
//
// Both tests must construct the case through this class. If a parameter changes here, the
// kynema-fmb golden in xval/golden/ is stale: regenerate it (xval/README.md).
#include <cstdint>
#include <vector>

#include "gebt/elements/beams.hpp"
#include "gebt/math/quadrature.hpp"
#include "gebt/model/model.hpp"
#include "gebt/step/step.hpp"

namespace gebt::test {

class DynamicCompositeCase {
public:
    static constexpr int kNodes = 5;
    static constexpr double kLength = 10.;
    static constexpr double kTimeStep = 0.005;
    static constexpr int kNumSteps = 200;

    explicit DynamicCompositeCase(double tip_force_z = 150.) {
        model_.gravity = {0., 0., 0.};

        // kynema places the nodes at the GLL points of order num_nodes-1 and integrates with
        // num_nodes-point Gauss-Legendre over the whole beam (SetSectionRefinement(num_nodes-1)).
        const auto gll = math::GetGllLocations(kNodes - 1);
        for (int i = 0; i < kNodes; ++i) {
            const double s = 0.5 * (gll[i] + 1.);
            Node node;
            node.s = s;
            node.x0 = Vec3{kLength * s, 0., 0.};
            ids_.push_back(model_.AddNode(node));
        }

        Mat6 M = Mat6::Zero();
        M(0, 0) = M(1, 1) = M(2, 2) = 8.538e-2;
        M(3, 3) = 1.4433e-2;
        M(4, 4) = 0.4097e-2;
        M(5, 5) = 1.0336e-2;
        Mat6 C = Mat6::Zero();
        C(0, 0) = 1368.17e3;
        C(1, 1) = 88.56e3;
        C(2, 2) = 38.78e3;
        C(3, 3) = 16.9600e3; C(3, 4) = 17.6100e3; C(3, 5) = -0.3510e3;
        C(4, 3) = 17.6100e3; C(4, 4) = 59.1200e3; C(4, 5) = -0.3700e3;
        C(5, 3) = -0.3510e3; C(5, 4) = -0.3700e3; C(5, 5) = 141.470e3;

        BeamElement beam;
        beam.node_ids = ids_;
        beam.sections.push_back(BeamSection{0., M, C});
        beam.sections.push_back(BeamSection{1., M, C});
        const auto wx = math::GetGlWeights(kNodes);
        const auto xx = math::GetGlLocations(kNodes);
        for (int k = 0; k < kNodes; ++k) beam.quadrature.push_back({xx[k], wx[k]});
        model_.AddBeamElement(beam);
        model_.AddFixedBC(ids_.front());
        model_.Finalize();

        beams_.Build(model_);
        state_.InitFromModel(model_);
        lambda_.assign(static_cast<std::size_t>(model_.Layout().n_constraint_dofs), 0.);
        state_.f[ids_.back()](2) = tip_force_z;
    }

    step::StepResult RunStep() {
        return step::SolveStep(model_, beams_, model_.SparsityPattern(), state_, lambda_, params_);
    }

    double TipDisplacement(int component) const { return state_.u[ids_.back()](component); }
    Quat TipRotation() const { return state_.r[ids_.back()]; }
    double Time() const { return static_cast<double>(state_.time_step) * kTimeStep; }

private:
    Model model_;
    std::vector<std::uint32_t> ids_;
    elements::Beams beams_;
    State state_;
    std::vector<double> lambda_;
    StepParameters params_{StepParameters::FromRhoInf(true, 15, kTimeStep, 0.0, 1e-7, 1e-5)};
};

}  // namespace gebt::test
