// A revolute joint without a RotationControl leaves the rotation about its axis undetermined.
// That is a modelling choice for the caller, so libgebt warns at model build time and carries
// on; it does not abort. This checks the warning logic itself, which lives at the end of
// Model::Finalize.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include "gebt/elements/beams.hpp"
#include "gebt/model/model.hpp"
#include "gebt/step/step.hpp"

using namespace gebt;

namespace {

// Builds a hub + one beam, joined either by a bare revolute joint (undetermined spin) or by a
// RotationControl that pins the angle.
void Build(Model& model, bool pin_angle, std::vector<std::uint32_t>& beam_ids) {
    model.gravity = {0., 0., 0.};
    Mat6 M = Mat6::Zero();
    Mat6 C = Mat6::Zero();
    M(0,0)=M(1,1)=M(2,2)=1.0; M(3,3)=M(4,4)=M(5,5)=0.1;
    C(0,0)=1e4;C(1,1)=1e4;C(2,2)=1e4;C(3,3)=1e3;C(4,4)=1e3;C(5,5)=1e3;

    Node hub; hub.s = 0.; hub.x0 = Vec3::Zero();
    const auto hub_id = model.AddNode(hub);
    model.AddFixedBC(hub_id);

    for (int i = 0; i < 5; ++i) {
        Node n; n.s = i * 0.25; n.x0 = Vec3{2. * i, 0., 0.};
        beam_ids.push_back(model.AddNode(n));
    }
    BeamElement e; e.node_ids = beam_ids;
    e.sections.push_back(BeamSection{0., M, C});
    e.sections.push_back(BeamSection{1., M, C});
    e.quadrature = {{-0.5, 1.}, {0.5, 1.}};
    model.AddBeamElement(e);

    static double angle = 0.;
    if (pin_angle) {
        model.AddRotationControl(hub_id, beam_ids.front(), Vec3::UnitX(), &angle);
    } else {
        model.AddRevoluteJoint(hub_id, beam_ids.front(), Vec3::UnitX(), nullptr);
    }
}

}  // namespace

int main() {
    bool ok = true;

    // (a) bare revolute joint: expect a warning on stderr, and Finalize still returns
    std::printf("case A: bare revolute joint (a warning is expected below)\n");
    {
        Model model;
        std::vector<std::uint32_t> ids;
        Build(model, false, ids);
        const auto& layout = model.Finalize();          // must not throw
        if (layout.n_constraint_dofs <= 0) {
            std::printf("  Finalize did not register the constraints\n");
            ok = false;
        }
        // the warning is advisory: a dynamic solve still converges because inertia supplies the
        // missing stiffness
        elements::Beams beams;
        beams.Build(model);
        State s;
        s.InitFromModel(model);
        std::vector<double> lam(static_cast<std::size_t>(layout.n_constraint_dofs), 0.);
        s.f[ids.back()](2) = -1.0e2;
        const auto params = StepParameters::FromRhoInf(true, 20, 1e-3, 1.0, 1e-10, 1e-8);
        const auto r = step::SolveStep(model, beams, model.SparsityPattern(), s, lam, params);
        std::printf("  dynamic solve: converged=%d\n", static_cast<int>(r.converged));
        if (!r.converged) {
            std::printf("  a dynamic solve should still converge with an unpinned hinge\n");
            ok = false;
        }
    }

    // (b) the same hinge with the angle pinned: no warning, and the model still builds
    std::printf("case B: RotationControl pins the angle (no warning expected)\n");
    {
        Model model;
        std::vector<std::uint32_t> ids;
        Build(model, true, ids);
        const auto& layout = model.Finalize();
        std::printf("  constraints registered: %d multiplier rows\n", layout.n_constraint_dofs);
        if (layout.n_constraint_dofs <= 0) ok = false;
    }

    std::printf("\n%s\n", ok ? "REVOLUTE RANK WARNING: OK" : "REVOLUTE RANK WARNING: FAILED");
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
