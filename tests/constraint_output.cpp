// Revolute joint output: rotation, angular velocity and angular acceleration about the hinge
// axis. kynema computes these at the end of every SolveStep
// (step.hpp:108-130, constraints/calculate_revolute_joint_output.hpp:30-90) and stores them in
// constraints.output; this checks the port against values imposed by hand.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include "gebt/elements/beams.hpp"
#include "gebt/math/quaternion.hpp"
#include "gebt/model/model.hpp"
#include "gebt/solver/assembler.hpp"
#include "gebt/state/integrator.hpp"
#include "gebt/step/step.hpp"

using namespace gebt;

namespace {

bool Check(bool ok, const char* what, double got, double want) {
    std::printf("  %-46s got %+.10e  want %+.10e  %s\n", what, got, want, ok ? "ok" : "FAIL");
    return ok;
}

}  // namespace

int main() {
    bool ok = true;

    // A hinge about x between a clamped hub and a beam root.
    Model model;
    model.gravity = {0., 0., 0.};
    Mat6 M = Mat6::Zero();
    Mat6 C = Mat6::Zero();
    M(0,0)=M(1,1)=M(2,2)=1.0; M(3,3)=M(4,4)=M(5,5)=0.1;
    C(0,0)=1e4;C(1,1)=1e4;C(2,2)=1e4;C(3,3)=1e3;C(4,4)=1e3;C(5,5)=1e3;

    Node hub; hub.s = 0.; hub.x0 = Vec3::Zero();
    const auto hub_id = model.AddNode(hub);
    model.AddFixedBC(hub_id);

    std::vector<std::uint32_t> ids;
    for (int i = 0; i < 5; ++i) {
        Node n; n.s = i * 0.25; n.x0 = Vec3{2. * i, 0., 0.};
        ids.push_back(model.AddNode(n));
    }
    BeamElement e; e.node_ids = ids;
    e.sections.push_back(BeamSection{0., M, C});
    e.sections.push_back(BeamSection{1., M, C});
    e.quadrature = {{-0.5, 1.}, {0.5, 1.}};
    model.AddBeamElement(e);
    model.AddRevoluteJoint(hub_id, ids.front(), Vec3{1., 0., 0.}, nullptr);
    model.Finalize();

    const Constraint& joint = model.GetConstraints()[1];
    if (joint.type != ConstraintType::RevoluteJoint) {
        std::printf("constraint 1 is not the revolute joint\n");
        return EXIT_FAILURE;
    }

    // (a) the projection returns exactly what was imposed about the hinge axis
    std::printf("rotation about the hinge axis:\n");
    for (double angle : {0.0, 0.1, 0.25, -0.3}) {
        State s;
        s.InitFromModel(model);
        s.r[ids.front()] = math::RotationVectorToQuaternion(Vec3{angle, 0., 0.});
        s.v[ids.front()] = Vec6{0., 0., 0., 0.7, 0., 0.};
        s.vd[ids.front()] = Vec6{0., 0., 0., -0.2, 0., 0.};
        solver::CalculateConstraintOutput(joint, s);
        ok &= Check(std::abs(joint.output[0] - angle) < 1e-12, "output[0] == imposed angle",
                    joint.output[0], angle);
    }

    // (b) velocity and acceleration project onto the same axis
    {
        State s;
        s.InitFromModel(model);
        s.r[ids.front()] = math::RotationVectorToQuaternion(Vec3{0.2, 0., 0.});
        s.v[ids.front()] = Vec6{0., 0., 0., 0.7, 0., 0.};
        s.vd[ids.front()] = Vec6{0., 0., 0., -0.2, 0., 0.};
        solver::CalculateConstraintOutput(joint, s);
        std::printf("velocity and acceleration:\n");
        ok &= Check(std::abs(joint.output[1] - 0.7) < 1e-12, "output[1] == 0.7", joint.output[1], 0.7);
        ok &= Check(std::abs(joint.output[2] + 0.2) < 1e-12, "output[2] == -0.2", joint.output[2], -0.2);
    }

    // (c) motion perpendicular to the axis does not leak into the output
    {
        State s;
        s.InitFromModel(model);
        s.r[ids.front()] = Quat{1., 0., 0., 0.};
        s.v[ids.front()] = Vec6{0., 0., 0., 0., 0.9, -0.4};   // spin about y and z, not x
        solver::CalculateConstraintOutput(joint, s);
        std::printf("motion perpendicular to the axis:\n");
        ok &= Check(std::abs(joint.output[1]) < 1e-14, "output[1] ignores off-axis spin",
                    joint.output[1], 0.);
    }

    // (d) other constraint types are left untouched
    {
        State s;
        s.InitFromModel(model);
        solver::CalculateConstraintOutput(model.GetConstraints()[0], s);   // the FixedBC
        std::printf("non-revolute constraint:\n");
        ok &= Check(model.GetConstraints()[0].output[0] == 0., "FixedBC output stays zero",
                    model.GetConstraints()[0].output[0], 0.);
    }

    std::printf("\n%s\n", ok ? "CONSTRAINT OUTPUT: OK" : "CONSTRAINT OUTPUT: FAILED");
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
