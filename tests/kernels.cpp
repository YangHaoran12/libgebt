// Physics gates for the beam element kernels. Each check pins a property that a wrong
// transcription would break; see the porting report S3 and S4.8 for the reasoning.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

#include "gebt/elements/beams.hpp"
#include "gebt/math/quaternion.hpp"
#include "gebt/model/model.hpp"
#include "gebt/state/integrator.hpp"
#include "gebt/system/beam_kernels.hpp"

using namespace gebt;

int failures = 0;
void Check(bool ok, const char* what, double got = 0) {
    if (!ok) {
        std::printf("FAIL %-44s (%.6e)\n", what, got);
        ++failures;
    }
}

namespace {

Model MakeStraight(double EA, double EI, double L) {
    Model m;
    m.gravity = {0., 0., 0.};
    Node n0, n1;
    n0.s = 0.;
    n1.s = 1.;
    n0.x0 = {0., 0., 0.};
    n1.x0 = {L, 0., 0.};
    m.AddNode(n0);
    m.AddNode(n1);

    Mat6 M = Mat6::Zero();
    Mat6 C = Mat6::Zero();
    // section order: [axial, shear1, shear2, bend1, bend2, torsion]
    C(0, 0) = EA;
    C(1, 1) = 0.8 * EA;
    C(2, 2) = 0.8 * EA;
    C(3, 3) = EI;
    C(4, 4) = EI;
    C(5, 5) = EI;
    M(0, 0) = M(1, 1) = M(2, 2) = 1.0;
    M(3, 3) = M(4, 4) = M(5, 5) = 1e-2;

    BeamElement b;
    b.node_ids = {0, 1};
    b.sections.push_back(BeamSection{0., M, C});
    b.sections.push_back(BeamSection{1., M, C});
    b.quadrature = {{-0.5, 1.0}, {0.5, 1.0}};  // weights sum to 2
    m.AddBeamElement(b);
    return m;
}

double StiffnessDifference(const elements::BeamElementData& beam, const State& state) {
    auto params = StepParameters::FromRhoInf(false, 1, 1., 0.);
    params.include_tangent = false;
    system::ElementTangentBlocks tangent;
    system::IntegrateTangent(beam, state, params, tangent);

    const double h = 1e-5;
    double error = 0., ref = 0.;
    for (int j = 0; j < beam.n_nodes; ++j) {
        const int node = beam.node_state_index[j];
        for (int d = 0; d < 6; ++d) {
            State plus = state, minus = state;
            if (d < 3) {
                plus.u[node](d) += h;
                minus.u[node](d) -= h;
            } else {
                const Vec3 delta = h * Vec3::Unit(d - 3);
                plus.r[node] = math::QuaternionCompose(math::RotationVectorToQuaternion(delta),
                                                      state.r[node]);
                minus.r[node] = math::QuaternionCompose(math::RotationVectorToQuaternion(-delta),
                                                       state.r[node]);
            }
            std::vector<Vec6> rp, rm;
            system::IntegrateResidual(beam, plus, rp);
            system::IntegrateResidual(beam, minus, rm);
            for (int i = 0; i < beam.n_nodes; ++i) {
                const Vec6 difference = (rp[i] - rm[i]) / (2. * h);
                error += (tangent.stiffness[i * beam.n_nodes + j].col(d) - difference).squaredNorm();
                ref += difference.squaredNorm();
            }
        }
    }
    return std::sqrt(error / ref);
}

}  // namespace

int main() {
    const double EA = 1e6, EI = 1e3, L = 1.0;

    // (a) reference configuration has zero residual and a symmetric mass block.
    {
        Model m = MakeStraight(EA, EI, L);
        m.Finalize();
        elements::Beams beams;
        beams.Build(m);
        State s;
        s.InitFromModel(m);

        std::vector<Vec6> R;
        system::IntegrateResidual(beams.elems[0], s, R);
        double n = 0.;
        for (auto& r : R) n += r.norm();
        Check(n < 1e-10, "undeformed residual is zero", n);

        system::ElementTangentBlocks tb;
        auto p = StepParameters::FromRhoInf(true, 5, 1e-3, 0.0);
        system::IntegrateTangent(beams.elems[0], s, p, tb);
        const int P = beams.elems[0].n_nodes;
        double asym = 0., mag = 0.;
        for (int i = 0; i < P * P; ++i) {
            asym += (tb.mass[i] - tb.mass[i].transpose()).norm();
            mag += tb.mass[i].norm();
        }
        Check(asym < 1e-12 * mag, "mass blocks symmetric", asym);
    }

    // (b) axial stretch: internal force == EA*du/L, opposite at the two ends.
    {
        Model m = MakeStraight(EA, EI, L);
        m.Finalize();
        elements::Beams beams;
        beams.Build(m);
        State s;
        s.InitFromModel(m);
        const double du = 1e-4;
        s.u[1] = Vec3{du, 0., 0.};

        std::vector<Vec6> R;
        system::IntegrateResidual(beams.elems[0], s, R);
        const double expected = EA * du / L;
        Check(std::abs(R[1](0) - expected) / expected < 1e-6, "tip axial force == EA*du/L", R[1](0));
        Check(std::abs(R[0](0) + expected) / expected < 1e-6, "root axial force == -EA*du/L",
              R[0](0));
    }

    // (c) gravity on a section with offset centre of mass produces a moment.
    {
        Model m = MakeStraight(EA, EI, L);
        m.gravity = {0., -9.81, 0.};
        m.Finalize();
        elements::Beams beams;
        beams.Build(m);
        for (auto& M6 : beams.elems[0].qp_Mstar) {
            M6(4, 0) = -0.1;
            M6(0, 4) = 0.1;
        }
        State s;
        s.InitFromModel(m);
        std::vector<Vec6> R;
        system::IntegrateResidual(beams.elems[0], s, R);
        Check(std::abs(R[0](3)) > 0., "offset-CG gravity gives a moment", R[0](3));
    }

    // (d) analytic tangent == finite-difference Jacobian.
    {
        Model m = MakeStraight(EA, EI, L);
        m.Finalize();
        elements::Beams beams;
        beams.Build(m);
        State s;
        s.InitFromModel(m);
        s.u[1] = Vec3{0., 1e-3, 0.};

        auto p = StepParameters::FromRhoInf(false, 1, 1.0, 0.0);
        state::UpdateTangentOperator(s, p);
        system::ElementTangentBlocks tb;
        system::IntegrateTangent(beams.elems[0], s, p, tb);

        std::vector<Vec6> R0, Rp;
        system::IntegrateResidual(beams.elems[0], s, R0);
        State s2 = s;
        s2.u[1](2) = 1e-9;
        system::IntegrateResidual(beams.elems[0], s2, Rp);

        const double numeric = (Rp[1](2) - R0[1](2)) / 1e-9;
        const int P = beams.elems[0].n_nodes;
        const double analytic = tb.stiffness[1 * P + 1](2, 2);
        Check(std::abs(analytic - numeric) < 1e-6 * std::abs(numeric),
              "tangent K[1][1](2,2) == dR/du", analytic - numeric);
    }

    // (e) mu = 0 removes material damping, but the gyroscopic block survives via gamma'
    //     and vanishes in a static solve. G_I is not material damping.
    {
        Model m = MakeStraight(EA, EI, L);
        m.Finalize();
        elements::Beams beams;
        beams.Build(m);
        // anisotropic inertia + spin so omega~rho - rho~omega != 0
        for (auto& M6 : beams.elems[0].qp_Mstar) {
            M6(3, 3) = 0.1;
            M6(4, 4) = 0.5;
            M6(5, 5) = 1.3;
        }
        beams.elems[0].mu = {0., 0., 0., 0., 0., 0.};
        State s;
        s.InitFromModel(m);
        for (auto& v : s.v) v = Vec6{0., 0., 0., 3.0, -2.0, 5.0};

        auto dyn = StepParameters::FromRhoInf(true, 5, 1e-3, 0.0);
        auto stat = StepParameters::FromRhoInf(false, 5, 1e-3, 0.0);
        state::UpdateTangentOperator(s, dyn);
        system::ElementTangentBlocks tD, tS;
        system::IntegrateTangent(beams.elems[0], s, dyn, tD);
        system::IntegrateTangent(beams.elems[0], s, stat, tS);
        double nD = 0., nS = 0.;
        for (auto& x : tD.damping) nD += x.norm();
        for (auto& x : tS.damping) nS += x.norm();
        Check(nD > 0., "gyroscopic block survives at mu=0 (gamma'!=0)", nD);
        Check(nS == 0., "gyroscopic block zero in a static solve", nS);
    }

    // Check every column at finite, nonuniform nodal rotations on a curved beam.
    {
        Model m = MakeStraight(60., 8., 1.);
        Node mid;
        mid.s = .5;
        mid.x0 = {.5, .1, -.05};
        mid.q0 = math::RotationVectorToQuaternion(Vec3{.3, -.2, .1});
        m.GetBeams()[0].node_ids.insert(m.GetBeams()[0].node_ids.begin() + 1, m.AddNode(mid));
        m.Finalize();
        elements::Beams beams;
        beams.Build(m);
        State s;
        s.InitFromModel(m);
        s.r[0] = math::RotationVectorToQuaternion(Vec3{.1, .3, -.2});
        s.r[1] = math::RotationVectorToQuaternion(Vec3{-.4, .1, .2});
        s.r[2] = math::RotationVectorToQuaternion(Vec3{.2, -.15, .2});
        s.u[1] = Vec3{.03, -.02, .01};

        auto& beam = beams.elems[0];
        for (auto& C : beam.qp_Cstar) {
            C(2, 5) = C(5, 2) = 1.5;
        }
        const double elastic = StiffnessDifference(beam, s);
        Check(elastic < 1e-7, "elastic stiffness at nonuniform nodal rotations", elastic);

        beam.mu = {.13, .21, .32, .18, .23, .11};
        s.v[0] = Vec6{.1, -.3, .2, .4, -.15, .2};
        s.v[1] = Vec6{.2, .15, .4, .12, .25, -.1};
        s.v[2] = Vec6{.13, .05, -.2, .1, -.2, .2};
        s.vd[1] = Vec6{.1, -.4, .3, -.1, .2, .3};
        for (auto& M : beam.qp_Mstar) {
            const Vec3 first_moment{.02, -.03, .01};
            M.block<3, 3>(0, 3) = -tilde(first_moment);
            M.block<3, 3>(3, 0) = tilde(first_moment);
            M.diagonal().tail<3>() << .7, .8, 1.2;
        }
        beam.gravity = Vec3{.4, -9.81, 2.1};
        const double mixed = StiffnessDifference(beam, s);
        Check(mixed < 1e-7, "stiffness with damping and eccentric mass", mixed);

        beam.mu.fill(0.);
        for (auto& C : beam.qp_Cstar) C.setZero();
        for (auto& v : s.v) v.setZero();
        const Vec3 gravity = beam.gravity;
        beam.gravity.setZero();
        const double inertia = StiffnessDifference(beam, s);
        Check(inertia < 1e-7, "inertial stiffness with eccentric mass", inertia);

        beam.gravity = gravity;
        for (auto& vd : s.vd) vd.setZero();
        const double grav = StiffnessDifference(beam, s);
        Check(grav < 1e-7, "gravity stiffness with eccentric mass", grav);
    }

    if (failures == 0) std::printf("kernels: ALL OK\n");
    return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
