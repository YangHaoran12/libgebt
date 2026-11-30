// Uniform distributed load delivered through the aero-interface path.
//
// The aerodynamic side lives in Python/Julia by design. Its contract with this library is:
// evaluate the load at aerodynamic sections, project onto the beam nodes with the Lagrange
// INTERPOLATION weights, and hand over a nodal load vector. That is exactly what kynema's
// AerodynamicBody::CalculateNodalLoads does (aerodynamics.cpp:486-508) with motion_interp built
// from LagrangePolynomialInterpWeights (aerodynamics.cpp:174-188).
//
// This test reproduces that path for a uniform intensity q and pins it with two checks that do
// not depend on the shear model:
//   * the load vector must carry the right total force and the right first moment,
//   * a uniform load must deflect the tip 3/8 as much as the equivalent tip force (cantilever,
//     Euler-Bernoulli), which is a ratio and therefore independent of EI and of shear.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include "gebt/elements/beams.hpp"
#include "gebt/math/quadrature.hpp"
#include "gebt/model/model.hpp"
#include "gebt/step/step.hpp"

using namespace gebt;

namespace {

struct Beam {
    Model model;
    std::vector<std::uint32_t> ids;
    std::vector<double> node_xi;
};

Beam MakeCantilever(int n_nodes, double length) {
    Beam out;
    out.model.gravity = {0., 0., 0.};
    Mat6 M = Mat6::Zero();
    Mat6 C = Mat6::Zero();
    M(0,0)=M(1,1)=M(2,2)=8.538e-2; M(3,3)=1.4433e-2; M(4,4)=0.4097e-2; M(5,5)=1.0336e-2;
    C(0,0)=1368.17e3; C(1,1)=88.56e3; C(2,2)=38.78e3;
    C(3,3)=16.9600e3; C(3,4)=17.6100e3; C(3,5)=-0.3510e3;
    C(4,3)=17.6100e3; C(4,4)=59.1200e3; C(4,5)=-0.3700e3;
    C(5,3)=-0.3510e3; C(5,4)=-0.3700e3; C(5,5)=141.470e3;

    const auto gll = math::GetGllLocations(n_nodes - 1);
    const auto gl_w = math::GetGlWeights(n_nodes);
    const auto gl_x = math::GetGlLocations(n_nodes);
    for (int i = 0; i < n_nodes; ++i) {
        out.node_xi.push_back(gll[i]);
        Node n;
        n.s = 0.5 * (gll[i] + 1.0);
        n.x0 = Vec3{length * n.s, 0., 0.};
        out.ids.push_back(out.model.AddNode(n));
    }
    BeamElement beam;
    beam.node_ids = out.ids;
    beam.sections.push_back(BeamSection{0., M, C});
    beam.sections.push_back(BeamSection{1., M, C});
    for (int k = 0; k < n_nodes; ++k) beam.quadrature.push_back({gl_x[k], gl_w[k]});
    out.model.AddBeamElement(beam);
    out.model.AddFixedBC(out.ids.front());
    out.model.Finalize();
    return out;
}

double TipUz(Beam& b, const std::vector<double>& nodal_load) {
    elements::Beams beams;
    beams.Build(b.model);
    State state;
    state.InitFromModel(b.model);
    for (std::size_t i = 0; i < b.ids.size(); ++i) state.f[b.ids[i]](2) = nodal_load[i];
    const auto params = StepParameters::FromRhoInf(false, 20, 1.0, 1.0, 1e-11, 1e-9);
    std::vector<double> lambda(static_cast<std::size_t>(b.model.Layout().n_constraint_dofs), 0.);
    step::Step(b.model, beams, b.model.SparsityPattern(), state, lambda, params);
    return state.u[b.ids.back()](2);
}

}  // namespace

int main() {
    bool ok = true;
    const int n_nodes = 15;
    const double L = 10.0;
    const double q = 1.0;

    // --- the aero-interface projection ---
    // Section forces: each GL station carries q * (L/2) * w_k, so they sum to q*L.
    const auto gl_w = math::GetGlWeights(n_nodes);
    const auto gl_x = math::GetGlLocations(n_nodes);
    const auto gll = math::GetGllLocations(n_nodes - 1);
    std::vector<double> w;
    std::vector<double> nodal(static_cast<std::size_t>(n_nodes), 0.);
    for (int i = 0; i < n_nodes; ++i) {
        double fi = 0.;
        for (int k = 0; k < n_nodes; ++k) {
            math::LagrangeInterpWeights(gl_x[k], gll, w);
            fi += q * (L / 2.0) * w[static_cast<std::size_t>(i)] * gl_w[k];
        }
        nodal[static_cast<std::size_t>(i)] = fi;
    }

    // Check 1: total force and first moment of the resulting nodal vector.
    double total = 0.;
    double moment = 0.;
    for (int i = 0; i < n_nodes; ++i) {
        total += nodal[static_cast<std::size_t>(i)];
        moment += nodal[static_cast<std::size_t>(i)] * (L * 0.5 * (gll[i] + 1.0));
    }
    std::printf("projected load vector: total = %.10e (want q*L = %.1f)\n", total, q * L);
    std::printf("                       first moment = %.10e (want q*L^2/2 = %.1f)\n",
                moment, q * L * L / 2.0);
    if (std::abs(total - q * L) > 1e-10 || std::abs(moment - q * L * L / 2.0) > 1e-9) {
        std::printf("  load vector carries the wrong resultant\n");
        ok = false;
    }

    // Check 2: shape of the deflection. A uniform load deflects the cantilever tip 3/8 of what
    // the equivalent tip force does. This ratio is independent of EI and of the shear model.
    Beam beam_u = MakeCantilever(n_nodes, L);
    Beam beam_p = MakeCantilever(n_nodes, L);
    const double u_uniform = TipUz(beam_u, nodal);
    std::vector<double> point(static_cast<std::size_t>(n_nodes), 0.);
    point.back() = q * L;
    const double u_point = TipUz(beam_p, point);
    const double ratio = u_uniform / u_point;
    std::printf("tip uz: uniform = %.8e, equivalent point = %.8e, ratio = %.6f (theory 0.375)\n",
                u_uniform, u_point, ratio);
    // The discrete Timoshenko model sits slightly above 3/8; 2% is a generous band that still
    // fails loudly if the projection or the nodal distribution is wrong.
    if (std::abs(ratio - 0.375) / 0.375 > 0.02) {
        std::printf("  uniform-load deflection ratio is outside 2%% of 3/8\n");
        ok = false;
    }

    std::printf("\n%s\n", ok ? "UNIFORM AERO LOAD: OK" : "UNIFORM AERO LOAD: FAILED");
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
