// Cross-validation: VerificationTest.Dynamic_Iea15MwBladeBending
// (kynema-fmb tests/regression_tests/regression/verification/dynamic_IEA15MW_blade_bending.cpp:12-196).
//
// 11-node IEA-15-240-RWT blade, clamped root, -200 kN tip load in z, dt = 1 ms, rho_inf = 0.4,
// 1000 steps. Geometry (reference axis, twist, non-uniform 6x6 mass/stiffness sections and the
// 2-point-per-segment Gauss-Legendre quadrature) is the one kynema's own BeamBuilder produces from
// the windIO YAML; it is dumped verbatim into xval/data/iea15mw_beam.tsv by the generator, so this
// test starts from the identical model instead of re-implementing kynema's windIO pipeline. The
// trajectory is kynema-fmb's own result (xval/golden/iea15mw.tsv, every 10 steps).
#include <array>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "../xval/golden.hpp"

#include "gebt/elements/beams.hpp"
#include "gebt/model/model.hpp"
#include "gebt/state/state.hpp"
#include "gebt/step/step.hpp"

#ifndef GEBT_XVAL_GOLDEN_DIR
#define GEBT_XVAL_GOLDEN_DIR "xval/golden"
#endif

namespace {

using namespace gebt;

struct Geometry {
    std::vector<Node> nodes;
    BeamElement beam;
};

bool LoadGeometry(const std::string& path, Geometry& g) {
    std::ifstream in(path);
    if (!in) {
        std::printf("xval iea15mw: cannot open %s\n", path.c_str());
        return false;
    }
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream row(line);
        std::string tag;
        row >> tag;
        if (tag == "node") {
            Node node;
            std::array<double, 7> x0{};
            row >> node.s;
            for (double& v : x0) row >> v;
            node.x0 = Vec3{x0[0], x0[1], x0[2]};
            node.q0 = Quat{x0[3], x0[4], x0[5], x0[6]};
            g.nodes.push_back(node);
        } else if (tag == "section") {
            BeamSection s;
            row >> s.s;
            for (int a = 0; a < 6; ++a)
                for (int b = 0; b < 6; ++b) row >> s.M_star(a, b);
            for (int a = 0; a < 6; ++a)
                for (int b = 0; b < 6; ++b) row >> s.C_star(a, b);
            g.beam.sections.push_back(s);
        } else if (tag == "quad") {
            std::array<double, 2> q{};
            row >> q[0] >> q[1];
            g.beam.quadrature.push_back(q);
        } else if (tag == "mu") {
            for (int k = 0; k < 6; ++k) row >> g.beam.mu[static_cast<std::size_t>(k)];
        } else {
            std::printf("xval iea15mw: unexpected tag '%s' in %s\n", tag.c_str(), path.c_str());
            return false;
        }
    }
    return !g.nodes.empty() && !g.beam.sections.empty() && !g.beam.quadrature.empty();
}

class Case {
public:
    explicit Case(const Geometry& g) : n_nodes(static_cast<std::uint32_t>(g.nodes.size())) {
        model.gravity = {0., 0., 0.};
        std::vector<std::uint32_t> ids;
        ids.reserve(n_nodes);
        for (const auto& node : g.nodes) ids.push_back(model.AddNode(node));
        BeamElement beam = g.beam;
        beam.node_ids = ids;
        model.AddBeamElement(beam);
        model.AddPrescribedBC(ids.front(), Vec3::Zero(), Quat{1., 0., 0., 0.});
        model.Finalize();
        beams.Build(model);
        state.InitFromModel(model);
        lambda.assign(static_cast<std::size_t>(model.Layout().n_constraint_dofs), 0.);
        state.f[ids.back()](2) = -200.e3;
    }

    bool Step() {
        return step::SolveStep(model, beams, model.SparsityPattern(), state, lambda, params)
            .converged;
    }

    std::vector<double> Pack(const std::vector<double>& reference) const {
        std::vector<double> row;
        row.reserve(7 * n_nodes);
        for (std::uint32_t id = 0; id < n_nodes; ++id) {
            for (int k = 0; k < 3; ++k) row.push_back(state.u[id](k));
            Quat q = state.r[id];
            double dot = 0.;
            for (int k = 0; k < 4; ++k)
                dot += q(k) * reference[7 * id + 3 + static_cast<std::size_t>(k)];
            if (dot < 0.) q = Quat{-q};
            for (int k = 0; k < 4; ++k) row.push_back(q(k));
        }
        return row;
    }

    const std::uint32_t n_nodes;
    Model model;
    elements::Beams beams;
    State state;
    std::vector<double> lambda;
    StepParameters params{StepParameters::FromRhoInf(true, 20, 1e-3, 0.4, 1e-10, 1e-8)};
};

}  // namespace

int main() {
    const std::string golden_path = std::string{GEBT_XVAL_GOLDEN_DIR} + "/iea15mw.tsv";
    const std::string geometry_path =
        std::string{GEBT_XVAL_GOLDEN_DIR} + "/../data/iea15mw_beam.tsv";

    xval::Golden golden;
    std::string error;
    if (!xval::LoadGolden(golden_path, golden, error)) {
        std::printf("xval iea15mw: %s\n", error.c_str());
        return EXIT_FAILURE;
    }
    Geometry geometry;
    if (!LoadGeometry(geometry_path, geometry)) return EXIT_FAILURE;
    if (golden.columns.size() != geometry.nodes.size() * 7) {
        std::printf("xval iea15mw: golden has %zu columns for %zu nodes\n", golden.columns.size(),
                    geometry.nodes.size());
        return EXIT_FAILURE;
    }

    Case blade(geometry);
    std::vector<std::vector<double>> actual;
    actual.reserve(golden.steps.size());
    int next_sample = 0;
    const int last_step = golden.steps.back();
    for (int i = 1; i <= last_step; ++i) {
        if (!blade.Step()) {
            std::printf("xval iea15mw: not converged at step %d\n", i);
            return EXIT_FAILURE;
        }
        if (next_sample < static_cast<int>(golden.steps.size()) &&
            i == golden.steps[static_cast<std::size_t>(next_sample)]) {
            actual.push_back(blade.Pack(golden.values[static_cast<std::size_t>(next_sample)]));
            ++next_sample;
        }
    }
    return xval::Report("xval iea15mw", golden, xval::Compare(golden, actual));
}
