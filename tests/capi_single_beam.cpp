// Acceptance test 1 for the C ABI: reproduce the dynamic_composite cross-validation case through
// the C ABI only (include/gebt/gebt_c.h) and compare the whole 200-step tip trajectory with
// xval/golden/dynamic_composite.tsv.
//
// The case is kynema-fmb's verification case (dynamic_composite_beam_bending.cpp:13-93) as
// xval/kynema/gen_dynamic_composite.cpp drives it: clamped straight composite beam, 5 nodes,
// 5-point Gauss-Legendre over the whole beam, uniform section, transverse tip force 150,
// dt = 0.005, rho_inf = 0, max 15 Newton iterations, atol 1e-7, rtol 1e-5, 200 steps (1 s).
//
// tests/xval_dynamic_composite.cpp does it through the low-level API, the api_constraints test
// covers the C++ facade, and this test does it through the C ABI: the whole chain -- C structs ->
// gebt::api builders -> reference-line fit -> WholeBeam/GaussLegendre quadrature -> constraints ->
// generalized-alpha -- has to come out the same, or the comparison fails. The acceptance criterion
// is the mixed one recorded in the golden header: |actual - golden| <= atol + rtol * |golden|
// (atol = 1e-8, rtol = 1e-6).
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "../xval/golden.hpp"
#include "gebt/gebt_c.h"

#ifndef GEBT_XVAL_GOLDEN_DIR
#define GEBT_XVAL_GOLDEN_DIR "xval/golden"
#endif

namespace {

constexpr int kNodes = 5;
constexpr double kLength = 10.;
constexpr double kTimeStep = 0.005;
constexpr double kTipForce = 150.;
constexpr int kNumSteps = 200;
constexpr std::size_t kMaxHistory = 128;

int Fail(const char* message) {
    std::printf("capi single beam: FAILED -- %s\n", message);
    return EXIT_FAILURE;
}

// Sectional data shared with the golden generator (moment of inertia / stiffness in the
// [axial, shear1, shear2, bend1, bend2, torsion] ordering).
gebt_matrix6 MassMatrix() {
    gebt_matrix6 m{};
    m.m[0][0] = m.m[1][1] = m.m[2][2] = 8.538e-2;
    m.m[3][3] = 1.4433e-2;
    m.m[4][4] = 0.4097e-2;
    m.m[5][5] = 1.0336e-2;
    return m;
}

gebt_matrix6 StiffnessMatrix() {
    gebt_matrix6 c{};
    c.m[0][0] = 1368.17e3;
    c.m[1][1] = 88.56e3;
    c.m[2][2] = 38.78e3;
    c.m[3][3] = 16.9600e3;
    c.m[3][4] = 17.6100e3;
    c.m[3][5] = -0.3510e3;
    c.m[4][3] = 17.6100e3;
    c.m[4][4] = 59.1200e3;
    c.m[4][5] = -0.3700e3;
    c.m[5][3] = -0.3510e3;
    c.m[5][4] = -0.3700e3;
    c.m[5][5] = 141.470e3;
    return c;
}

gebt_pose IdentityPose() {
    gebt_pose pose{};
    pose.p[3] = 1.;  // qw
    return pose;
}

gebt_params MakeParams() {
    gebt_params params{};
    params.h.struct_size = sizeof params;
    params.h.abi_version = GEBT_ABI_VERSION;
    params.dynamic = 1u;
    params.dt = kTimeStep;
    params.rho_inf = 0.;
    params.max_iter = 15;
    params.atol = 1e-7;
    params.rtol = 1e-5;
    params.static_load_retries = 1;
    return params;
}

}  // namespace

int main() {
    // ---- the v1.2 ABI this test is compiled against -----------------------------------------
    if (gebt_abi_version() != GEBT_ABI_VERSION || GEBT_ABI_VERSION != 0x00010002u) {
        return Fail("unexpected GEBT_ABI_VERSION");
    }
    if (sizeof(gebt_beam_input) != 384u || sizeof(gebt_constraint) != 160u ||
        sizeof(gebt_mass_element) != 312u || sizeof(gebt_spring_element) != 48u) {
        return Fail("unexpected descriptor sizes");
    }

    // ---- the golden ------------------------------------------------------------------------
    const std::string golden_path = std::string{GEBT_XVAL_GOLDEN_DIR} + "/dynamic_composite.tsv";
    gebt::xval::Golden golden;
    std::string error;
    if (!gebt::xval::LoadGolden(golden_path, golden, error)) return Fail(error.c_str());
    if (golden.columns != std::vector<std::string>{"ux", "uy", "uz", "qw", "qx", "qy", "qz"}) {
        return Fail("unexpected golden columns");
    }
    if (golden.steps.size() != static_cast<std::size_t>(kNumSteps)) {
        return Fail("unexpected golden step count");
    }

    // ---- the model, through the C ABI only -------------------------------------------------
    const gebt_params params = MakeParams();
    gebt_model* model = nullptr;
    if (gebt_model_create(&params, &model) != GEBT_OK) return Fail("gebt_model_create failed");
    if (model == nullptr) return Fail("gebt_model_create returned no handle");

    // 5-point Gauss-Legendre over the whole beam, which the facade spells
    // SetSectionRefinement(4) + GaussLegendre + WholeBeam.
    const double ref_s[2] = {0., 1.};
    const double ref_pts[6] = {0., 0., 0., kLength, 0., 0.};
    gebt_section sections[2] = {};
    for (int i = 0; i < 2; ++i) {
        sections[i].h.struct_size = sizeof(gebt_section);
        sections[i].h.abi_version = GEBT_ABI_VERSION;
        sections[i].s = static_cast<double>(i);
        sections[i].mass = MassMatrix();
        sections[i].stiffness = StiffnessMatrix();
    }

    gebt_beam_input beam{};
    beam.h.struct_size = sizeof beam;
    beam.h.abi_version = GEBT_ABI_VERSION;
    beam.element_order = static_cast<size_t>(kNodes - 1);
    beam.quadrature_rule = 0u;   // GaussLegendre
    beam.quadrature_style = 1u;  // WholeBeam
    beam.section_refinement = static_cast<size_t>(kNodes - 1);
    beam.root_kind = 1u;  // Fixed root (a zero-displacement PrescribedBC)
    beam.root_position = IdentityPose();
    beam.root_velocity_sets_acceleration = 1u;  // v1.1: v1.0 rigid-body field (velocity is zero)
    beam.ref_s = ref_s;
    beam.ref_pts = ref_pts;
    beam.n_ref = 2;
    beam.sections = sections;
    beam.n_sections = 2;

    size_t body = 12345u;
    if (gebt_model_add_beam(model, &beam, &body) != GEBT_OK) {
        char text[GEBT_ERROR_MESSAGE_MAX];
        size_t length = 0;
        gebt_model_last_error(model, text, sizeof text, &length);
        std::printf("capi single beam: add_beam failed: %s\n", text);
        return EXIT_FAILURE;
    }
    if (body != 0u) return Fail("first beam body index is not 0");
    if (gebt_model_num_nodes(model) != 0u) return Fail("node count is nonzero before finalize");
    if (gebt_model_finalize(model) != GEBT_OK) return Fail("gebt_model_finalize failed");
    if (gebt_model_num_nodes(model) != static_cast<size_t>(kNodes)) {
        return Fail("finalized model does not have 5 nodes");
    }

    gebt_system* system = nullptr;
    if (gebt_system_create(model, &system) != GEBT_OK) return Fail("gebt_system_create failed");
    if (system == nullptr) return Fail("gebt_system_create returned no handle");
    if (gebt_system_num_nodes(system) != static_cast<size_t>(kNodes)) {
        return Fail("system does not have 5 nodes");
    }
    if (gebt_system_num_constraint_rows(system) != 6u) {
        return Fail("a clamped root must be one 6-row constraint");
    }
    // The model no longer needs to exist once the system was created (snapshot semantics).
    const gebt_status destroyed = gebt_model_destroy(model);
    model = nullptr;
    if (destroyed != GEBT_OK) return Fail("gebt_model_destroy failed");

    // ---- the tip load, and only the tip load ----------------------------------------------
    const double tip_load[6] = {0., 0., kTipForce, 0., 0., 0.};
    if (gebt_system_set_node_load(system, static_cast<size_t>(kNodes - 1), tip_load) != GEBT_OK) {
        return Fail("gebt_system_set_node_load failed");
    }
    {
        gebt_node_data nodes[kNodes];
        if (gebt_system_get_node_states(system, nodes, 0u, static_cast<size_t>(kNodes), 0u) !=
            GEBT_OK) {
            return Fail("gebt_system_get_node_states failed");
        }
        if (nodes[kNodes - 1].loads[2] != kTipForce) return Fail("tip load did not reach the tip");
        for (int node = 0; node + 1 < kNodes; ++node) {
            for (int c = 0; c < 6; ++c) {
                if (nodes[node].loads[c] != 0.) return Fail("tip load leaked onto a non-tip node");
            }
        }
        // The fitted geometry of the straight reference line must be a straight line too.
        for (int node = 0; node < kNodes; ++node) {
            if (std::abs(nodes[node].position.p[1]) > 1e-12 ||
                std::abs(nodes[node].position.p[2]) > 1e-12) {
                return Fail("fitted node position is not the straight reference line");
            }
            if (std::abs(nodes[node].position.p[3] - 1.) > 1e-14 ||
                std::abs(nodes[node].position.p[4]) > 1e-14) {
                return Fail("fitted reference orientation is not identity for a straight beam");
            }
        }
    }

    // ---- 200 steps, compare every column of every row ---------------------------------------
    std::vector<std::vector<double>> actual;
    actual.reserve(golden.steps.size());
    double worst_diagnostic = 0.;
    for (int step = 1; step <= static_cast<int>(golden.steps.size()); ++step) {
        double history[kMaxHistory];
        size_t history_length = 0;
        gebt_step_result result{};
        result.h.struct_size = sizeof result;
        result.h.abi_version = GEBT_ABI_VERSION;
        result.err_buf = history;
        result.err_cap = kMaxHistory;
        result.err_len = &history_length;
        const gebt_status status = gebt_system_step(system, &result);
        if (status != GEBT_OK) {
            std::printf("capi single beam: step %d returned %d\n", step, status);
            return EXIT_FAILURE;
        }
        if (result.converged == 0u) {
            std::printf("capi single beam: not converged at step %d\n", step);
            return EXIT_FAILURE;
        }
        if (result.solve_attempts != 1u || result.iterations == 0u || result.load_factor != 1. ||
            history_length == 0u) {
            return Fail("gebt_step_result does not describe the dynamic step");
        }
        if (result.iterations > kMaxHistory) {
            return Fail("gebt_step_result.iterations exceeds the error-history capacity");
        }
        if (history_length <= kMaxHistory) {
            for (size_t i = 0; i < history_length; ++i) {
                if (!std::isfinite(history[i]) || history[i] < 0.) {
                    return Fail("convergence history is not a finite non-negative error");
                }
                worst_diagnostic = std::max(worst_diagnostic, history[i]);
            }
        }

        gebt_node_data tip{};
        if (gebt_system_get_node_states(system, &tip, static_cast<size_t>(kNodes - 1), 1u, 0u) !=
            GEBT_OK) {
            return Fail("gebt_system_get_node_states failed mid-run");
        }
        std::vector<double> row(7);
        for (int c = 0; c < 3; ++c) row[static_cast<std::size_t>(c)] = tip.displacement.p[c];
        // A quaternion and its negation are the same rotation; normalise the sign against the
        // reference so a 2*pi wrap cannot be reported as an error.
        double dot = 0.;
        for (int i = 0; i < 4; ++i) {
            dot += tip.displacement.p[3 + i] *
                   golden.values[static_cast<std::size_t>(step - 1)][3 + i];
        }
        const double sign = dot < 0. ? -1. : 1.;
        for (int i = 0; i < 4; ++i) {
            row[static_cast<std::size_t>(3 + i)] = sign * tip.displacement.p[3 + i];
        }
        actual.push_back(std::move(row));
    }

    // ---- bookkeeping exposed through the C ABI ----------------------------------------------
    if (gebt_system_time_step_index(system) != static_cast<size_t>(kNumSteps)) {
        return Fail("time_step_index does not match the number of steps taken");
    }
    if (std::abs(gebt_system_time(system) - static_cast<double>(kNumSteps) * kTimeStep) > 1e-12) {
        return Fail("time is not time_step_index * dt");
    }

    const int golden_status =
        gebt::xval::Report("capi single_beam (dynamic_composite through the C ABI)", golden,
                           gebt::xval::Compare(golden, actual));
    std::printf("  worst convergence error observed: %.3e\n", worst_diagnostic);

    if (gebt_system_destroy(system) != GEBT_OK) return Fail("gebt_system_destroy failed");
    if (gebt_model_destroy(model) != GEBT_OK) return Fail("destroy of NULL model is not safe");
    return golden_status;
}
