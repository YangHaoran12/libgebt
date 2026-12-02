// Cross-language parity dump: run one case through the C++ public API (gebt::api) and print the
// final accepted node states in exactly the format the Python mirrors produce
// (bindings/python/tests/mirror_common.CaseRun.to_text()).
//
// WHY THIS EXISTS
// ---------------
// tests/*.cpp exercise the library through the low-level Model/State APIs, while the Python package
// drives it through the C ABI, which is a thin wrapper over this same facade
// (src/api/c_api.cpp `gebt_model_add_beam` -> InterfaceBuilder::Beam).  A dump built with the
// facade therefore proves the *public* entry points agree: same case, same construction, same
// numbers, no case-specific glue on either side.
//
// CONSTRUCTION RULE
// -----------------
// Every case below rebuilds the construction of its Python mirror in
// bindings/python/tests/mirror_static.py / mirror_dynamic.py, using the same
// element_order / section_refinement / sections / damping / root / loads / parameters, the same
// standalone nodes for the v1.1 mass/spring/rotation-control cases, and the same ghost-beam device
// for the three joint cases that predate ABI v1.1 (both ends materialise those massless nodes as a
// zero-mass, zero-stiffness beam, so the two models stay structurally identical).  The v1.2 cases
// (heavy top, generator torque, beam damping) use the v1.2 facade equivalents -- AddNode with
// v0/vd0, ConstraintInput::SphericalJoint / RevoluteJointTorque, and GetMassMatrix /
// GetStiffnessMatrix + SetNodeVelocity -- exactly like the Python mirror uses the v1.2 C ABI.
// Only the final displacement rows are printed, in the node order the mirror reports.
//
// STATE CONVENTION
// ----------------
// Final accepted state per node: [ux, uy, uz, qw, qx, qy, qz] = gebt_node_data.displacement.
//   * steps is the number of solve calls the mirror makes;
//   * dt is the value the mirror puts in its CaseRun (0.0 for the static cases).
// For static_load_bisection the printed state is part 1 (the full-load rollup), matching the
// mirror's documented CaseRun semantics.
//
// USAGE
//   ./gebt_state_dump <case>     # one case, CaseRun.to_text() format on stdout
//   ./gebt_state_dump --list     # supported case names, one per line
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>

#include "gebt/api/gebt.hpp"

namespace {

using gebt::api::BeamBuilder;
using gebt::api::BeamInterface;
using gebt::api::ConstraintInput;
using gebt::api::DenseMatrix;
using gebt::api::InterfaceBuilder;
using gebt::api::Matrix6;
using gebt::api::NodeInput;
using gebt::api::Pose;
using gebt::api::QuadratureRule;
using gebt::api::QuadratureStyle;
using gebt::api::RefAxisPointInput;
using gebt::api::Vector3;
using gebt::api::Vector6;

constexpr double kPi = 3.14159265358979323846;  // same double as math.pi / np.pi

// argv[0] of this executable (set in main).  The IEA-15MW case reads xval/data/iea15mw_beam.tsv,
// and the parity harness may run the dump from any working directory, so the path is resolved
// relative to the executable as well (build/gebt_state_dump -> <repo>/xval/data).
std::string g_binary_path;

// ---------------------------------------------------------------------------------------------
// Section matrices, copied verbatim from the Python mirrors (which copied them from tests/*.cpp).
// Material frame, section order [axial, shear1, shear2, bend1, bend2, torsion].
// ---------------------------------------------------------------------------------------------
const Matrix6 kZero6{};
const Matrix6 kIdentity6{{
    {1., 0., 0., 0., 0., 0.},
    {0., 1., 0., 0., 0., 0.},
    {0., 0., 1., 0., 0., 0.},
    {0., 0., 0., 1., 0., 0.},
    {0., 0., 0., 0., 1., 0.},
    {0., 0., 0., 0., 0., 1.},
}};

// mirror_static.KYNEMA_MASS / KYNEMA_STIFFNESS (tests/cantilever.cpp:19-29).
const Matrix6 kKynemaMass{{
    {8.538e-2, 0., 0., 0., 0., 0.},
    {0., 8.538e-2, 0., 0., 0., 0.},
    {0., 0., 8.538e-2, 0., 0., 0.},
    {0., 0., 0., 1.4433e-2, 0., 0.},
    {0., 0., 0., 0., 0.40972e-2, 0.},
    {0., 0., 0., 0., 0., 1.0336e-2},
}};
const Matrix6 kKynemaStiffness{{
    {1368.17e3, 0., 0., 0., 0., 0.},
    {0., 88.56e3, 0., 0., 0., 0.},
    {0., 0., 38.78e3, 0., 0., 0.},
    {0., 0., 0., 16.9600e3, 17.6100e3, -0.3510e3},
    {0., 0., 0., 17.6100e3, 59.1200e3, -0.3700e3},
    {0., 0., 0., -0.3510e3, -0.3700e3, 141.470e3},
}};

// mirror_static.COMPOSITE_STIFFNESS (tests/composite_bending.cpp:23-29).
const Matrix6 kCompositeStiffness = kKynemaStiffness;

// mirror_static.ROLLUP_STIFFNESS (tests/rollup.cpp:28-31).
const Matrix6 kRollupStiffness{{
    {1770e3, 0., 0., 0., 0., 0.},
    {0., 1770e3, 0., 0., 0., 0.},
    {0., 0., 1770e3, 0., 0., 0.},
    {0., 0., 0., 8.16e3, 0., 0.},
    {0., 0., 0., 0., 86.9e3, 0.},
    {0., 0., 0., 0., 0., 215.0e3},
}};

// mirror_static.CURVED_STIFFNESS (tests/curved_bending.cpp:204).
const Matrix6 kCurvedStiffness{{
    {100.0e5, 0., 0., 0., 0., 0.},
    {0., 41.6667e5, 0., 0., 0., 0.},
    {0., 0., 41.6667e5, 0., 0., 0.},
    {0., 0., 0., 8.333e5, 0., 0.},
    {0., 0., 0., 0., 8.333e5, 0.},
    {0., 0., 0., 0., 0., 8.333e5},
}};

// mirror_dynamic.COMPOSITE_MASS (tests/dynamic_composite_case.hpp:37-52 and the joint tests).
const Matrix6 kCompositeMass{{
    {8.538e-2, 0., 0., 0., 0., 0.},
    {0., 8.538e-2, 0., 0., 0., 0.},
    {0., 0., 8.538e-2, 0., 0., 0.},
    {0., 0., 0., 1.4433e-2, 0., 0.},
    {0., 0., 0., 0., 0.4097e-2, 0.},
    {0., 0., 0., 0., 0., 1.0336e-2},
}};

// mirror_dynamic.ROTATING_MASS (tests/rotating_beam_fixture.hpp:30-46): M(4,4) has six
// significant digits, unlike the dynamic_composite section.
const Matrix6 kRotatingMass{{
    {8.538e-2, 0., 0., 0., 0., 0.},
    {0., 8.538e-2, 0., 0., 0., 0.},
    {0., 0., 8.538e-2, 0., 0., 0.},
    {0., 0., 0., 1.4433e-2, 0., 0.},
    {0., 0., 0., 0., 0.40972e-2, 0.},
    {0., 0., 0., 0., 0., 1.0336e-2},
}};

// mirror_static.BISECTION_CANTILEVER_MASS (tests/static_load_bisection.cpp:25-32).
const Matrix6 kBisectionCantileverMass{{
    {8.538e-2, 0., 0., 0., 0., 0.},
    {0., 8.538e-2, 0., 0., 0., 0.},
    {0., 0., 8.538e-2, 0., 0., 0.},
    {0., 0., 0., 1.4433e-2, 0., 0.},
    {0., 0., 0., 0., 0.4097e-2, 0.},
    {0., 0., 0., 0., 0., 1.0336e-2},
}};

// mirror_dynamic.REVOLUTE_MASS / REVOLUTE_STIFFNESS (tests/revolute_joint.cpp:15-16).
const Matrix6 kRevoluteMass{{
    {1.0, 0., 0., 0., 0., 0.},
    {0., 1.0, 0., 0., 0., 0.},
    {0., 0., 1.0, 0., 0., 0.},
    {0., 0., 0., 0.1, 0., 0.},
    {0., 0., 0., 0., 0.05, 0.},
    {0., 0., 0., 0., 0., 0.05},
}};
const Matrix6 kRevoluteStiffness{{
    {1e4, 0., 0., 0., 0., 0.},
    {0., 1e4, 0., 0., 0., 0.},
    {0., 0., 1e4, 0., 0., 0.},
    {0., 0., 0., 1e3, 0., 0.},
    {0., 0., 0., 0., 1e3, 0.},
    {0., 0., 0., 0., 0., 1e3},
}};

// mirror_dynamic.POINT_MASS_IDENTITY: m = 1, J = diag(1, 1, 1) (tests/xval_mass_force.cpp:27-33
// and tests/xval_spring_mass.cpp:36-40).
const Matrix6 kPointMassIdentity = kIdentity6;

// mirror_dynamic.PRECESSION_MASS: m = 1, J = diag(1, 1, 0.5) (tests/xval_precession.cpp:33-37).
const Matrix6 kPrecessionMass{{
    {1.0, 0., 0., 0., 0., 0.},
    {0., 1.0, 0., 0., 0., 0.},
    {0., 0., 1.0, 0., 0., 0.},
    {0., 0., 0., 1.0, 0., 0.},
    {0., 0., 0., 0., 1.0, 0.},
    {0., 0., 0., 0., 0., 0.5},
}};

// mirror_dynamic.SPRING_STIFFNESS / SPRING_UNDEFORMED_LENGTH / SPRING_DT.
constexpr double kSpringStiffness = 10.0;
constexpr double kSpringUndeformedLength = 0.0;
constexpr int kSpringSteps = 1000;
constexpr double kSpringMassX = 2.0;

// mirror_dynamic.HEAVY_TOP_MASS: m = 15, J = diag(0.234375, 0.46875, 0.234375)
// (tests/heavy_top_case.hpp:27-31).  Material frame == global frame (q0 is the identity).
const Matrix6 kHeavyTopMass{{
    {15., 0., 0., 0., 0., 0.},
    {0., 15., 0., 0., 0., 0.},
    {0., 0., 15., 0., 0., 0.},
    {0., 0., 0., 0.234375, 0., 0.},
    {0., 0., 0., 0., 0.46875, 0.},
    {0., 0., 0., 0., 0., 0.234375},
}};

// mirror_dynamic.BEAM_DAMPING_MASS / BEAM_DAMPING_STIFFNESS / BEAM_DAMPING_MU
// (tests/xval_beam_damping.cpp:24-49; the stiffness is DIAGONAL on purpose so mu is exercised
// per direction).
const Matrix6 kBeamDampingMass{{
    {8.538e-2, 0., 0., 0., 0., 0.},
    {0., 8.538e-2, 0., 0., 0., 0.},
    {0., 0., 8.538e-2, 0., 0., 0.},
    {0., 0., 0., 1.4433e-2, 0., 0.},
    {0., 0., 0., 0., 0.40972e-2, 0.},
    {0., 0., 0., 0., 0., 1.0336e-2},
}};
const Matrix6 kBeamDampingStiffness{{
    {1368.17e3, 0., 0., 0., 0., 0.},
    {0., 88.56e3, 0., 0., 0., 0.},
    {0., 0., 38.78e3, 0., 0., 0.},
    {0., 0., 0., 16.9600e3, 0., 0.},
    {0., 0., 0., 0., 59.1200e3, 0.},
    {0., 0., 0., 0., 0., 141.470e3},
}};
const Vector6 kBeamDampingMu{1e-4, 4e-4, 2e-4, 3e-4, 2e-4, 4e-4};
constexpr int kBeamDampingNodes = 5;
constexpr int kBeamDampingStepsPerCycle = 256;
constexpr int kBeamDampingSteps = 384;  // 1.5 periods (tests/xval_beam_damping.cpp:40)

// mirror_static.ROLLUP_TIP_MOMENT: My = -2*pi*E*I/L rolls the beam into a full circle.
const double kRollupTipMoment = -2.0 * kPi * 86.9e3 / 10.0;

// mirror_dynamic fixture constants (tests/rotating_beam_fixture.hpp:24-26).
constexpr double kHubSize = 2.0;
constexpr double kTimeStep = 0.01;
constexpr double kOmega = 0.1;

// ---------------------------------------------------------------------------------------------
// Solver parameters: the Python Model equivalent of StepParameters::FromRhoInf(...).
// ---------------------------------------------------------------------------------------------
struct SolveConfig {
    bool dynamic{false};
    double dt{1.0};
    double rho_inf{1.0};
    double atol{1e-11};
    double rtol{1e-9};
    std::size_t max_iter{15};
    std::size_t static_load_retries{20};
    Vector3 gravity{0., 0., 0.};
};

// mirror_static._STATIC_PARAMS (and the joint cases): FromRhoInf(false, 15, 1.0, 1.0, 1e-11,
// 1e-9), 20 static retries, zero gravity.
SolveConfig StaticSolve(std::size_t max_iter = 15) {
    SolveConfig config;
    config.dynamic = false;
    config.dt = 1.0;
    config.rho_inf = 1.0;
    config.atol = 1e-11;
    config.rtol = 1e-9;
    config.max_iter = max_iter;
    config.static_load_retries = 20;
    return config;
}

// mirror_static._CANTILEVER_PARAMS / mirror_dynamic's Model(dynamic=True, ...) calls.
SolveConfig DynamicSolve(double dt, double rho_inf, double atol, double rtol,
                         std::size_t max_iter) {
    SolveConfig config;
    config.dynamic = true;
    config.dt = dt;
    config.rho_inf = rho_inf;
    config.atol = atol;
    config.rtol = rtol;
    config.max_iter = max_iter;
    config.static_load_retries = 20;
    return config;
}

void Configure(gebt::api::SolutionBuilder& solution, const SolveConfig& config) {
    if (config.dynamic) {
        solution.EnableDynamicSolve();
    } else {
        solution.EnableStaticSolve();
    }
    solution.SetTimeStep(config.dt);
    solution.SetDampingFactor(config.rho_inf);
    solution.SetTolerances(config.atol, config.rtol);
    solution.SetMaximumNonlinearIterations(config.max_iter);
    solution.SetStaticLoadRetries(config.static_load_retries);
    solution.SetGravity(config.gravity);
}

// ---------------------------------------------------------------------------------------------
// Beam construction helpers
// ---------------------------------------------------------------------------------------------
std::vector<RefAxisPointInput> StraightAxis(const Vector3& start, const Vector3& direction,
                                            double length) {
    const Vector3 tip{start[0] + length * direction[0], start[1] + length * direction[1],
                      start[2] + length * direction[2]};
    return {{0., start}, {1., tip}};
}

std::vector<RefAxisPointInput> StraightAxisX(double length, double offset = 0.0) {
    return StraightAxis({offset, 0., 0.}, {1., 0., 0.}, length);
}

// tests/curved_bending.cpp:206-212, keypoints exactly as mirror_static._curved_axis() divides them
// by the last grid location (the builder normalises the keypoint grid onto [-1, 1] itself).
std::vector<RefAxisPointInput> CurvedAxis() {
    constexpr double kGrid0 = 0.0;
    constexpr double kGrid1 = 3.82683e+01;
    constexpr double kGrid2 = 7.07107e+01;
    return {
        {kGrid0 / kGrid2, {0.0, 0.0, 0.0}},
        {kGrid1 / kGrid2, {3.82683e+01, -7.61205e+00, 0.0}},
        {1.0, {7.07107e+01, -2.92893e+01, 0.0}},
    };
}

struct BeamOptions {
    std::size_t element_order{1};
    std::size_t section_refinement{0};  // quadrature points - 1 (whole-beam GL)
    Matrix6 mass{};
    Matrix6 stiffness{};
    std::vector<RefAxisPointInput> ref_axis{};
    bool fixed_root{false};
    bool has_root_velocity{false};
    Vector6 root_velocity{0., 0., 0., 0., 0., 0.};
    // ABI v1.1 velocity-only initial state (RootInput::velocity_sets_acceleration): false drops
    // the centripetal omega x (omega x r) term from the nodal initial acceleration.
    bool root_velocity_sets_acceleration{true};
    // Stiffness-proportional damping mu (ABI v1.0 BeamInput::mu; zero unless a case sets it).
    Vector6 damping{0., 0., 0., 0., 0., 0.};
};

std::size_t AddBeamBody(InterfaceBuilder& builder, const BeamOptions& options) {
    BeamBuilder& beam = builder.Beam(builder.BeamCount());
    beam.SetElementOrder(options.element_order)
        .SetQuadratureRule(QuadratureRule::GaussLegendre)
        .SetQuadratureStyle(QuadratureStyle::WholeBeam)
        .SetSectionRefinement(options.section_refinement)
        .SetDampingProperties(options.damping);
    if (options.fixed_root) {
        beam.FixRoot();
    } else {
        beam.FreeRoot();
    }
    if (options.has_root_velocity) {
        beam.SetRootVelocity(options.root_velocity, options.root_velocity_sets_acceleration);
    }
    for (const RefAxisPointInput& point : options.ref_axis) {
        beam.AddRefAxisPoint(point.s, point.position);
    }
    beam.AddSection(0., options.mass, options.stiffness);
    beam.AddSection(1., options.mass, options.stiffness);
    return builder.BeamCount() - 1;
}

// mirror_dynamic._add_ghost_nodes: the pre-v1.1 device for the three joint cases that use it (the
// mirror builds the same thing, so both models stay structurally identical).  A standalone node is
// represented as a beam whose mass AND stiffness are zero: it contributes no force, energy or
// inertia, and only its two node ids matter.  v1.1 models should use InterfaceBuilder::AddNode.
std::size_t AddGhostBody(InterfaceBuilder& builder) {
    BeamOptions ghost;
    ghost.element_order = 1;
    ghost.section_refinement = 0;  // one Gauss-Legendre point, quadrature_points = 1
    ghost.mass = kZero6;
    ghost.stiffness = kZero6;
    ghost.ref_axis = StraightAxisX(1.0);
    return AddBeamBody(builder, ghost);
}

// ---------------------------------------------------------------------------------------------
// Output collection
// ---------------------------------------------------------------------------------------------
struct Dump {
    std::string name;
    int steps{0};
    double dt{0.0};
    std::vector<Pose> rows;
};

void RequireStep(BeamInterface& beam, const char* case_name) {
    if (!beam.Step()) {
        const auto& diagnostics = beam.LastStep();
        std::fprintf(stderr,
                     "gebt_state_dump: %s: step did not reach full load "
                     "(load_factor=%g iterations=%zu)\n",
                     case_name, diagnostics.load_factor, diagnostics.iterations);
    }
}

std::vector<std::size_t> AllNodeIds(const BeamInterface& beam) {
    std::vector<std::size_t> ids;
    ids.reserve(beam.NumNodes());
    for (std::size_t node = 0; node < beam.NumNodes(); ++node) ids.push_back(node);
    return ids;
}

void AppendBodyNodes(const BeamInterface& beam, std::size_t body,
                     std::vector<std::size_t>& ids) {
    const std::vector<std::size_t>& body_nodes = beam.NodesOfBody(body);
    ids.insert(ids.end(), body_nodes.begin(), body_nodes.end());
}

std::vector<Pose> ReadStates(const BeamInterface& beam, const std::vector<std::size_t>& ids) {
    std::vector<Pose> rows;
    rows.reserve(ids.size());
    for (const std::size_t node : ids) rows.push_back(beam.GetNode(node).displacement);
    return rows;
}

// ---------------------------------------------------------------------------------------------
// Static cases (mirror_static.CASES)
// ---------------------------------------------------------------------------------------------
Dump RunCantilever() {
    InterfaceBuilder builder;
    Configure(builder.Solution(), DynamicSolve(0.005, 0.0, 1e-5, 1e-3, 5));

    BeamOptions data;
    data.element_order = 4;          // 5 GLL nodes
    data.section_refinement = 6;     // 7-point Gauss-Legendre over the whole beam
    data.mass = kKynemaMass;
    data.stiffness = kKynemaStiffness;
    data.ref_axis = StraightAxisX(10.0);
    const std::size_t body = AddBeamBody(builder, data);

    BeamInterface beam = builder.Build();
    beam.AddConstraint(ConstraintInput::Fixed(beam.RootNode(body)));
    const std::size_t tip = beam.TipNode(body);
    for (int step = 0; step < 3; ++step) {
        // kynema-fmb applies 100*sin(10*t) in z at the tip node.
        const double force = 100.0 * std::sin(10.0 * 0.005 * (step + 1));
        beam.SetNodeLoad(tip, Vector6{0., 0., force, 0., 0., 0.});
        RequireStep(beam, "cantilever");
    }
    return {"cantilever", 3, 0.005, ReadStates(beam, AllNodeIds(beam))};
}

Dump RunCompositeBending() {
    InterfaceBuilder builder;
    Configure(builder.Solution(), StaticSolve());

    BeamOptions data;
    data.element_order = 14;
    data.section_refinement = 14;
    data.mass = kIdentity6;
    data.stiffness = kCompositeStiffness;
    data.ref_axis = StraightAxisX(10.0);
    const std::size_t body = AddBeamBody(builder, data);

    BeamInterface beam = builder.Build();
    beam.AddConstraint(ConstraintInput::Fixed(beam.RootNode(body)));
    beam.SetNodeLoad(beam.TipNode(body), Vector6{0., 0., 150.0, 0., 0., 0.});
    RequireStep(beam, "composite_bending");
    return {"composite_bending", 1, 0.0, ReadStates(beam, AllNodeIds(beam))};
}

Dump RunRollup() {
    InterfaceBuilder builder;
    Configure(builder.Solution(), StaticSolve());

    BeamOptions data;
    data.element_order = 14;
    data.section_refinement = 14;
    data.mass = kIdentity6;
    data.stiffness = kRollupStiffness;
    data.ref_axis = StraightAxisX(10.0);
    const std::size_t body = AddBeamBody(builder, data);

    BeamInterface beam = builder.Build();
    beam.AddConstraint(ConstraintInput::Fixed(beam.RootNode(body)));
    beam.SetNodeLoad(beam.TipNode(body), Vector6{0., 0., 0., 0., kRollupTipMoment, 0.});
    RequireStep(beam, "rollup");
    return {"rollup", 1, 0.0, ReadStates(beam, AllNodeIds(beam))};
}

Dump RunCurvedBending() {
    InterfaceBuilder builder;
    Configure(builder.Solution(), StaticSolve());

    BeamOptions data;
    data.element_order = 14;
    data.section_refinement = 14;
    data.mass = kIdentity6;
    data.stiffness = kCurvedStiffness;
    data.ref_axis = CurvedAxis();
    const std::size_t body = AddBeamBody(builder, data);

    BeamInterface beam = builder.Build();
    beam.AddConstraint(ConstraintInput::Fixed(beam.RootNode(body)));
    beam.SetNodeLoad(beam.TipNode(body), Vector6{0., 0., 600.0, 0., 0., 0.});
    RequireStep(beam, "curved_bending");
    return {"curved_bending", 1, 0.0, ReadStates(beam, AllNodeIds(beam))};
}

Dump RunStaticLoadBisection() {
    std::vector<Pose> rollup_states;

    // Part 1: the rollup through step::Step, exactly as the mirror's first solve.
    {
        InterfaceBuilder builder;
        Configure(builder.Solution(), StaticSolve(15));

        BeamOptions data;
        data.element_order = 14;
        data.section_refinement = 14;
        data.mass = kIdentity6;
        data.stiffness = kRollupStiffness;
        data.ref_axis = StraightAxisX(10.0);
        const std::size_t body = AddBeamBody(builder, data);

        BeamInterface beam = builder.Build();
        beam.AddConstraint(ConstraintInput::Fixed(beam.RootNode(body)));
        beam.SetNodeLoad(beam.TipNode(body), Vector6{0., 0., 0., 0., kRollupTipMoment, 0.});
        RequireStep(beam, "static_load_bisection");
        rollup_states = ReadStates(beam, AllNodeIds(beam));
    }

    // Part 2: the My = 1e4 cantilever that cannot reach full load (max_iter = 20).  Its state is
    // the rolled-back partial configuration and is not part of the CaseRun, but the solve is part
    // of the case, so it is run here too (the mirror's steps == 2 covers both solves).
    {
        InterfaceBuilder builder;
        Configure(builder.Solution(), StaticSolve(20));

        BeamOptions data;
        data.element_order = 14;
        data.section_refinement = 14;
        data.mass = kBisectionCantileverMass;
        data.stiffness = kKynemaStiffness;
        data.ref_axis = StraightAxisX(10.0);
        const std::size_t body = AddBeamBody(builder, data);

        BeamInterface beam = builder.Build();
        beam.AddConstraint(ConstraintInput::Fixed(beam.RootNode(body)));
        beam.SetNodeLoad(beam.TipNode(body), Vector6{0., 0., 0., 0., 1.0e4, 0.});
        // Non-convergence is the expected outcome of part 2; RequireStep only warns.
        RequireStep(beam, "static_load_bisection (failing cantilever)");
    }

    return {"static_load_bisection", 2, 0.0, rollup_states};
}

// ---------------------------------------------------------------------------------------------
// Dynamic / joint cases (mirror_dynamic.CASES)
// ---------------------------------------------------------------------------------------------
Dump RunDynamicComposite() {
    constexpr int kSteps = 200;  // xval/golden/dynamic_composite.tsv
    InterfaceBuilder builder;
    // mirror_dynamic._DYNAMIC_COMPOSITE_PARAMS.
    Configure(builder.Solution(), DynamicSolve(0.005, 0.0, 1e-7, 1e-5, 15));
    builder.Solution().SetStaticLoadRetries(1);

    BeamOptions data;
    data.element_order = 4;
    data.section_refinement = 4;  // quadrature_points = 5
    data.mass = kCompositeMass;
    data.stiffness = kCompositeStiffness;
    data.ref_axis = StraightAxisX(10.0);
    data.fixed_root = true;
    const std::size_t body = AddBeamBody(builder, data);

    BeamInterface beam = builder.Build();
    beam.SetNodeLoad(beam.TipNode(body), Vector6{0., 0., 150.0, 0., 0., 0.});
    for (int step = 0; step < kSteps; ++step) RequireStep(beam, "xval_dynamic_composite");
    return {"xval_dynamic_composite", kSteps, 0.005, ReadStates(beam, AllNodeIds(beam))};
}

Dump RunRotatingBeam() {
    constexpr int kSteps = 10;  // xval/golden/rotating_beam_step_convergence.tsv
    InterfaceBuilder builder;
    Configure(builder.Solution(), DynamicSolve(kTimeStep, 0.9, 1e-5, 1e-3, 5));

    BeamOptions data;
    data.element_order = 5;
    data.section_refinement = 6;  // quadrature_points = 7
    data.mass = kRotatingMass;
    data.stiffness = kCompositeStiffness;
    data.ref_axis = StraightAxisX(10.0, kHubSize);
    data.has_root_velocity = true;
    data.root_velocity = Vector6{0., 0., 0., 0., 0., kOmega};  // v = omega x r about the origin
    // The C++ fixture sets the nodal velocities only (vd0 = 0): the golden's first step needs it.
    data.root_velocity_sets_acceleration = false;
    const std::size_t body = AddBeamBody(builder, data);

    BeamInterface beam = builder.Build();
    const std::size_t prescribed = beam.AddConstraint(ConstraintInput::Prescribed(
        beam.RootNode(body), Pose{0., 0., 0., 1., 0., 0., 0.}));
    for (int step_index = 1; step_index <= kSteps; ++step_index) {
        const double angle = kOmega * kTimeStep * static_cast<double>(step_index);
        const Pose command{kHubSize * std::cos(angle) - kHubSize, kHubSize * std::sin(angle), 0.0,
                           std::cos(0.5 * angle), 0.0, 0.0, std::sin(0.5 * angle)};
        beam.SetConstraintDisplacement(prescribed, command);
        RequireStep(beam, "xval_rotating_beam");
    }
    return {"xval_rotating_beam", kSteps, kTimeStep, ReadStates(beam, AllNodeIds(beam))};
}

Dump RunMassless() {
    constexpr int kSteps = 10;  // xval/golden/rotating_beam_massless.tsv
    InterfaceBuilder builder;
    Configure(builder.Solution(), DynamicSolve(kTimeStep, 0.9, 1e-5, 1e-3, 5));

    BeamOptions data;
    data.element_order = 5;
    data.section_refinement = 6;
    data.mass = kRotatingMass;
    data.stiffness = kCompositeStiffness;
    data.ref_axis = StraightAxisX(10.0, kHubSize);
    data.has_root_velocity = true;
    data.root_velocity = Vector6{0., 0., 0., 0., 0., kOmega};
    data.root_velocity_sets_acceleration = false;
    const std::size_t body = AddBeamBody(builder, data);
    // v1.1 standalone node: the massless hub is a node of its own, not a ghost beam.
    const std::size_t hub = builder.AddNode(NodeInput{});

    BeamInterface beam = builder.Build();
    beam.AddConstraint(ConstraintInput::RigidJoint(hub, beam.RootNode(body)));
    const std::size_t prescribed = beam.AddConstraint(ConstraintInput::Prescribed(
        hub, Pose{0., 0., 0., 1., 0., 0., 0.}));

    std::vector<std::size_t> node_order;
    AppendBodyNodes(beam, body, node_order);
    node_order.push_back(hub);  // the mirror reports the six beam nodes, then the massless hub

    for (int step_index = 1; step_index <= kSteps; ++step_index) {
        const double angle = kOmega * kTimeStep * static_cast<double>(step_index);
        const Pose command{0.0, 0.0, 0.0, std::cos(0.5 * angle), 0.0, 0.0,
                           std::sin(0.5 * angle)};
        beam.SetConstraintDisplacement(prescribed, command);
        RequireStep(beam, "xval_massless");
    }
    return {"xval_massless", kSteps, kTimeStep, ReadStates(beam, node_order)};
}

// ---------------------------------------------------------------------------------------------
// v1.1 cases: standalone nodes, point masses, springs and RotationControl
// ---------------------------------------------------------------------------------------------
Dump RunRotationControl() {
    constexpr int kSteps = 10;  // xval/golden/rotating_beam_rotation_control.tsv
    InterfaceBuilder builder;
    Configure(builder.Solution(), DynamicSolve(kTimeStep, 0.9, 1e-5, 1e-3, 5));

    BeamOptions data;
    data.element_order = 5;
    data.section_refinement = 6;
    data.mass = kRotatingMass;
    data.stiffness = kCompositeStiffness;
    data.ref_axis = StraightAxisX(10.0, kHubSize);
    const std::size_t body = AddBeamBody(builder, data);
    const std::size_t hub = builder.AddNode(NodeInput{});

    BeamInterface beam = builder.Build();
    const std::size_t control = beam.AddConstraint(
        ConstraintInput::RotationControl(hub, beam.RootNode(body), Vector3{1., 0., 0.}));
    beam.AddConstraint(ConstraintInput::Fixed(hub));
    for (int step_index = 1; step_index <= kSteps; ++step_index) {
        beam.SetConstraintControl(
            control, kTimeStep * static_cast<double>(step_index) * kPi / 2.0);
        RequireStep(beam, "xval_rotation_control");
    }
    std::vector<std::size_t> node_order;
    AppendBodyNodes(beam, body, node_order);
    node_order.push_back(hub);
    return {"xval_rotation_control", kSteps, kTimeStep, ReadStates(beam, node_order)};
}

Dump RunCompoundRotation() {
    constexpr int kSteps = 100;  // xval/golden/rotating_beam_compound_rotation.tsv
    InterfaceBuilder builder;
    Configure(builder.Solution(), DynamicSolve(kTimeStep, 0.9, 1e-5, 1e-3, 5));

    BeamOptions data;
    data.element_order = 5;
    data.section_refinement = 6;
    data.mass = kRotatingMass;
    data.stiffness = kCompositeStiffness;
    data.ref_axis = StraightAxisX(10.0, kHubSize);
    const std::size_t body = AddBeamBody(builder, data);
    const std::size_t hub = builder.AddNode(NodeInput{});

    BeamInterface beam = builder.Build();
    const std::size_t control = beam.AddConstraint(
        ConstraintInput::RotationControl(hub, beam.RootNode(body), Vector3{1., 0., 0.}));
    const std::size_t prescribed = beam.AddConstraint(ConstraintInput::Prescribed(
        hub, Pose{0., 0., 0., 1., 0., 0., 0.}));
    for (int step_index = 1; step_index <= kSteps; ++step_index) {
        const double t = kTimeStep * static_cast<double>(step_index);
        const double pitch = t * kPi / 2.0;
        const double azimuth = 0.5 * t * kPi / 2.0;
        beam.SetConstraintControl(control, pitch);
        const Pose command{0.0, 0.0, 0.0, std::cos(0.5 * azimuth), 0.0, 0.0,
                           std::sin(0.5 * azimuth)};
        beam.SetConstraintDisplacement(prescribed, command);
        RequireStep(beam, "xval_compound_rotation");
    }
    std::vector<std::size_t> node_order;
    AppendBodyNodes(beam, body, node_order);
    node_order.push_back(hub);
    return {"xval_compound_rotation", kSteps, kTimeStep, ReadStates(beam, node_order)};
}

Dump RunMassForce() {
    constexpr int kSteps = 1000;  // xval/golden/mass_external_force.tsv
    constexpr double kDt = 1e-3;
    InterfaceBuilder builder;
    Configure(builder.Solution(), DynamicSolve(kDt, 0.0, 1e-5, 1e-3, 5));
    const std::size_t node = builder.AddNode(NodeInput{});
    builder.AddMassElement(node, kPointMassIdentity);

    BeamInterface beam = builder.Build();
    beam.SetNodeLoad(node, Vector6{5., 0., 0., 0., 3., 0.});
    for (int step = 0; step < kSteps; ++step) RequireStep(beam, "xval_mass_force");
    return {"xval_mass_force", kSteps, kDt, ReadStates(beam, {node})};
}

Dump RunPrecession() {
    constexpr int kSteps = 500;  // xval/golden/precession.tsv
    constexpr double kDt = 0.01;
    InterfaceBuilder builder;
    Configure(builder.Solution(), DynamicSolve(kDt, 1.0, 1e-5, 1e-3, 6));

    NodeInput input;
    input.v0 = Vector6{0., 0., 0., 0.5, 0.5, 1.0};
    const std::size_t node = builder.AddNode(input);
    builder.AddMassElement(node, kPrecessionMass);

    BeamInterface beam = builder.Build();
    for (int step = 0; step < kSteps; ++step) RequireStep(beam, "xval_precession");
    return {"xval_precession", kSteps, kDt, ReadStates(beam, {node})};
}

Dump RunSpringMass() {
    constexpr int kSteps = kSpringSteps;  // xval/golden/spring_mass.tsv
    const double period = 2.0 * kPi * std::sqrt(1.0 / kSpringStiffness);
    const double dt = period / static_cast<double>(kSteps);
    InterfaceBuilder builder;
    Configure(builder.Solution(), DynamicSolve(dt, 0.0, 1e-5, 1e-3, 6));

    NodeInput fixed_input;
    fixed_input.x0 = Pose{0., 0., 0., 1., 0., 0., 0.};
    const std::size_t fixed = builder.AddNode(fixed_input);
    NodeInput mass_input;
    mass_input.x0 = Pose{kSpringMassX, 0., 0., 1., 0., 0., 0.};
    const std::size_t mass = builder.AddNode(mass_input);
    builder.AddMassElement(mass, kPointMassIdentity);
    builder.AddSpringElement(fixed, mass, kSpringStiffness, kSpringUndeformedLength);

    BeamInterface beam = builder.Build();
    beam.AddConstraint(ConstraintInput::Fixed(fixed));
    for (int step = 0; step < kSteps; ++step) RequireStep(beam, "xval_spring_mass");
    return {"xval_spring_mass", kSteps, dt, ReadStates(beam, {fixed, mass})};
}

Dump RunRevoluteJointXval() {
    constexpr int kSteps = 5;  // xval/golden/rotating_beam_revolute_joint.tsv
    InterfaceBuilder builder;
    Configure(builder.Solution(), DynamicSolve(kTimeStep, 0.9, 1e-5, 1e-3, 5));

    BeamOptions data;
    data.element_order = 5;
    data.section_refinement = 6;
    data.mass = kRotatingMass;
    data.stiffness = kCompositeStiffness;
    data.ref_axis = StraightAxisX(10.0, kHubSize);
    data.has_root_velocity = true;
    data.root_velocity = Vector6{0., 0., 0., 0., 0., kOmega};
    data.root_velocity_sets_acceleration = false;
    const std::size_t body = AddBeamBody(builder, data);
    const std::size_t hub = builder.AddNode(NodeInput{});
    NodeInput ground_input;
    ground_input.x0 = Pose{0., 0., -1., 1., 0., 0., 0.};
    const std::size_t ground = builder.AddNode(ground_input);

    BeamInterface beam = builder.Build();
    beam.AddConstraint(ConstraintInput::Fixed(ground));
    // Zero axis on purpose: the normalised-offset fallback (+z) is what the golden pins down.
    beam.AddConstraint(ConstraintInput::RevoluteJoint(ground, hub, Vector3{0., 0., 0.}));
    beam.AddConstraint(ConstraintInput::RigidJoint(hub, beam.RootNode(body)));
    for (int step = 0; step < kSteps; ++step) RequireStep(beam, "xval_revolute_joint");

    std::vector<std::size_t> node_order;
    AppendBodyNodes(beam, body, node_order);
    node_order.push_back(hub);
    node_order.push_back(ground);
    return {"xval_revolute_joint", kSteps, kTimeStep, ReadStates(beam, node_order)};
}

// ---------------------------------------------------------------------------------------------
// v1.2 cases: spherical joint + gravity, applied joint torque, structural-matrix eigenproblem.
// ---------------------------------------------------------------------------------------------
// mirror_dynamic._heavy_top_trajectory: the classic heavy top (tests/heavy_top_case.hpp) through
// the public facade -- a standalone node carrying a MassElement, a 3-row SphericalJoint to a fixed
// ground node, gravity.  Only the initial acceleration differs between the two variants.
Dump RunHeavyTopVariant(const char* name, const Vector6& initial_acceleration, double dt,
                        double atol, double rtol, std::size_t max_iter, int steps) {
    InterfaceBuilder builder;
    SolveConfig config = DynamicSolve(dt, 0.9, atol, rtol, max_iter);
    config.gravity = Vector3{0., 0., -9.81};
    Configure(builder.Solution(), config);

    NodeInput body_input;
    body_input.x0 = Pose{0., 1., 0., 1., 0., 0., 0.};
    body_input.v0 = Vector6{4.61538, 0., 0., 0., 150., -4.61538};  // v = omega x x
    body_input.vd0 = initial_acceleration;
    const std::size_t body = builder.AddNode(body_input);
    builder.AddMassElement(body, kHeavyTopMass);
    const std::size_t ground = builder.AddNode(NodeInput{});

    BeamInterface beam = builder.Build();
    // The spherical joint always derives its offset from the reference geometry, and it reads
    // positions only, so a 6-dof Fixed ground is the same model as kynema's position-only one.
    beam.AddConstraint(ConstraintInput::SphericalJoint(body, ground));
    beam.AddConstraint(ConstraintInput::Fixed(ground));
    for (int step = 0; step < steps; ++step) RequireStep(beam, name);
    return {name, steps, dt, ReadStates(beam, {body, ground})};
}

Dump RunHeavyTop() {
    // tests/xval_heavy_top.cpp: dt = 2e-4 s, 2 s = 10000 steps, atol 1e-7 / rtol 1e-6, max 15.
    return RunHeavyTopVariant("xval_heavy_top",
                              Vector6{0., 0., -0.654, -692.307, 0., 0.}, 2e-4, 1e-7, 1e-6, 15,
                              10000);
}

Dump RunHeavyTopRegression() {
    // tests/xval_heavy_top_regression.cpp: dt = 2e-3 s, 0.8 s = 400 steps, atol 1e-5/rtol 1e-3.
    return RunHeavyTopVariant("xval_heavy_top_regression",
                              Vector6{0., -21.3017325444, -30.9608307692, 661.3461692307691919, 0.,
                                      0.},
                              2e-3, 1e-5, 1e-3, 10, 400);
}

// mirror_dynamic.generator_torque_trajectory: massless rotor train -- fixed shaft base ->
// RevoluteJointTorque (axis z, 100 N m) -> azimuth -> hub at (0, 0, 1) -> beam root.  rho_inf = 0,
// 10 steps of dt = 0.01 s, no initial spin (the torque drives the train).
Dump RunGeneratorTorque() {
    constexpr int kSteps = 10;  // xval/golden/rotating_beam_generator_torque.tsv
    constexpr double kTorque = 100.;
    InterfaceBuilder builder;
    Configure(builder.Solution(), DynamicSolve(kTimeStep, 0.0, 1e-5, 1e-3, 5));

    BeamOptions data;
    data.element_order = 5;
    data.section_refinement = 6;
    data.mass = kRotatingMass;
    data.stiffness = kCompositeStiffness;
    data.ref_axis = StraightAxisX(10.0, kHubSize);
    const std::size_t body = AddBeamBody(builder, data);
    // v1.1 standalone nodes: ids 0 .. n-1, the beam nodes follow.
    const std::size_t shaft = builder.AddNode(NodeInput{});
    const std::size_t azimuth = builder.AddNode(NodeInput{});
    NodeInput hub_input;
    hub_input.x0 = Pose{0., 0., 1., 1., 0., 0., 0.};
    const std::size_t hub = builder.AddNode(hub_input);

    BeamInterface beam = builder.Build();
    beam.AddConstraint(ConstraintInput::Fixed(shaft));
    beam.AddConstraint(
        ConstraintInput::RevoluteJointTorque(shaft, azimuth, Vector3{0., 0., 1.}, kTorque));
    beam.AddConstraint(ConstraintInput::RigidJoint(azimuth, hub));
    beam.AddConstraint(ConstraintInput::RigidJoint(hub, beam.RootNode(body)));
    for (int step = 0; step < kSteps; ++step) RequireStep(beam, "xval_generator_torque");

    std::vector<std::size_t> node_order;
    AppendBodyNodes(beam, body, node_order);
    node_order.push_back(shaft);
    node_order.push_back(azimuth);
    node_order.push_back(hub);
    return {"xval_generator_torque", kSteps, kTimeStep, ReadStates(beam, node_order)};
}

// mirror_dynamic.beam_damping_eigenvector: the first generalized mode of (K, M) at the undeformed
// state.  The reduced operator drops the clamped root's six dofs, exactly like the Python mirror
// drops the first six rows/columns of System.structural_matrices().  Eigen::GeneralizedEigenSolver
// and numpy's Cholesky-reduced eigh agree to round-off, and scaling by one chosen component
// (1e-3 * omega on the dominant tip dof) removes the arbitrary eigenvector sign.
struct BeamDampingMode {
    double omega{0.};
    double zeta{0.};
    double dt{0.};
    Eigen::VectorXd velocity;  // 6 * (kBeamDampingNodes - 1) reduced dofs
};

BeamDampingMode ComputeBeamDampingMode(const BeamOptions& options) {
    InterfaceBuilder builder;
    Configure(builder.Solution(), DynamicSolve(1e-4, 1.0, 1e-5, 1e-3, 5));
    AddBeamBody(builder, options);
    BeamInterface beam = builder.Build();
    const DenseMatrix mass = beam.GetMassMatrix();
    const DenseMatrix stiffness = beam.GetStiffnessMatrix();
    const Eigen::Index n = 6 * (kBeamDampingNodes - 1);
    Eigen::MatrixXd reduced_mass = Eigen::MatrixXd::Zero(n, n);
    Eigen::MatrixXd reduced_stiffness = Eigen::MatrixXd::Zero(n, n);
    for (Eigen::Index row = 0; row < n; ++row) {
        for (Eigen::Index column = 0; column < n; ++column) {
            const Eigen::Index source_row = row + 6;
            const Eigen::Index source_column = column + 6;
            const std::size_t source = static_cast<std::size_t>(
                source_row * static_cast<Eigen::Index>(mass.cols) + source_column);
            reduced_mass(row, column) = mass.values[source];
            reduced_stiffness(row, column) = stiffness.values[source];
        }
    }
    Eigen::GeneralizedEigenSolver<Eigen::MatrixXd> solver(reduced_stiffness, reduced_mass);
    const auto values = solver.eigenvalues();
    const auto vectors = solver.eigenvectors();
    std::vector<Eigen::Index> order(static_cast<std::size_t>(values.size()));
    for (std::size_t i = 0; i < order.size(); ++i) order[i] = static_cast<Eigen::Index>(i);
    std::stable_sort(order.begin(), order.end(), [&](Eigen::Index i, Eigen::Index j) {
        return values(i).real() < values(j).real();
    });
    const Eigen::Index column = order.front();
    BeamDampingMode mode;
    mode.omega = std::sqrt(values(column).real());
    Eigen::VectorXd velocity = vectors.col(column).real();
    Eigen::Index direction = 0;
    velocity.tail(6).head(4).cwiseAbs().maxCoeff(&direction);
    mode.zeta = kBeamDampingMu[static_cast<std::size_t>(direction)] * mode.omega / 2.0;
    velocity *= 1e-3 * mode.omega / velocity.tail(6)(direction);
    mode.velocity = velocity;
    mode.dt = 2.0 * kPi /
               (mode.omega * std::sqrt(1.0 - mode.zeta * mode.zeta) *
                static_cast<double>(kBeamDampingStepsPerCycle));
    return mode;
}

Dump RunBeamDamping() {
    BeamOptions options;
    options.element_order = kBeamDampingNodes - 1;  // 5 GLL nodes
    options.section_refinement = 6;                 // 7-point Gauss-Legendre over the whole beam
    options.mass = kBeamDampingMass;
    options.stiffness = kBeamDampingStiffness;
    options.ref_axis = StraightAxisX(10.0);
    options.fixed_root = true;
    options.damping = kBeamDampingMu;
    const BeamDampingMode mode = ComputeBeamDampingMode(options);

    // Second model: the eigen-derived dt (dt is fixed at Build() time, like Model creation).
    InterfaceBuilder builder;
    Configure(builder.Solution(), DynamicSolve(mode.dt, 1.0, 1e-5, 1e-3, 5));
    const std::size_t body = AddBeamBody(builder, options);
    BeamInterface beam = builder.Build();
    const std::vector<std::size_t>& nodes = beam.NodesOfBody(body);
    for (std::size_t i = 1; i < nodes.size(); ++i) {
        Vector6 velocity{};
        for (std::size_t k = 0; k < 6; ++k) {
            velocity[k] = mode.velocity(static_cast<Eigen::Index>((i - 1) * 6 + k));
        }
        beam.SetNodeVelocity(nodes[i], velocity);
    }
    for (int step = 0; step < kBeamDampingSteps; ++step) RequireStep(beam, "xval_beam_damping");
    return {"xval_beam_damping", kBeamDampingSteps, mode.dt, ReadStates(beam, AllNodeIds(beam))};
}

Dump RunTwoBeamJoint() {
    InterfaceBuilder builder;
    // mirror_dynamic._TWO_BEAM_PARAMS: static, dt = 1, rho_inf = 1, 1e-11 / 1e-9, 20 iterations.
    SolveConfig config = StaticSolve(20);
    Configure(builder.Solution(), config);

    BeamOptions first_beam;
    first_beam.element_order = 6;
    first_beam.section_refinement = 6;  // quadrature_points = 7
    first_beam.mass = kCompositeMass;
    first_beam.stiffness = kCompositeStiffness;
    first_beam.ref_axis = StraightAxisX(10.0);
    const std::size_t first = AddBeamBody(builder, first_beam);

    BeamOptions second_beam = first_beam;
    second_beam.ref_axis = StraightAxisX(10.0, 10.0);
    const std::size_t second = AddBeamBody(builder, second_beam);

    BeamInterface beam = builder.Build();
    beam.AddConstraint(ConstraintInput::Fixed(beam.RootNode(first)));
    beam.AddConstraint(ConstraintInput::RigidJoint(beam.TipNode(first), beam.RootNode(second)));
    beam.SetNodeLoad(beam.TipNode(second), Vector6{0., 0., 100.0, 0., 0., 0.});
    RequireStep(beam, "two_beam_joint");
    return {"two_beam_joint", 1, 0.0, ReadStates(beam, AllNodeIds(beam))};
}

Dump RunBearingChain() {
    InterfaceBuilder builder;
    // mirror_dynamic.bearing_chain_case: the dynamic revolute arrangement.
    Configure(builder.Solution(), DynamicSolve(1e-3, 1.0, 1e-11, 1e-9, 20));

    BeamOptions data;
    data.element_order = 6;
    data.section_refinement = 6;
    data.mass = kCompositeMass;
    data.stiffness = kCompositeStiffness;
    data.ref_axis = StraightAxisX(10.0);
    const std::size_t body = AddBeamBody(builder, data);
    const std::size_t ghost = AddGhostBody(builder);

    BeamInterface beam = builder.Build();
    const std::size_t base = beam.RootNode(ghost);
    const std::size_t hinge = base + 1;
    beam.AddConstraint(ConstraintInput::Fixed(base));
    ConstraintInput revolute = ConstraintInput::RevoluteJoint(base, hinge, Vector3{1., 0., 0.});
    revolute.derive_offset = false;  // the ghost beam's nodes are not co-located; C++ topology's are
    revolute.offset = Vector3{0., 0., 0.};
    beam.AddConstraint(revolute);
    ConstraintInput joint = ConstraintInput::RigidJoint(hinge, beam.RootNode(body));
    joint.derive_offset = false;
    joint.offset = Vector3{0., 0., 0.};
    beam.AddConstraint(joint);

    beam.SetNodeLoad(beam.TipNode(body), Vector6{0., 0., 1e3, 0., 0., 0.});
    RequireStep(beam, "bearing_chain");

    std::vector<std::size_t> node_order{base, hinge};  // C++ construction order: base, hinge, beam
    AppendBodyNodes(beam, body, node_order);
    return {"bearing_chain", 1, 1e-3, ReadStates(beam, node_order)};
}

Dump RunHubMultiBlade() {
    constexpr int kBladeCount = 4;  // mirror_dynamic.HUB_BLADE_COUNTS.back()
    InterfaceBuilder builder;
    // mirror_dynamic._hub_model: static, dt = 1, rho_inf = 1, 1e-11 / 1e-9, 20 iterations.
    Configure(builder.Solution(), StaticSolve(20));

    std::vector<std::size_t> blades;
    for (int blade = 0; blade < kBladeCount; ++blade) {
        const double angle = 2.0 * kPi * static_cast<double>(blade) /
                             static_cast<double>(kBladeCount);
        BeamOptions data;
        data.element_order = 6;
        data.section_refinement = 6;
        data.mass = kCompositeMass;
        data.stiffness = kCompositeStiffness;
        data.ref_axis =
            StraightAxis({0., 0., 0.}, {std::cos(angle), std::sin(angle), 0.}, 10.0);
        blades.push_back(AddBeamBody(builder, data));
    }
    const std::size_t ghost = AddGhostBody(builder);

    BeamInterface beam = builder.Build();
    const std::size_t hub = beam.RootNode(ghost);
    const std::size_t dummy = hub + 1;
    beam.AddConstraint(ConstraintInput::Fixed(hub));
    beam.AddConstraint(ConstraintInput::Fixed(dummy));
    for (const std::size_t blade : blades) {
        beam.AddConstraint(ConstraintInput::RigidJoint(hub, beam.RootNode(blade)));
    }
    for (const std::size_t blade : blades) {
        beam.SetNodeLoad(beam.TipNode(blade), Vector6{0., 0., 1.0, 0., 0., 0.});
    }
    RequireStep(beam, "hub_multi_blade");

    std::vector<std::size_t> node_order{hub};  // C++ construction order: hub, then every blade
    for (const std::size_t blade : blades) AppendBodyNodes(beam, blade, node_order);
    return {"hub_multi_blade", 1, 0.0, ReadStates(beam, node_order)};
}

Dump RunRevoluteJoint() {
    InterfaceBuilder builder;
    // mirror_dynamic.revolute_joint_case: the dynamic (well-posed) arrangement.
    Configure(builder.Solution(), DynamicSolve(1e-3, 1.0, 1e-11, 1e-9, 20));

    BeamOptions data;
    data.element_order = 4;       // 5 GLL nodes
    data.section_refinement = 1;  // quadrature_points = 2
    data.mass = kRevoluteMass;
    data.stiffness = kRevoluteStiffness;
    data.ref_axis = StraightAxisX(8.0);  // REVOLUTE_LENGTH
    const std::size_t body = AddBeamBody(builder, data);
    const std::size_t ghost = AddGhostBody(builder);

    BeamInterface beam = builder.Build();
    const std::size_t hub = beam.RootNode(ghost);
    const std::size_t dummy = hub + 1;
    beam.AddConstraint(ConstraintInput::Fixed(hub));
    beam.AddConstraint(ConstraintInput::Fixed(dummy));
    beam.AddConstraint(
        ConstraintInput::RevoluteJoint(hub, beam.RootNode(body), Vector3{1., 0., 0.}));

    beam.SetNodeLoad(beam.TipNode(body), Vector6{0., 0., 1e3, 0., 0., 0.});
    RequireStep(beam, "revolute_joint");

    std::vector<std::size_t> node_order{hub};  // C++ construction order: hub, then beam nodes
    AppendBodyNodes(beam, body, node_order);
    return {"revolute_joint", 1, 1e-3, ReadStates(beam, node_order)};
}

// ---------------------------------------------------------------------------------------------
// xval_iea15mw (tests/xval_iea15mw.cpp): IEA-15-240-RWT blade through the v1.3 EXPLICIT-GEOMETRY
// entry point.  The final kynema discretisation is read from the same TSV the Python mirror reads
// (gebt.io.read_iea15mw_beam_tsv: 11 nodes with their element coordinate s, 50 refined/twisted
// sections, 50 quadrature points, mu = 0) and handed to SetExplicitNodes / SetExplicitQuadrature,
// so both ends run the identical model instead of each re-deriving it.  Clamped root, Fz = -200 kN
// on the tip, dt = 1 ms, rho_inf = 0.4, atol/rtol = 1e-10/1e-8, 20 iterations, 1000 steps.
// ---------------------------------------------------------------------------------------------
struct Iea15MwGeometry {
    std::vector<NodeInput> nodes;
    std::vector<gebt::api::SectionInput> sections;
    std::vector<std::array<double, 2>> quadrature;
    Vector6 mu{};
};

bool LoadIea15MwGeometry(const std::string& path, Iea15MwGeometry& geometry) {
    std::ifstream stream(path);
    if (!stream) return false;
    std::string line;
    while (std::getline(stream, line)) {
        if (line.empty()) continue;
        std::istringstream row(line);
        if (line[0] == '#') {
            std::string hash;
            std::string key;
            row >> hash >> key;
            if (key == "mu") {
                for (double& value : geometry.mu) row >> value;
            }
            continue;  // n_nodes / n_sections / n_quad are declarations; the rows are counted
        }
        std::string tag;
        row >> tag;
        if (tag == "node") {
            NodeInput node;
            row >> node.s;
            for (double& value : node.x0) row >> value;
            geometry.nodes.push_back(node);
        } else if (tag == "section") {
            gebt::api::SectionInput section;
            row >> section.s;
            for (auto& matrix_row : section.mass) {
                for (double& value : matrix_row) row >> value;
            }
            for (auto& matrix_row : section.stiffness) {
                for (double& value : matrix_row) row >> value;
            }
            geometry.sections.push_back(section);
        } else if (tag == "quad") {
            std::array<double, 2> point{};
            row >> point[0] >> point[1];
            geometry.quadrature.push_back(point);
        } else {
            return false;
        }
    }
    return geometry.nodes.size() >= 2 && !geometry.sections.empty() &&
           !geometry.quadrature.empty();
}

std::string Iea15MwGeometryPath() {
    std::vector<std::string> candidates;
    if (const char* data_dir = std::getenv("GEBT_XVAL_DATA_DIR")) {
        candidates.push_back(std::string{data_dir} + "/iea15mw_beam.tsv");
    }
    const std::size_t slash = g_binary_path.find_last_of('/');
    const std::string binary_dir =
        slash == std::string::npos ? std::string{"."} : g_binary_path.substr(0, slash);
    candidates.push_back(binary_dir + "/../xval/data/iea15mw_beam.tsv");
    candidates.push_back(binary_dir + "/xval/data/iea15mw_beam.tsv");
    candidates.push_back("xval/data/iea15mw_beam.tsv");
    candidates.push_back("../xval/data/iea15mw_beam.tsv");
    for (const std::string& candidate : candidates) {
        if (std::ifstream{candidate}.good()) return candidate;
    }
    std::string message = "xval_iea15mw: cannot find xval/data/iea15mw_beam.tsv; tried:";
    for (const std::string& candidate : candidates) message += "\n  " + candidate;
    throw std::runtime_error(message);
}

Dump RunIea15Mw() {
    Iea15MwGeometry geometry;
    const std::string path = Iea15MwGeometryPath();
    if (!LoadIea15MwGeometry(path, geometry)) {
        throw std::runtime_error("xval_iea15mw: cannot parse " + path);
    }
    InterfaceBuilder builder;
    Configure(builder.Solution(), DynamicSolve(1e-3, 0.4, 1e-10, 1e-8, 20));
    BeamBuilder& beam = builder.Beam(0);
    // v1.3 explicit geometry: the caller's final discretisation, used verbatim.  The fitted-path
    // knobs (element order / rule / style / refinement / ref axis) are deliberately NOT set:
    // explicit mode ignores them, so a valid descriptor must not need them.
    beam.SetExplicitNodes(geometry.nodes)
        .SetExplicitQuadrature(geometry.quadrature)
        .SetDampingProperties(geometry.mu)
        .FixRoot();  // PrescribedBC with the identity displacement, at the FIRST explicit node
    for (const gebt::api::SectionInput& section : geometry.sections) {
        beam.AddSection(section.s, section.mass, section.stiffness);
    }
    BeamInterface beam_interface = builder.Build();
    beam_interface.SetNodeLoad(beam_interface.TipNode(0), Vector6{0., 0., -200.e3, 0., 0., 0.});
    for (int step = 1; step <= 1000; ++step) RequireStep(beam_interface, "xval_iea15mw");
    return {"xval_iea15mw", 1000, 1e-3, ReadStates(beam_interface, AllNodeIds(beam_interface))};
}

// ---------------------------------------------------------------------------------------------
// Registry and main
// ---------------------------------------------------------------------------------------------
struct CaseEntry {
    const char* name;
    Dump (*run)();
};

const CaseEntry kCases[] = {
    {"cantilever", RunCantilever},
    {"composite_bending", RunCompositeBending},
    {"rollup", RunRollup},
    {"curved_bending", RunCurvedBending},
    {"static_load_bisection", RunStaticLoadBisection},
    {"xval_dynamic_composite", RunDynamicComposite},
    {"xval_rotating_beam", RunRotatingBeam},
    {"xval_massless", RunMassless},
    {"xval_rotation_control", RunRotationControl},
    {"xval_compound_rotation", RunCompoundRotation},
    {"xval_mass_force", RunMassForce},
    {"xval_precession", RunPrecession},
    {"xval_spring_mass", RunSpringMass},
    {"xval_revolute_joint", RunRevoluteJointXval},
    {"xval_heavy_top", RunHeavyTop},
    {"xval_heavy_top_regression", RunHeavyTopRegression},
    {"xval_generator_torque", RunGeneratorTorque},
    {"xval_beam_damping", RunBeamDamping},
    {"xval_iea15mw", RunIea15Mw},
    {"two_beam_joint", RunTwoBeamJoint},
    {"bearing_chain", RunBearingChain},
    {"hub_multi_blade", RunHubMultiBlade},
    {"revolute_joint", RunRevoluteJoint},
};

void PrintDump(const Dump& dump) {
    std::cout << std::setprecision(17);
    std::cout << "case " << dump.name << '\n';
    std::cout << "steps " << dump.steps << '\n';
    std::cout << "dt " << dump.dt << '\n';
    std::cout << "nodes " << dump.rows.size() << '\n';
    for (const Pose& row : dump.rows) {
        for (std::size_t component = 0; component < row.size(); ++component) {
            if (component != 0) std::cout << ' ';
            std::cout << row[component];
        }
        std::cout << '\n';
    }
}

void PrintCaseList() {
    for (const CaseEntry& entry : kCases) std::cout << entry.name << '\n';
}

}  // namespace

int main(int argc, char** argv) {
    if (argc > 0 && argv[0] != nullptr) g_binary_path = argv[0];
    if (argc == 2 && std::string(argv[1]) == "--list") {
        PrintCaseList();
        return EXIT_SUCCESS;
    }
    if (argc != 2) {
        std::fprintf(stderr, "usage: %s <case>\n       %s --list\n", argv[0], argv[0]);
        return 2;
    }
    const std::string requested = argv[1];
    for (const CaseEntry& entry : kCases) {
        if (requested == entry.name) {
            try {
                PrintDump(entry.run());
            } catch (const std::exception& error) {
                std::fprintf(stderr, "gebt_state_dump: %s: %s\n", entry.name, error.what());
                return EXIT_FAILURE;
            }
            return EXIT_SUCCESS;
        }
    }
    std::fprintf(stderr, "gebt_state_dump: unknown case '%s' (try --list)\n", requested.c_str());
    return 2;
}
