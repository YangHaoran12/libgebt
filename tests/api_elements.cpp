// Acceptance test for the v1.1 public api facade additions (gebt/api/gebt.hpp):
//
//   1. initial-condition decomposition   RootInput::velocity_sets_acceleration and
//                                        BeamBuilder::SetRootVelocity(velocity, bool)
//   2. standalone nodes                  InterfaceBuilder::AddNode / NodeCount
//   3. point masses and springs          InterfaceBuilder::AddMassElement / AddSpringElement
//   4. RotationControl                   ConstraintKind::RotationControl,
//                                        ConstraintInput::RotationControl and
//                                        BeamInterface::SetConstraintControl
//
// The acceptance rule for every model built through the facade is the same one the other api tests
// use: build the SAME physical model twice -- once through the public api, once through the
// low-level Model / elements::Beams / State / step API -- run both, and compare every node's state
// plus the constraint multipliers. The facade is allowed to differ only where it deliberately
// recomputes geometry (the reference-line fit / quadrature), and for the models here it does not:
// standalone nodes and mass/spring elements are stored verbatim, and the 2-node beam used by the
// RotationControl case uses the sections and the 2-point GLL rule exactly as supplied, so the two
// models are bit-identical and the comparisons below come out at 0.0.
//
// WHY THE MASS/SPRING CASE LOCATES THE EQUILIBRIUM FROM REACTION FORCES instead of letting the
// static solver find it: the core assembles the static tangent of a mass element as
// beta_prime * M, and StepParameters sets beta_prime = 0 for a static solve (kynema-fmb
// step/step_parameters.hpp:46, reproduced in include/gebt/state/integrator.hpp:46-47). A standalone
// mass node therefore has three rotational dofs with no stiffness at all, and the static KKT matrix
// is singular -- a free mass+spring static solve cannot converge by construction, in the
// reference implementation no less than here (kynema's spring-mass regression is a DYNAMIC test).
// The equilibrium itself is unambiguous, so this test locates it from static solves instead:
// prescribe the mass node to two displacements, read the vertical constraint reaction lambda(delta),
// which is linear, and solve lambda(delta*) = 0. That delta* is the extension at which spring force
// balances weight: the answer comes out of the solver, not out of the test's arithmetic.
//
// All three sub-cases of case 2 compare api vs low-level to 1e-12 and the analytic extension to
// 1e-10 relative, as the acceptance criteria require.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "gebt/api/gebt.hpp"
#include "gebt/elements/beams.hpp"
#include "gebt/math/quaternion.hpp"
#include "gebt/math/quadrature.hpp"
#include "gebt/model/model.hpp"
#include "gebt/state/state.hpp"
#include "gebt/step/step.hpp"

namespace {

using namespace gebt;

constexpr double kPi = 3.14159265358979323846264338327950288;

int g_failures = 0;

void Fail(const std::string& what) {
    std::printf("  FAILED: %s\n", what.c_str());
    ++g_failures;
}

bool Expect(bool ok, const std::string& what) {
    if (!ok) Fail(what);
    return ok;
}

bool ExpectClose(double got, double want, double tolerance, const std::string& what) {
    const double diff = std::abs(got - want);
    if (diff > tolerance) {
        Fail(what + " (got " + std::to_string(got) + ", expected " + std::to_string(want) +
             ", |diff| = " + std::to_string(diff) + " > " + std::to_string(tolerance) + ")");
        return false;
    }
    return true;
}

bool ExpectRelativeClose(double got, double want, double relative_tolerance,
                         const std::string& what) {
    const double scale = std::abs(want) > 0. ? std::abs(want) : 1.;
    return ExpectClose(got, want, relative_tolerance * scale, what);
}

//------------------------------------------------------------------------------
// POD <-> Eigen conversion helpers (the test must speak both vocabularies).
//------------------------------------------------------------------------------
api::Matrix6 ApiMatrix(const Mat6& m) {
    api::Matrix6 out{};
    for (std::size_t i = 0; i < 6; ++i) {
        for (std::size_t j = 0; j < 6; ++j) {
            out[i][j] = m(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j));
        }
    }
    return out;
}

Mat6 DiagonalMatrix(std::array<double, 6> diagonal) {
    Mat6 out = Mat6::Zero();
    for (int i = 0; i < 6; ++i) out(i, i) = diagonal[static_cast<std::size_t>(i)];
    return out;
}

//------------------------------------------------------------------------------
// Comparison bookkeeping: remember the worst difference and where it came from, then report once.
//------------------------------------------------------------------------------
struct Difference {
    double worst{0.};
    std::string where;

    void Check(double got, double want, std::string what) {
        const double diff = std::abs(got - want);
        if (diff > worst) {
            worst = diff;
            where = std::move(what);
        }
    }

    [[nodiscard]] bool Within(double tolerance) const { return worst <= tolerance; }
};

bool Report(const std::string& label, const Difference& diff, double tolerance) {
    const bool ok = diff.Within(tolerance);
    std::printf("  %-56s worst |api - low-level| = %.3e  %s\n", label.c_str(), diff.worst,
                ok ? "PASS" : "FAIL");
    if (!ok) {
        Fail(label + " differs from the low-level reference by " + std::to_string(diff.worst) +
             " at " + diff.where);
    }
    return ok;
}

// Every node's motion, as the public facade reports it vs. the raw State.
void CompareState(const api::BeamInterface& api, const State& state, Difference& diff) {
    for (std::size_t node = 0; node < api.NumNodes(); ++node) {
        const api::NodeData data = api.GetNode(node);
        const std::string tag = "node " + std::to_string(node) + " ";
        for (std::size_t c = 0; c < 3; ++c) {
            diff.Check(data.displacement[c], state.u[node](static_cast<Eigen::Index>(c)),
                       tag + "u" + std::to_string(c));
        }
        for (std::size_t c = 0; c < 4; ++c) {
            diff.Check(data.displacement[3 + c], state.r[node](static_cast<Eigen::Index>(c)),
                       tag + "r" + std::to_string(c));
        }
        for (std::size_t c = 0; c < 6; ++c) {
            diff.Check(data.velocity[c], state.v[node](static_cast<Eigen::Index>(c)),
                       tag + "v" + std::to_string(c));
            diff.Check(data.acceleration[c], state.vd[node](static_cast<Eigen::Index>(c)),
                       tag + "vd" + std::to_string(c));
        }
    }
}

// The whole multiplier vector through the facade vs. the low-level lambda.
void CompareConstraintLoads(const api::BeamInterface& api, const std::vector<double>& lambda,
                            Difference& diff) {
    std::vector<double> api_loads;
    api.GetConstraintLoads(api_loads);
    diff.Check(static_cast<double>(api_loads.size()), static_cast<double>(lambda.size()),
               "lambda vector size");
    const std::size_t n = std::min(api_loads.size(), lambda.size());
    for (std::size_t r = 0; r < n; ++r) {
        diff.Check(api_loads[r], lambda[r], "lambda[" + std::to_string(r) + "]");
    }
}

//------------------------------------------------------------------------------
// Case 1: initial-condition decomposition
//
// One straight beam along +x, root velocity (0, 0, 0, 0, 0, omega). Placing the body in space gives
// every node the rigid-body field
//     v0  = omega x r                      (unchanged by the flag)
//     vd0 = omega x (omega x r)            sets_acceleration == true   (v1.0 behaviour, default)
//     vd0 = 0                              sets_acceleration == false, because acceleration == 0
// with r = (x0 + u0) - root_location. The facade must reproduce that exactly; NodeData::velocity
// and NodeData::acceleration are read back through GetNode().
//------------------------------------------------------------------------------
constexpr std::size_t kInitialConditionOrder = 4;   // 5 GLL nodes
constexpr double kInitialConditionLength = 10.;
constexpr double kInitialConditionOmega = 2.;

api::BeamInterface BuildSpinningBeam(bool sets_acceleration, bool use_single_argument_call) {
    api::InterfaceBuilder builder;
    const Mat6 mass = DiagonalMatrix({1.0, 1.0, 1.0, 0.1, 0.1, 0.1});
    const Mat6 stiffness = DiagonalMatrix({1.e5, 1.e4, 1.e4, 1.e3, 1.e3, 1.e3});
    api::BeamBuilder& beam = builder.Beam(0);
    beam.SetElementOrder(kInitialConditionOrder)
        .AddRefAxisPoint(0., {0., 0., 0.})
        .AddRefAxisPoint(1., {kInitialConditionLength, 0., 0.})
        .AddSection(0., ApiMatrix(mass), ApiMatrix(stiffness))
        .AddSection(1., ApiMatrix(mass), ApiMatrix(stiffness))
        .FreeRoot();
    const api::Vector6 root_velocity{0., 0., 0., 0., 0., kInitialConditionOmega};
    if (use_single_argument_call) {
        beam.SetRootVelocity(root_velocity);  // the v1.0 spelling must still compile and mean "true"
    } else {
        beam.SetRootVelocity(root_velocity, sets_acceleration);
    }
    return builder.Build();
}

void CheckInitialConditions(const api::BeamInterface& beam, bool sets_acceleration,
                            const std::string& label) {
    const Vec3 omega{0., 0., kInitialConditionOmega};
    const std::size_t expected_nodes = kInitialConditionOrder + 1;
    Expect(beam.NumNodes() == expected_nodes,
           label + ": expected " + std::to_string(expected_nodes) + " nodes");
    Expect(beam.GetBeamInput(0).root.velocity_sets_acceleration == sets_acceleration,
           label + ": RootInput::velocity_sets_acceleration was not stored");

    for (std::size_t node = 0; node < beam.NumNodes(); ++node) {
        const api::NodeData data = beam.GetNode(node);
        // u0 == 0 and the root sits at the origin, so r is the reference position itself.
        const Vec3 r{data.position[0], data.position[1], data.position[2]};
        const std::string tag = label + " node " + std::to_string(node) + " ";
        const Vec3 velocity = omega.cross(r);
        const Vec3 acceleration =
            sets_acceleration ? omega.cross(omega.cross(r)) : Vec3::Zero();
        for (std::size_t c = 0; c < 3; ++c) {
            ExpectClose(data.velocity[c], velocity(static_cast<Eigen::Index>(c)), 1.e-15,
                        tag + "v" + std::to_string(c));
            ExpectClose(data.velocity[3 + c], omega(static_cast<Eigen::Index>(c)), 1.e-15,
                        tag + "w" + std::to_string(c));
            ExpectClose(data.acceleration[c], acceleration(static_cast<Eigen::Index>(c)), 1.e-15,
                        tag + "vd" + std::to_string(c));
            ExpectClose(data.acceleration[3 + c], 0., 1.e-15, tag + "alpha" + std::to_string(c));
        }
    }
}

bool RunInitialConditionModes() {
    std::printf("\ncase 1: initial-condition decomposition (velocity_sets_acceleration)\n");

    // true: the full rigid-body field, centripetal term included.
    const auto centripetal = BuildSpinningBeam(/*sets_acceleration=*/true,
                                               /*use_single_argument_call=*/false);
    CheckInitialConditions(centripetal, true, "sets_acceleration=true");

    // false: same velocities, but vd0 == 0 for a zero root acceleration.
    const auto velocity_only = BuildSpinningBeam(/*sets_acceleration=*/false,
                                                 /*use_single_argument_call=*/false);
    CheckInitialConditions(velocity_only, false, "sets_acceleration=false");

    // The one-argument call must keep the v1.0 behaviour exactly (default true).
    const auto default_call = BuildSpinningBeam(/*sets_acceleration=*/true,
                                                /*use_single_argument_call=*/true);
    CheckInitialConditions(default_call, true, "default-argument call");

    // The two modes must produce the SAME velocity field: the flag only splits the acceleration.
    Difference diff;
    for (std::size_t node = 0; node < centripetal.NumNodes(); ++node) {
        const api::NodeData a = centripetal.GetNode(node);
        const api::NodeData b = velocity_only.GetNode(node);
        for (std::size_t c = 0; c < 6; ++c) {
            diff.Check(b.velocity[c], a.velocity[c],
                       "v" + std::to_string(c) + " node " + std::to_string(node));
        }
    }
    const bool ok = Report("velocity field identical in both modes", diff, 0.);

    // And the acceleration must actually differ (the false mode is not silently ignored).
    const api::NodeData tip_centripetal = centripetal.GetNode(centripetal.NumNodes() - 1);
    const api::NodeData tip_velocity_only = velocity_only.GetNode(velocity_only.NumNodes() - 1);
    const double tip_accel_diff =
        std::abs(tip_centripetal.acceleration[0] - tip_velocity_only.acceleration[0]);
    Expect(tip_accel_diff > 1. * (kInitialConditionOmega * kInitialConditionOmega *
                                  kInitialConditionLength * 0.5),
           "sets_acceleration=false did not remove the centripetal term");
    return ok && g_failures == 0;
}

//------------------------------------------------------------------------------
// Case 2: standalone mass + spring, static equilibrium under gravity
//
// Model (identical for the facade and the low-level reference):
//   node 0  standalone support, Fixed, at the origin
//   node 1  standalone mass, reference position (0, 0, -L0), carrying a 6x6 MassElement
//   spring  node0 <-> node1, stiffness K, undeformed length L0
//   gravity (0, 0, -g)
// Static equilibrium: the spring stretches by delta* = m g / K and the constraint reaction needed
// to HOLD the mass node there is zero; holding it at delta = 0 (reference length) needs
// lambda_z = -m g. lambda(delta) is linear, so two prescribed displacements are enough to locate
// delta* without assuming the answer (see the file header for why the solver cannot find it
// directly).
//------------------------------------------------------------------------------
constexpr double kMass = 2.0;
constexpr double kMassInertia = 0.5;
constexpr double kSpringStiffness = 50.;
constexpr double kSpringLength = 1.;
constexpr double kGravity = 9.81;
constexpr double kStaticTimeStep = 1.e-3;
constexpr double kStaticAtol = 1.e-13;
constexpr double kStaticRtol = 1.e-11;
constexpr std::size_t kStaticIterations = 15;

double AnalyticExtension() { return kMass * kGravity / kSpringStiffness; }

api::Matrix6 MassElementMatrix() {
    return ApiMatrix(DiagonalMatrix(
        {kMass, kMass, kMass, kMassInertia, kMassInertia, kMassInertia}));
}

struct ApiMassSpring {
    api::BeamInterface beam;
    std::size_t prescribed_constraint{0};
};

ApiMassSpring BuildMassSpringApi() {
    api::InterfaceBuilder builder;
    builder.Solution()
        .EnableStaticSolve()
        .SetTimeStep(kStaticTimeStep)
        .SetDampingFactor(0.)
        .SetMaximumNonlinearIterations(kStaticIterations)
        .SetTolerances(kStaticAtol, kStaticRtol)
        .SetStaticLoadRetries(1)
        .SetGravity({0., 0., -kGravity});

    api::NodeInput support;
    support.x0 = {0., 0., 0., 1., 0., 0., 0.};
    builder.AddNode(support);

    api::NodeInput mass_node;
    mass_node.x0 = {0., 0., -kSpringLength, 1., 0., 0., 0.};
    builder.AddNode(mass_node);

    builder.AddMassElement(1, MassElementMatrix());
    builder.AddSpringElement(0, 1, kSpringStiffness, kSpringLength);

    auto beam = builder.Build();
    beam.AddConstraint(api::ConstraintInput::Fixed(0));
    const std::size_t prescribed =
        beam.AddConstraint(api::ConstraintInput::Prescribed(1, {0., 0., 0., 1., 0., 0., 0.}));
    return ApiMassSpring{std::move(beam), prescribed};
}

// Hand-built low-level twin of BuildMassSpringApi: Model::AddNode / AddMassElement / AddSpringElement
// plus Model::AddFixedBC and Model::AddPrescribedBC.
struct LowMassSpring {
    Model model;
    elements::Beams beams;  // no beams: the assembler tolerates an empty beam set
    State state;
    std::vector<double> lambda;
    StepParameters params;

    explicit LowMassSpring(double prescribed_z)
        : params(StepParameters::FromRhoInf(/*dynamic=*/false, kStaticIterations, kStaticTimeStep,
                                            0., kStaticAtol, kStaticRtol, /*num_retries=*/1)) {
        model.gravity = {0., 0., -kGravity};

        Node support;
        support.x0 = Vec3::Zero();
        const auto support_id = model.AddNode(support);

        Node mass_node;
        mass_node.x0 = Vec3{0., 0., -kSpringLength};
        const auto mass_id = model.AddNode(mass_node);

        MassElement mass;
        mass.node = mass_id;
        mass.M_star = DiagonalMatrix({kMass, kMass, kMass, kMassInertia, kMassInertia,
                                      kMassInertia});
        model.AddMassElement(mass);

        SpringElement spring;
        spring.node0 = support_id;
        spring.node1 = mass_id;
        spring.stiffness = kSpringStiffness;
        spring.undeformed_length = kSpringLength;
        model.AddSpringElement(spring);

        model.AddFixedBC(support_id);
        model.AddPrescribedBC(mass_id, Vec3{0., 0., prescribed_z}, Quat{1., 0., 0., 0.});
    }

    void Finish() {
        model.Finalize();
        beams.Build(model);
        state.InitFromModel(model);
        lambda.assign(static_cast<std::size_t>(model.Layout().n_constraint_dofs), 0.);
    }

    step::StepResult Step() {
        return step::Step(model, beams, model.SparsityPattern(), state, lambda, params);
    }
};

bool RunMassSpringStatic() {
    std::printf("\ncase 2: standalone mass + spring, static equilibrium\n");

    const double expected_extension = AnalyticExtension();  // m g / K
    const double prescribed_z[3] = {0., -0.1, -expected_extension};
    double reaction_z[3] = {0., 0., 0.};
    Difference worst;

    for (int c = 0; c < 3; ++c) {
        const double dz = prescribed_z[c];
        const std::string tag = "delta_z=" + std::to_string(dz);

        auto api_system = BuildMassSpringApi();
        Expect(api_system.beam.NumNodes() == 2, tag + ": standalone node count");
        Expect(api_system.beam.NumBodies() == 0, tag + ": no beam body was configured");
        api_system.beam.SetConstraintDisplacement(api_system.prescribed_constraint,
                                                  api::Pose{0., 0., dz, 1., 0., 0., 0.});
        const bool api_converged = api_system.beam.Step();
        Expect(api_converged, tag + ": facade static step did not converge");

        LowMassSpring low(dz);
        low.Finish();
        const auto low_result = low.Step();
        Expect(low_result.converged, tag + ": low-level static step did not converge");

        // Same model, same solver -> same answer.
        Difference diff;
        CompareState(api_system.beam, low.state, diff);
        CompareConstraintLoads(api_system.beam, low.lambda, diff);
        Report(tag + " api vs low-level", diff, 1.e-12);
        if (diff.worst > worst.worst) worst = diff;

        // The prescribed displacement is enforced ...
        const api::NodeData mass = api_system.beam.GetNode(1);
        for (std::size_t k = 0; k < 2; ++k) {
            ExpectClose(mass.displacement[k], 0., 1.e-13, tag + ": prescribed u_" +
                                                             std::to_string(k));
        }
        ExpectClose(mass.displacement[2], dz, 1.e-13, tag + ": prescribed u_z");
        // ... and the reaction is the vertical multiplier of the prescribed constraint.
        const auto loads = api_system.beam.GetConstraintLoads(api_system.prescribed_constraint);
        Expect(loads.size() == 6, tag + ": PrescribedBC must have 6 rows");
        reaction_z[c] = loads.empty() ? 0. : loads[2];

        // Reference length at delta = 0, stretched by -dz otherwise.
        const api::NodeData support = api_system.beam.GetNode(0);
        const double dx = mass.position[0] - support.position[0];
        const double dy = mass.position[1] - support.position[1];
        const double dz_position = mass.position[2] - support.position[2];
        const double length = std::sqrt(dx * dx + dy * dy + dz_position * dz_position);
        ExpectRelativeClose(length, kSpringLength - dz, 1.e-12,
                            tag + ": spring length after the static solve");
    }

    // Static balance: lambda(delta) = K * delta - m g, linear in the prescribed displacement.
    // Its root is the free equilibrium extension, obtained by interpolation of two solves.
    const double lambda_0 = reaction_z[0];
    const double lambda_1 = reaction_z[1];
    const double delta_star =
        -lambda_0 * (prescribed_z[1] - prescribed_z[0]) / (lambda_1 - lambda_0);
    const double extension_star = -delta_star;
    std::printf("  reaction at delta=0            = %.15e (analytic -m g = %.15e)\n", lambda_0,
                -kMass * kGravity);
    std::printf("  reaction at delta=-0.1         = %.15e\n", lambda_1);
    std::printf("  equilibrium extension from the two reactions = %.15e (m g / K = %.15e)\n",
                extension_star, expected_extension);
    ExpectRelativeClose(lambda_0, -kMass * kGravity, 1.e-10,
                        "reaction at the reference length must be -m g");
    ExpectRelativeClose(extension_star, expected_extension, 1.e-10,
                        "equilibrium extension inferred from the reactions must be m g / K");
    // And at that extension the required reaction vanishes: it IS the equilibrium.
    ExpectClose(reaction_z[2], 0., 1.e-10 * kMass * kGravity,
                "reaction at delta = -m g / K must be zero");

    Report("case 2 worst api vs low-level", worst, 1.e-12);
    return g_failures == 0;
}

//------------------------------------------------------------------------------
// Case 3: RotationControl
//
// A pinned 2-node beam: standalone base node 0 clamped at the origin, beam root node 1 joined to it
// by a RotationControl about +z, beam tip node 2 free. The commanded angle is ramped by
// SetConstraintControl(), so the numeric value the core reads through its control pointer changes
// every step; the relative rotation of the target must follow it exactly, the beam must actually
// move, and the trajectory must equal a model built through Model::AddRotationControl bit for bit.
//
// The 2-node beam is deliberate: with element_order 1 and the default Segmented/GaussLobatto
// quadrature, the facade's refined section list IS the user section list and the quadrature IS the
// 2-point GLL rule {{-1, 1}, {1, 1}}, so the low-level twin can be built bit-identically rather
// than only up to the fit's rounding (the "same model" comparison is then exact).
//------------------------------------------------------------------------------
constexpr std::size_t kRotationBeamNodes = 2;
constexpr double kRotationBeamLength = 10.;
constexpr double kRotationTimeStep = 1.e-2;
constexpr std::size_t kRotationSteps = 10;
constexpr double kRotationAtol = 1.e-10;
constexpr double kRotationRtol = 1.e-8;
constexpr std::size_t kRotationIterations = 15;

Mat6 RotationBeamMass() {
    return DiagonalMatrix({8.538e-2, 8.538e-2, 8.538e-2, 1.4433e-2, 0.40972e-2, 1.0336e-2});
}

Mat6 RotationBeamStiffness() {
    Mat6 c = Mat6::Zero();
    c(0, 0) = 1368.17e3;
    c(1, 1) = 88.56e3;
    c(2, 2) = 38.78e3;
    c(3, 3) = 16.9600e3;
    c(3, 4) = 17.6100e3;
    c(3, 5) = -0.3510e3;
    c(4, 3) = 17.6100e3;
    c(4, 4) = 59.1200e3;
    c(4, 5) = -0.3700e3;
    c(5, 3) = -0.3510e3;
    c(5, 4) = -0.3700e3;
    c(5, 5) = 141.470e3;
    return c;
}

struct RotationCase {
    api::BeamInterface beam;
    std::size_t rotation_control{0};
};

RotationCase BuildRotationControlApi() {
    api::InterfaceBuilder builder;
    builder.Solution()
        .EnableDynamicSolve()
        .SetTimeStep(kRotationTimeStep)
        .SetDampingFactor(0.9)
        .SetMaximumNonlinearIterations(kRotationIterations)
        .SetTolerances(kRotationAtol, kRotationRtol)
        .SetGravity({0., 0., 0.});

    api::NodeInput base;
    base.x0 = {0., 0., 0., 1., 0., 0., 0.};
    builder.AddNode(base);

    builder.Beam(0)
        .SetElementOrder(kRotationBeamNodes - 1)
        .AddRefAxisPoint(0., {0., 0., 0.})
        .AddRefAxisPoint(1., {kRotationBeamLength, 0., 0.})
        .AddSection(0., ApiMatrix(RotationBeamMass()), ApiMatrix(RotationBeamStiffness()))
        .AddSection(1., ApiMatrix(RotationBeamMass()), ApiMatrix(RotationBeamStiffness()))
        .FreeRoot();

    auto beam = builder.Build();
    beam.AddConstraint(api::ConstraintInput::Fixed(0));
    const std::size_t rotation_control =
        beam.AddConstraint(api::ConstraintInput::RotationControl(0, 1, {0., 0., 1.}));
    return RotationCase{std::move(beam), rotation_control};
}

// Low-level twin: nodes copied bit-exactly from the facade (GetNode at build time gives
// x = x0 + u = x0 and q_total = r (x) q0 = q0), the same beam element, Model::AddRotationControl,
// and a local double as the control storage.
struct LowRotationCase {
    Model model;
    elements::Beams beams;
    State state;
    std::vector<double> lambda;
    StepParameters params{StepParameters::FromRhoInf(/*dynamic=*/true, kRotationIterations,
                                                     kRotationTimeStep, 0.9, kRotationAtol,
                                                     kRotationRtol)};
    double pitch{0.};

    explicit LowRotationCase(const api::BeamInterface& api) {
        model.gravity = {0., 0., 0.};
        const auto gll = math::GetGllLocations(static_cast<int>(kRotationBeamNodes) - 1);
        std::vector<std::uint32_t> ids;
        for (std::size_t i = 0; i < api.NumNodes(); ++i) {
            const auto data = api.GetNode(i);
            Node node;
            node.x0 = Vec3{data.position[0], data.position[1], data.position[2]};
            node.q0 = Quat{data.position[3], data.position[4], data.position[5],
                           data.position[6]};
            // Standalone nodes come first (node 0 == the base); the beam nodes carry the GLL s.
            node.s = (i == 0) ? 0. : 0.5 * (gll[i - 1] + 1.);
            ids.push_back(model.AddNode(node));
        }

        BeamElement element;
        element.node_ids.assign(ids.begin() + 1, ids.end());
        element.sections.push_back(
            BeamSection{0., RotationBeamMass(), RotationBeamStiffness()});
        element.sections.push_back(
            BeamSection{1., RotationBeamMass(), RotationBeamStiffness()});
        // The facade's Segmented + GaussLobatto + section_refinement 0 quadrature, written out.
        element.quadrature = {{-1., 1.}, {1., 1.}};
        model.AddBeamElement(element);

        model.AddFixedBC(ids[0]);
        model.AddRotationControl(ids[0], ids[1], Vec3::UnitZ(), &pitch);
    }

    void Finish() {
        model.Finalize();
        beams.Build(model);
        state.InitFromModel(model);
        lambda.assign(static_cast<std::size_t>(model.Layout().n_constraint_dofs), 0.);
    }

    step::StepResult Step() {
        return step::SolveStep(model, beams, model.SparsityPattern(), state, lambda, params);
    }
};

// The relative rotation of the beam root, which the RotationControl pins to axis * control.
Vec3 TargetRotationVector(const api::BeamInterface& beam) {
    const api::NodeData target = beam.GetNode(1);
    const Quat r{target.displacement[3], target.displacement[4], target.displacement[5],
                 target.displacement[6]};
    return math::QuaternionToRotationVector(r);
}

bool RunRotationControl() {
    std::printf("\ncase 3: RotationControl driven through SetConstraintControl\n");

    auto api_case = BuildRotationControlApi();
    Expect(api_case.beam.NumNodes() == 3, "RotationControl: node numbering");
    Expect(api_case.beam.NumBodies() == 1, "RotationControl: one beam body");
    Expect(api_case.beam.RootNode() == 1, "RotationControl: beam root must be node 1");

    LowRotationCase low(api_case.beam);
    low.Finish();

    Difference worst;
    bool ok = true;
    for (std::size_t step = 1; step <= kRotationSteps; ++step) {
        const double angle = kRotationTimeStep * static_cast<double>(step) * kPi / 2.;
        api_case.beam.SetConstraintControl(api_case.rotation_control, angle);
        low.pitch = angle;

        const bool api_converged = api_case.beam.Step();
        const auto low_result = low.Step();
        ok &= Expect(api_converged, "RotationControl step " + std::to_string(step) +
                                        ": facade did not converge");
        ok &= Expect(low_result.converged, "RotationControl step " + std::to_string(step) +
                                               ": low-level did not converge");

        // The commanded angle is followed by the target's relative rotation (base is clamped, so
        // the relative rotation IS the target's state r).
        const Vec3 rotation = TargetRotationVector(api_case.beam);
        const std::string tag = "step " + std::to_string(step) + ": ";
        ok &= ExpectClose(rotation(0), 0., 1.e-12, tag + "rotation about x");
        ok &= ExpectClose(rotation(1), 0., 1.e-12, tag + "rotation about y");
        ok &= ExpectClose(rotation(2), angle, 1.e-12, tag + "commanded rotation about z");

        Difference diff;
        CompareState(api_case.beam, low.state, diff);
        CompareConstraintLoads(api_case.beam, low.lambda, diff);
        if (diff.worst > worst.worst) worst = diff;
    }
    ok &= Report("RotationControl trajectory api vs low-level", worst, 1.e-12);

    // The beam must actually respond, not just sit at the commanded root angle.
    const api::NodeData tip = api_case.beam.GetNode(2);
    const double tip_motion = std::sqrt(tip.displacement[0] * tip.displacement[0] +
                                        tip.displacement[1] * tip.displacement[1] +
                                        tip.displacement[2] * tip.displacement[2]);
    std::printf("  tip displacement after %zu steps = %.6e\n", kRotationSteps, tip_motion);
    ok &= Expect(tip_motion > 0.1, "RotationControl: the beam tip did not move");
    ok &= Expect(api_case.beam.TimeStepIndex() == kRotationSteps,
                 "RotationControl: TimeStepIndex does not track the steps");

    // Save/Restore semantics, documented in interface.hpp: the commanded angle is an EXTERNAL
    // input, not part of the state, so RestoreState() must not roll it back. After restoring the
    // step-10 state and setting 0.5 rad, the next step must obey 0.5 rad (not the angle that was
    // current when SaveState() ran, which was ~0.157 rad).
    api_case.beam.SaveState();
    api_case.beam.SetConstraintControl(api_case.rotation_control, 0.5);
    api_case.beam.RestoreState();
    ok &= Expect(api_case.beam.Step(), "RotationControl: step after RestoreState() did not converge");
    const Vec3 rotation_after_restore = TargetRotationVector(api_case.beam);
    ok &= ExpectClose(rotation_after_restore(2), 0.5, 1.e-12,
                      "RotationControl: SetConstraintControl must survive RestoreState()");

    // The control slot must also survive a LATER AddConstraint(): every AddConstraint rebuilds the
    // core Model from the facade's stored reference data, and the RotationControl's control pointer
    // has to come through that rebuild unchanged. The extra Fixed constraint sits on an isolated
    // standalone node, so it changes nothing about the beam.
    {
        api::InterfaceBuilder rebuild_builder;
        rebuild_builder.Solution()
            .EnableDynamicSolve()
            .SetTimeStep(kRotationTimeStep)
            .SetDampingFactor(0.9)
            .SetMaximumNonlinearIterations(kRotationIterations)
            .SetTolerances(kRotationAtol, kRotationRtol)
            .SetGravity({0., 0., 0.});
        api::NodeInput rebuild_base;
        rebuild_base.x0 = {0., 0., 0., 1., 0., 0., 0.};
        rebuild_builder.AddNode(rebuild_base);
        api::NodeInput spare;
        spare.x0 = {1., 0., 0., 1., 0., 0., 0.};
        rebuild_builder.AddNode(spare);
        rebuild_builder.Beam(0)
            .SetElementOrder(kRotationBeamNodes - 1)
            .AddRefAxisPoint(0., {0., 0., 0.})
            .AddRefAxisPoint(1., {kRotationBeamLength, 0., 0.})
            .AddSection(0., ApiMatrix(RotationBeamMass()), ApiMatrix(RotationBeamStiffness()))
            .AddSection(1., ApiMatrix(RotationBeamMass()), ApiMatrix(RotationBeamStiffness()))
            .FreeRoot();
        auto rebuilt = rebuild_builder.Build();
        rebuilt.AddConstraint(api::ConstraintInput::Fixed(0));
        const std::size_t rebuilt_control =
            rebuilt.AddConstraint(api::ConstraintInput::RotationControl(0, 2, {0., 0., 1.}));
        rebuilt.AddConstraint(api::ConstraintInput::Fixed(1));  // forces another model rebuild
        rebuilt.SetConstraintControl(rebuilt_control, 0.05);
        ok &= Expect(rebuilt.Step(), "RotationControl: step after a later AddConstraint()");
        const api::NodeData rebuilt_target = rebuilt.GetNode(2);
        const Quat rebuilt_r{rebuilt_target.displacement[3], rebuilt_target.displacement[4],
                             rebuilt_target.displacement[5], rebuilt_target.displacement[6]};
        const Vec3 rebuilt_rotation = math::QuaternionToRotationVector(rebuilt_r);
        ok &= ExpectClose(rebuilt_rotation(2), 0.05, 1.e-12,
                          "RotationControl: control pointer must survive a later AddConstraint()");
    }

    if (!ok) Fail("case 3 had failing checks");
    return ok;
}

//------------------------------------------------------------------------------
// Case 4: node numbering -- standalone nodes first, beam nodes afterwards.
//------------------------------------------------------------------------------
bool RunNodeNumbering() {
    std::printf("\ncase 4: standalone node numbering\n");

    api::InterfaceBuilder builder;
    api::NodeInput first;
    first.x0 = {1., 2., 3., 1., 0., 0., 0.};
    api::NodeInput second;
    second.x0 = {4., 5., 6., 1., 0., 0., 0.};
    const std::size_t id0 = builder.AddNode(first);
    const std::size_t id1 = builder.AddNode(second);
    bool ok = Expect(id0 == 0 && id1 == 1, "AddNode must return 0, 1, ... in call order");
    ok &= Expect(builder.NodeCount() == 2, "NodeCount must count standalone nodes only");

    // A beam added afterwards must be numbered after the standalone nodes.
    builder.Beam(0)
        .SetElementOrder(2)  // 3 nodes
        .AddRefAxisPoint(0., {0., 0., 0.})
        .AddRefAxisPoint(1., {5., 0., 0.})
        .AddSection(0., ApiMatrix(RotationBeamMass()), ApiMatrix(RotationBeamStiffness()))
        .AddSection(1., ApiMatrix(RotationBeamMass()), ApiMatrix(RotationBeamStiffness()));
    ok &= Expect(builder.BeamCount() == 1, "BeamCount must still count beam bodies only");
    ok &= Expect(builder.NodeCount() == 2, "NodeCount must not count beam nodes");

    // A mass element may name a beam node and a spring may span standalone <-> beam: both ids are
    // in range once the beams exist, which is what Build() validates.
    builder.AddMassElement(2, MassElementMatrix());
    builder.AddSpringElement(0, 2, 10., 1.);

    auto beam = builder.Build();
    ok &= Expect(beam.NumNodes() == 5, "total node count must be 2 standalone + 3 beam");
    ok &= Expect(beam.NumBodies() == 1, "one beam body");
    const api::BodyData body = beam.GetBody(0);
    ok &= Expect(body.node_ids.size() == 3, "beam body node count");
    ok &= Expect(!body.node_ids.empty() && body.node_ids.front() == 2,
                 "beam root must be node 2 (after the two standalone nodes)");
    ok &= Expect(body.node_ids.back() == 4, "beam tip must be node 4");
    ok &= Expect(beam.RootNode() == 2 && beam.TipNode() == 4, "RootNode/TipNode must agree");

    // The standalone nodes read back exactly as supplied.
    const api::NodeData node0 = beam.GetNode(0);
    const api::NodeData node1 = beam.GetNode(1);
    for (std::size_t c = 0; c < 3; ++c) {
        ok &= ExpectClose(node0.position[c], first.x0[c], 0., "standalone node 0 position");
        ok &= ExpectClose(node1.position[c], second.x0[c], 0., "standalone node 1 position");
    }
    ok &= ExpectClose(node0.position[3], 1., 0., "standalone node 0 orientation is identity");

    // AddNode() is legal after the beam has been configured, and still numbers from 0.
    api::InterfaceBuilder late_builder;
    late_builder.Beam(0)
        .SetElementOrder(1)
        .AddRefAxisPoint(0., {0., 0., 0.})
        .AddRefAxisPoint(1., {1., 0., 0.})
        .AddSection(0., ApiMatrix(RotationBeamMass()), ApiMatrix(RotationBeamStiffness()))
        .AddSection(1., ApiMatrix(RotationBeamMass()), ApiMatrix(RotationBeamStiffness()));
    const std::size_t late_id = late_builder.AddNode(first);
    ok &= Expect(late_id == 0, "AddNode after Beam() must still return the first id");
    auto late_beam = late_builder.Build();
    ok &= Expect(late_beam.RootNode() == 1, "beam root must follow the late standalone node");

    // A model may consist of standalone nodes alone: Build() must accept it (the "at least
    // something" check is beams > 0 OR standalone nodes > 0).
    api::InterfaceBuilder solo;
    solo.AddNode(first);
    solo.AddNode(second);
    auto solo_beam = solo.Build();
    ok &= Expect(solo_beam.NumNodes() == 2 && solo_beam.NumBodies() == 0,
                 "standalone-only model must build with two nodes and no bodies");
    ok &= Expect(solo.NodeCount() == 2, "NodeCount on the standalone-only builder");

    if (!ok) Fail("case 4 had failing checks");
    return ok;
}

//------------------------------------------------------------------------------
// Case 5: error contract
//------------------------------------------------------------------------------
template <typename Exception, typename Function>
bool ExpectThrow(Function&& function, const std::string& what) {
    try {
        function();
    } catch (const Exception&) {
        return true;
    } catch (const std::exception& e) {
        Fail(what + " threw the wrong exception type: " + e.what());
        return false;
    }
    Fail(what + " did not throw");
    return false;
}

bool RunErrorContract() {
    std::printf("\ncase 5: error contract\n");
    bool ok = true;

    api::NodeInput node;
    node.x0 = {0., 0., 0., 1., 0., 0., 0.};

    // Mass element naming a node that does not exist.
    api::InterfaceBuilder mass_builder;
    mass_builder.AddNode(node);
    mass_builder.AddNode(node);
    mass_builder.AddMassElement(2, MassElementMatrix());
    ok &= ExpectThrow<std::out_of_range>([&] { (void)mass_builder.Build(); },
                                         "AddMassElement(node out of range) at Build");

    // Spring element naming a node that does not exist.
    api::InterfaceBuilder spring_builder;
    spring_builder.AddNode(node);
    spring_builder.AddNode(node);
    spring_builder.AddSpringElement(0, 2, 10., 1.);
    ok &= ExpectThrow<std::out_of_range>([&] { (void)spring_builder.Build(); },
                                         "AddSpringElement(node out of range) at Build");

    // Spring from a node to itself.
    api::InterfaceBuilder loop_builder;
    loop_builder.AddNode(node);
    loop_builder.AddNode(node);
    loop_builder.AddSpringElement(1, 1, 10., 1.);
    ok &= ExpectThrow<std::invalid_argument>([&] { (void)loop_builder.Build(); },
                                             "AddSpringElement(node, node) at Build");

    // Nothing configured at all.
    api::InterfaceBuilder empty_builder;
    ok &= ExpectThrow<std::runtime_error>([&] { (void)empty_builder.Build(); },
                                          "Build() with no beams and no standalone nodes");

    // SetConstraintControl on the wrong constraint type, and on a constraint id that does not exist.
    api::InterfaceBuilder wrong_type_builder;
    // Reuse a fresh model: Fixed(0) gets id 0, the RotationControl gets id 1.
    wrong_type_builder.Solution().EnableDynamicSolve();
    wrong_type_builder.AddNode(node);
    wrong_type_builder.Beam(0)
        .SetElementOrder(1)
        .AddRefAxisPoint(0., {0., 0., 0.})
        .AddRefAxisPoint(1., {1., 0., 0.})
        .AddSection(0., ApiMatrix(RotationBeamMass()), ApiMatrix(RotationBeamStiffness()))
        .AddSection(1., ApiMatrix(RotationBeamMass()), ApiMatrix(RotationBeamStiffness()));
    auto wrong_type = wrong_type_builder.Build();
    const std::size_t fixed = wrong_type.AddConstraint(api::ConstraintInput::Fixed(0));
    ok &= ExpectThrow<std::out_of_range>(
        [&] { wrong_type.SetConstraintControl(fixed, 0.1); },
        "SetConstraintControl on a Fixed constraint");
    ok &= ExpectThrow<std::out_of_range>(
        [&] { wrong_type.SetConstraintControl(999, 0.1); },
        "SetConstraintControl on an unknown constraint id");

    // A zero axis is NOT rejected by RotationControl (mirror of Model::AddRotationControl; only the
    // revolute joint validates its hinge direction), so adding one must succeed here even though
    // the constraint would produce a NaN if it were ever evaluated.
    api::InterfaceBuilder zero_axis_builder;
    zero_axis_builder.Solution().EnableDynamicSolve();
    zero_axis_builder.AddNode(node);
    zero_axis_builder.Beam(0)
        .SetElementOrder(1)
        .AddRefAxisPoint(0., {0., 0., 0.})
        .AddRefAxisPoint(1., {1., 0., 0.})
        .AddSection(0., ApiMatrix(RotationBeamMass()), ApiMatrix(RotationBeamStiffness()))
        .AddSection(1., ApiMatrix(RotationBeamMass()), ApiMatrix(RotationBeamStiffness()));
    auto zero_axis = zero_axis_builder.Build();
    zero_axis.AddConstraint(api::ConstraintInput::Fixed(0));
    bool added = false;
    try {
        zero_axis.AddConstraint(api::ConstraintInput::RotationControl(0, 1, {0., 0., 0.}));
        added = true;
    } catch (const std::exception&) {
        added = false;
    }
    ok &= Expect(added, "RotationControl must not reject a zero axis (kynema parity)");

    if (!ok) Fail("case 5 had failing checks");
    return ok;
}

}  // namespace

int main() {
    std::printf("api_elements: public api v1.1 acceptance test\n");

    RunInitialConditionModes();
    RunMassSpringStatic();
    RunRotationControl();
    RunNodeNumbering();
    RunErrorContract();

    if (g_failures == 0) {
        std::printf("\napi_elements: all checks passed\n");
        return EXIT_SUCCESS;
    }
    std::printf("\napi_elements: %d check(s) failed\n", g_failures);
    return EXIT_FAILURE;
}
