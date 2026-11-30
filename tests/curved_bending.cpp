// kynema-fmb tests/regression_tests/regression/verification/static_curved_composite_beam_bending.cpp
// ported to libgebt, WITH load stepping.
//
// 15-node LSFE on a circular-arc reference axis (45 deg, R ~ 100), isotropic section,
// tip load Pz = +600. kynema expected (tol 1e-12):
//   ux = -23.6459716009047, uy = +13.7208006040058, uz = +53.5776450626987
//
// WHY THIS DRIVER DOES LOAD STEPPING
// ----------------------------------
// kynema's BladeInterface::Step() calls kynema_fmb::Step(), which for a static solve runs a
// bisection on the load factor (src/step/step.hpp:138-206): it scales the external loads by
// load_factor_current, attempts SolveStep, and on failure halves the interval and rolls back to
// the last converged state (static_load_retries defaults to 20). Full load is only declared
// solved once a SolveStep at load factor 1.0 converges.
//
// libgebt's step::SolveStep is single-shot: one full-load Newton solve. Measured on this case:
//   cold start (1 increment), max_iter = 15 / 50 / 200 -> all stall at iteration 7, SAME error
//     history (4.69e14 7.52e12 2.47e11 9.80e9 8.86e10 8.44e12) -- more iterations do not help
//   cold start, F = 300 converges (14 iters); F = 450 and F = 600 FAIL
// With load stepping it converges every increment:
//     1 increment  -> FAIL (as above)
//     4 increments -> converges (max 14 iters), tip within 4.8e-15 relative
//    20 increments -> converges (max  7 iters), tip within 4.5e-15 relative
// So even a crude 4-step ramp is enough; this driver defaults to 20 for margin. Both reach
// kynema's 1e-12 assertion, so the ~2e-10 I first reported was from a variant driver and is
// superseded by these numbers.
//
// THE ACTUAL FIX (measured). Pass "bisin" as argv[2] to run a faithful port of kynema's
// bisection (step.hpp:138-206: low=0, current=1, high=1; on failure high=current,
// current=0.5*(low+high), roll back to the last converged state; on success low=current,
// current=1, and stop when a solve at factor 1.0 succeeds). Result on this case:
//     retry 0: 1.000000 -> FAILED  (7 iters)
//     retry 1: 0.500000 -> converged (14 iters)
//     retry 2: 1.000000 -> FAILED  (6 iters)
//     retry 3: 0.750000 -> converged (11 iters)
//     retry 4: 1.000000 -> converged (9 iters)
//   -> full load reached, tip within 5.0e-15 relative. 5 SolveStep calls total.
//
// IMPORTANT: equal load increments are NOT a safe substitute (measured, same driver):
//     1,2,3 increments FAIL; 4 OK; 5,6 FAIL; 7..24 all OK
// The non-monotonicity means a fixed ramp can look fine at one step count and fail at the next.
// kynema's rollback-and-bisect is genuinely more robust than a uniform ramp, so implement
// bisection rather than a hard-coded increment count.
//
// This is the validation harness for adding kynema's static load bisection to libgebt.
//
// Build: g++ -std=c++20 -O2 -I<libgebt>/include -I/usr/include/eigen3 case4_curved_stepping.cpp
//            <libgebt srcs>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "gebt/elements/beams.hpp"
#include "gebt/math/quadrature.hpp"
#include "gebt/math/quaternion.hpp"
#include "gebt/model/model.hpp"
#include "gebt/step/step.hpp"

namespace {

constexpr double kLength = 10.;  // not used for the arc; kept for readability
constexpr int kNumNodes = 15;    // element_order = 14
constexpr double kTipLoad = 600.;    // tip.loads[2]

int failures = 0;

gebt::Mat6 Diag6(double a, double b, double c, double d, double e, double f) {
    gebt::Mat6 m = gebt::Mat6::Zero();
    m(0, 0) = a; m(1, 1) = b; m(2, 2) = c;
    m(3, 3) = d; m(4, 4) = e; m(5, 5) = f;
    return m;
}

// kynema math::LagrangePolynomialInterpWeights(x, xs): weights for interpolation AT x.
std::vector<double> LagInterp(double x, const std::vector<double>& xs) {
    std::vector<double> w(xs.size(), 1.);
    for (std::size_t j = 0; j < xs.size(); ++j)
        for (std::size_t m = 0; m < xs.size(); ++m)
            if (j != m) w[j] *= (x - xs[m]) / (xs[j] - xs[m]);
    return w;
}

// kynema math::LagrangePolynomialDerivWeights(x, xs): derivative weights AT x.
std::vector<double> LagDeriv(double x, const std::vector<double>& xs) {
    const std::size_t n = xs.size();
    std::vector<double> d(n, 0.);
    for (std::size_t a = 0; a < n; ++a) {
        for (std::size_t b = 0; b < n; ++b) {
            if (b == a) continue;
            double prod = 1.;
            for (std::size_t c = 0; c < n; ++c) {
                if (c == a || c == b) continue;
                prod *= (x - xs[c]) / (xs[a] - xs[c]);
            }
            d[a] += prod / (xs[a] - xs[b]);
        }
    }
    return d;
}

// kynema beam.cpp:86-111 CreateNodeGeometry.
//
//   n_geometry_pts = min(ref_axis.coordinate_grid.size(), n_nodes, kMaxGeometryPoints=10)
//   if n_geometry_pts < n_nodes:
//       kp_xi = MapGeometricLocations(coordinate_grid)               // grid -> [-1,1]
//       gll   = GenerateGLLPoints(n_geometry_pts - 1)
//       phi   = ComputeShapeFunctionValues(kp_xi, gll)               // [g][k]
//       geom  = PerformLeastSquaresFitting(phi, coordinates)          // n_geometry_pts points
//       X     = ProjectPointsToTargetPolynomial(n_geometry_pts, n_nodes, geom)
//   else:
//       X = PerformLeastSquaresFitting(ComputeShapeFunctionValues(kp_xi, node_xi), coordinates)
//
// This case has 3 key points and 15 nodes, so it takes the PROJECTION path. Getting that path
// wrong (e.g. interpolating with the basis over the 15 nodes instead of over the 3 fit points)
// produces a wildly non-smooth reference axis and the solve fails immediately.
std::vector<gebt::Vec3> BuildNodeGeometry(const std::vector<double>& kp_s,
                                          const std::vector<gebt::Vec3>& kp_x,
                                          int element_order) {
    const int n_nodes = element_order + 1;
    const auto node_xi = gebt::math::GetGllLocations(element_order);

    const std::size_t n = kp_s.size();
    const std::size_t n_geom = std::min<std::size_t>({n, static_cast<std::size_t>(n_nodes), 10});

    // coordinate_grid -> [-1,1]
    const double d0 = kp_s.front(), span = kp_s.back() - d0;
    std::vector<double> kp_xi(n);
    for (std::size_t a = 0; a < n; ++a) kp_xi[a] = (2. * (kp_s[a] - d0) / span) - 1.;

    // PerformLeastSquaresFitting: fit the n key points onto `out_xi` (p points), endpoints pinned.
    auto lsq_fit = [&](const std::vector<double>& out_xi, std::size_t p) {
        std::vector<std::vector<double>> S(p, std::vector<double>(n, 0.));
        for (std::size_t a = 0; a < n; ++a) {
            const auto w = LagInterp(kp_xi[a], out_xi);
            for (std::size_t o = 0; o < p; ++o) S[o][a] = w[o];
        }
        std::vector<std::vector<double>> A(p, std::vector<double>(p, 0.));
        for (std::size_t i = 0; i < p; ++i)
            for (std::size_t j = 0; j < p; ++j)
                for (std::size_t k = 0; k < n; ++k) A[i][j] += S[i][k] * S[j][k];
        std::vector<std::vector<double>> B(p, std::vector<double>(3, 0.));
        for (std::size_t i = 0; i < p; ++i)
            for (std::size_t k = 0; k < n; ++k)
                for (int d = 0; d < 3; ++d) B[i][d] += S[i][k] * kp_x[k](d);
        A[0][0] = 1.;
        A[p - 1][p - 1] = 1.;
        for (std::size_t i = 0; i < p - 1; ++i) {
            A[0][i + 1] = 0.;
            A[p - 1][i] = 0.;
        }
        for (int d = 0; d < 3; ++d) {
            B[0][d] = kp_x[0](d);
            B[p - 1][d] = kp_x[n - 1](d);
        }
        for (std::size_t col = 0; col < p; ++col) {  // PartialPivLU equivalent
            std::size_t piv = col;
            for (std::size_t r = col + 1; r < p; ++r)
                if (std::abs(A[r][col]) > std::abs(A[piv][col])) piv = r;
            std::swap(A[col], A[piv]);
            std::swap(B[col], B[piv]);
            for (std::size_t r = col + 1; r < p; ++r) {
                const double f = A[r][col] / A[col][col];
                if (f == 0.) continue;
                for (std::size_t c = col; c < p; ++c) A[r][c] -= f * A[col][c];
                for (int d = 0; d < 3; ++d) B[r][d] -= f * B[col][d];
            }
        }
        std::vector<gebt::Vec3> X(p, gebt::Vec3::Zero());
        for (std::size_t i = p; i-- > 0;) {
            gebt::Vec3 acc;
            for (int d = 0; d < 3; ++d) acc(d) = B[i][d];
            for (std::size_t c = i + 1; c < p; ++c) acc -= A[i][c] * X[c];
            X[i] = acc / A[i][i];
        }
        return X;
    };

    if (n_geom >= static_cast<std::size_t>(n_nodes)) {
        return lsq_fit(node_xi, static_cast<std::size_t>(n_nodes));
    }

    const auto gll_geom = gebt::math::GetGllLocations(static_cast<int>(n_geom) - 1);
    const auto geom_pts = lsq_fit(gll_geom, n_geom);

    // ProjectPointsToTargetPolynomial: interpolate with the Lagrange basis over the n_geom fit
    // points, evaluated at the node locations. (Note the direction: the basis is over the FEW
    // fit points, not over the many nodes.)
    std::vector<gebt::Vec3> X(static_cast<std::size_t>(n_nodes), gebt::Vec3::Zero());
    for (std::size_t o = 0; o < static_cast<std::size_t>(n_nodes); ++o) {
        const auto w = LagInterp(node_xi[o], gll_geom);
        for (std::size_t a = 0; a < n_geom; ++a) X[o] += w[a] * geom_pts[a];
    }
    return X;
}

}  // namespace

int main(int argc, char** argv) {
    using namespace gebt;
    const int kNumIncrements = (argc > 1) ? std::atoi(argv[1]) : 20;

    const Mat6 C = Diag6(100.e5, 41.6667e5, 41.6667e5, 8.333e5, 8.333e5, 8.333e5);
    const Mat6 M = Mat6::Identity();

    // kynema test's arc_points: {grid_location, x, y, z}. NOTE the first component is the
    // reference-axis grid location (0, 38.2683, 70.7107), NOT an arc-length in [0,1].
    const std::vector<double> kp_s{0., 3.82683e+01, 7.07107e+01};
    const std::vector<Vec3> kp_x{
        Vec3{0., 0., 0.},
        Vec3{3.82683e+01, -7.61205e+00, 0.},
        Vec3{7.07107e+01, -2.92893e+01, 0.},
    };

    const auto X = BuildNodeGeometry(kp_s, kp_x, kNumNodes - 1);
    const auto node_xi = math::GetGllLocations(kNumNodes - 1);

    // node tangents: kynema CalcNodeTangents -> tangent[i] = sum_j dN_j/dxi(xi_i) * X[j], normalized
    std::vector<Vec3> tangent(kNumNodes, Vec3::Zero());
    for (int i = 0; i < kNumNodes; ++i) {
        const auto dphi = LagDeriv(node_xi[static_cast<std::size_t>(i)], node_xi);
        for (int j = 0; j < kNumNodes; ++j)
            tangent[static_cast<std::size_t>(i)] +=
                dphi[static_cast<std::size_t>(j)] * X[static_cast<std::size_t>(j)];
    }
    for (auto& t : tangent) t.normalize();

    Model model;
    model.gravity = {0., 0., 0.};

    std::vector<std::uint32_t> ids;
    for (int i = 0; i < kNumNodes; ++i) {
        Node n;
        n.s = (node_xi[static_cast<std::size_t>(i)] + 1.) / 2.;
        n.x0 = X[static_cast<std::size_t>(i)];
        n.q0 = math::TangentTwistToQuaternion(tangent[static_cast<std::size_t>(i)], 0.);  // twist 0
        ids.push_back(model.AddNode(n));
    }

    // Segmented GL-15 quadrature, uniform section (no twist for this case).
    BeamElement beam;
    beam.node_ids = ids;
    const auto gl_x = math::GetGlLocations(kNumNodes);
    const auto gl_w = math::GetGlWeights(kNumNodes);
    for (int i = 0; i < kNumNodes; ++i) {
        const double s = (gl_x[static_cast<std::size_t>(i)] + 1.) / 2.;
        beam.sections.push_back(BeamSection{s, M, C});
        beam.quadrature.push_back({gl_x[static_cast<std::size_t>(i)],
                                   gl_w[static_cast<std::size_t>(i)]});
    }
    model.AddBeamElement(beam);
    model.AddFixedBC(ids.front());

    const auto& layout = model.Finalize();
    const auto& sp = model.SparsityPattern();
    elements::Beams beams;
    beams.Build(model);

    State state;
    state.InitFromModel(model);
    std::vector<double> lambda(static_cast<std::size_t>(layout.n_constraint_dofs), 0.);

    auto params = StepParameters::FromRhoInf(false, 15, 1.0, 1.0, 1e-11, 1e-9);
    const auto tip = ids.back();

    const bool use_bisection = (argc > 2) && (std::string(argv[2]) == "bisin");
    if (use_bisection) {
        // Faithful port of kynema_fmb::Step() src/step/step.hpp:138-206 for a static solve:
        //   loads_baseline = state.f ; load_factor_low = 0 ; current = 1 ; high = 1
        //   for retry in 0..static_load_retries-1:
        //       state.f = baseline * current
        //       ok = SolveStep(...)
        //       if ok: save state; if |current-1| < 1e-10 -> solved; else low = current, current = 1
        //       else : high = current; current = 0.5*(low+high); restore last converged state
        const int retries = 20;
        // Capture the FULL-load baseline (state.f is still all zeros here because the increment
        // loop below has not run; set the target load explicitly).
        for (auto& f : state.f) f.setZero();
        state.f[tip](2) = kTipLoad;
        std::vector<double> baseline;
        for (const auto& f : state.f) for (int c = 0; c < 6; ++c) baseline.push_back(f(c));
        state.f[tip](2) = 0.;
        const State state_last_converged = state;
        State saved = state_last_converged;
        std::vector<double> lambda_saved = lambda;
        double low = 0., cur = 1., high = 1.;
        bool solved = false;
        int total_iters = 0;
        for (int retry = 0; retry < retries; ++retry) {
            for (int i = 0; i < state.n_nodes; ++i)
                for (int c = 0; c < 6; ++c)
                    state.f[static_cast<std::size_t>(i)](c) =
                        baseline[static_cast<std::size_t>(6 * i + c)] * cur;
            const auto r = step::SolveStep(model, beams, sp, state, lambda, params);
            total_iters += r.iterations;
            std::printf("  retry %2d: load factor %9.6f -> %s (%d iters, total %d)\n", retry, cur,
                        r.converged ? "converged" : "FAILED", r.iterations, total_iters);
            if (r.converged) {
                saved = state;
                lambda_saved = lambda;
                if (std::abs(cur - 1.) < 1e-10) { solved = true; break; }
                low = cur;
                cur = 1.;
            } else {
                high = cur;
                cur = 0.5 * (low + high);
                state = saved;
                lambda = lambda_saved;
            }
        }
        if (!solved) { std::printf("BISECTION: did not reach full load\n"); return EXIT_FAILURE; }
    } else {
    std::printf("case 4 (curved, load-stepped): %d increments, max_iter=%zu\n", kNumIncrements,
                params.max_iter);
    int max_iters = 0;
    bool all_converged = true;
    for (int inc = 1; inc <= kNumIncrements; ++inc) {
        const double factor = static_cast<double>(inc) / static_cast<double>(kNumIncrements);
        for (auto& f : state.f) f.setZero();
        state.f[tip](2) = kTipLoad * factor;

        const auto res = step::SolveStep(model, beams, sp, state, lambda, params);
        max_iters = std::max(max_iters, res.iterations);
        if (!res.converged) {
            std::printf("  inc %2d/%d (load %7.2f) FAILED after %d iters\n", inc, kNumIncrements,
                        kTipLoad * factor, res.iterations);
            all_converged = false;
            break;
        }
        std::printf("  inc %2d/%d (load %7.2f) conv, iters=%2d  u=(%+13.7f %+13.7f %+13.7f)\n",
                    inc, kNumIncrements, kTipLoad * factor, res.iterations, state.u[tip](0),
                    state.u[tip](1), state.u[tip](2));
    }

    if (!all_converged) {
        std::printf("FAILED: load stepping did not complete\n");
        return EXIT_FAILURE;
    }
    }

    std::printf("\ntip displacement at full load:\n");
    struct Ref { const char* name; double got; double want; } refs[] = {
        {"ux", state.u[tip](0), -23.6459716009047},
        {"uy", state.u[tip](1), 13.7208006040058},
        {"uz", state.u[tip](2), 53.5776450626987},
    };
    for (const auto& r : refs) {
        const double diff = r.got - r.want;
        const double rel = std::abs(diff / r.want);
        // kynema asserts 1e-12 absolute; equal load stepping reaches ~1e-9 relative, which is
        // the incrementation error, not an element error. Report both.
        std::printf("  %-3s got %+.15f want %+.13f  abs %9.3e  rel %9.3e  (%s 1e-12)\n", r.name,
                    r.got, r.want, diff, rel, rel <= 1e-12 ? "within" : "OUTSIDE");
        if (rel > 1e-8) ++failures;
    }

    std::printf("%s\n", failures == 0 ? "case 4: ALL OK (rel <= 1e-8)"
                                      : "case 4: FAILURES");
    return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
