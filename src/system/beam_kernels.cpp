// Per-quadrature-point evaluation, element residual and element tangent.
//
// kynema-fmb counterpart (all of src/system/beams/*.hpp + src/system/masses/* helpers):
//
//   kynema-fmb file                                    -> what it becomes here
//   ----------------------------------------------------|--------------------------------
//   interpolate_to_quadrature_point_for_{stiffness,      QpCore (one pass; the three
//     inertia,damping}.hpp:25-41                         kynema functors overlap)
//   masses/rotate_section_matrix.hpp:17-51              RotateSectionMatrix()
//   calculate_strain.hpp:17-47                          strain block of FillCore()
//   calculate_strain_dot.hpp:17-47                      strain_dot block of FillCore()
//   calculate_force_{FC,FD,FD1,FD2}.hpp                 forces block of FillCore()
//   masses/calculate_mass_matrix_components.hpp         eta / rho in FillCore()
//   masses/calculate_{inertial,gravity}_force.hpp       FI / FG in FillCore()
//   integrate_residual_vector.hpp:34-53                 IntegrateResidual()
//   integrate_stiffness_matrix.hpp:67-101               IntegrateTangent() (stiffness)
//   integrate_inertia_matrix.hpp:64-93                  IntegrateTangent() (mass/damping)
//   calculate_system_matrix.hpp:27-62                   T^T post-multiplication, in
//                                                       IntegrateTangent()
//
// Keep the kynema residual and differentiate its discrete quadrature interpolation.
//
// Two rotations, deliberately kept apart (report S3.2.1 / S3.2.3, pitfall 2):
//   * the RELATIVE rotation r defines strain:  eps = x0' + u' - R(r) x0',  kappa = 2 E(r) r'
//   * the TOTAL rotation xr = r (x) r0 only conjugates the material-frame section matrices:
//     C = R(xr) C* R(xr)^T (likewise M and D).
// Unifying them is wrong.
#include "gebt/system/beam_kernels.hpp"

#include <cmath>
#include <vector>

#include "gebt/math/quaternion.hpp"

namespace gebt::system {
namespace {

// ---------------------------------------------------------------------------------------
// Small helpers
// ---------------------------------------------------------------------------------------

// Unit-norm interpolation of a quaternion, exactly as kynema's three
// interpolate_to_quadrature_point_for_*.hpp do it: divide the raw sum by its norm (this is
// linear blend + normalize, NOT slerp). The zero guard mirrors kynema's identity fallback
// in elements/beams/interpolation_operations.hpp:54-57 (InterpQuaternion, defined at 43-64;
// the interpolate_QP_rotation.hpp functor only forwards to it). Note this deliberately does
// NOT use math::NormalizeQuaternion, which short-circuits when |len^2 - 1| < 1e-16;
// dividing unconditionally is what reproduces kynema bit-for-bit.
Quat NormalizeInterpolated(const Quat& q, double length) {
    if (length <= 0.0) return Quat{1., 0., 0., 0.};
    return Quat(q / length);
}

// C = R(xr) Cstar R(xr)^T with the six-by-six frame rotation R6 = blkdiag(R3, R3).
// kynema (masses/rotate_section_matrix.hpp:47-50) applies the four 3x3 Gemms
// (RR0*top, RR0*bottom, left*RR0^T, right*RR0^T), which is the same product.
Mat6 RotateSectionMatrix(const Quat& xr, const Mat6& Cstar) {
    const Mat3 R3 = math::QuaternionToRotationMatrix(xr);
    Mat6 R6 = Mat6::Zero();
    R6.block<3, 3>(0, 0) = R3;
    R6.block<3, 3>(3, 3) = R3;
    return R6 * Cstar * R6.transpose();
}

bool IsDampingActive(const std::array<double, 6>& mu) {
    // calculate_quadrature_point_damping_values.hpp:69-83 — the whole damping branch is
    // skipped when every mu is zero, which is the common case (report S4.8 pitfall 9).
    for (const double m : mu) {
        if (m != 0.0) return true;
    }
    return false;
}

// ---------------------------------------------------------------------------------------
// One quadrature point, all intermediates.
// ---------------------------------------------------------------------------------------

// A superset of QpValues with the intermediates used to differentiate the residual.
struct QpCore {
    QpValues v;  // the public per-qp payload

    // geometry of the reference line at this qp
    Vec3 x0_prime = Vec3::Zero();  // UNIT reference tangent (Beams::Build guarantees this)

    // interpolated configuration
    Vec3 u_prime = Vec3::Zero();
    Quat r = Quat{1., 0., 0., 0.};   // normalized relative rotation
    double r_norm = 0.;              // norm before normalization
    Quat r_prime = Quat::Zero();     // RAW interpolant derivative: not renormalized
                                     // (calculate_strain.hpp:34-39; report S3.2.2 note)

    // interpolated velocity / acceleration (independent nodal dofs, not time derivatives
    // of the interpolated configuration — report S3.3)
    Vec3 u_dot_prime = Vec3::Zero();
    Vec3 omega = Vec3::Zero();
    Vec3 omega_prime = Vec3::Zero();
    Vec3 u_ddot = Vec3::Zero();
    Vec3 omega_dot = Vec3::Zero();

    // rigid-section inertia of the rotated mass matrix
    double mass = 0.;
    Vec3 eta = Vec3::Zero();
    Mat3 rho = Mat3::Zero();

    // tangent intermediates, shared by several 6x6 blocks
    Vec3 r_xr_prime = Vec3::Zero();  // R(r) x0'
    Mat3 x0pupSS = Mat3::Zero();     // tilde(x0' + u')
    Mat3 omega_tilde = Mat3::Zero();
};

// Interpolate the nodal state to `qp` and evaluate the strain, the section forces and the
// inertia terms. This is the union of
//   interpolate_to_quadrature_point_for_{stiffness,inertia,damping}.hpp,
//   calculate_strain.hpp, calculate_strain_dot.hpp,
//   calculate_temporary_variables.hpp, calculate_force_{FC,FD,FD1,FD2}.hpp,
//   masses/calculate_{inertial_force,gravity_force,mass_matrix_components}.hpp.
Vec3 MassFirstMoment(const Mat6& mass) {
    return Vec3{mass(5, 1), -mass(5, 0), mass(4, 0)};
}

void FillCore(const BeamElementData& e, const State& s, int qp, QpCore& core) {
    const double jacobian = e.qp_jacobian[static_cast<std::size_t>(qp)];
    const bool damping = IsDampingActive(e.mu);

    // ---- interpolation to the quadrature point -----------------------------------------
    // r uses phi and is normalized after interpolation. u' and raw r' use dphi/J.
    Quat r_sum = Quat::Zero();
    Quat r0_sum = Quat::Zero();
    for (int i = 0; i < e.n_nodes; ++i) {
        const auto inode = static_cast<std::size_t>(i);
        const double phi = e.shape_interp[inode][static_cast<std::size_t>(qp)];
        const double dphiJ = e.shape_deriv[inode][static_cast<std::size_t>(qp)] / jacobian;
        const int idx = e.node_state_index[inode];

        // Per-iteration kinematic state comes from State (kynema UpdateNodeStateElement,
        // update_node_state.hpp:25-35); the element's node_u/node_u_dot/node_u_ddot hold
        // only the model-time initial values.
        const Vec3& node_u = s.u[static_cast<std::size_t>(idx)];
        const Quat& node_r = s.r[static_cast<std::size_t>(idx)];
        const Vec6& node_v = s.v[static_cast<std::size_t>(idx)];
        const Vec6& node_vd = s.vd[static_cast<std::size_t>(idx)];

        core.u_prime += dphiJ * node_u;
        r_sum += phi * node_r;
        core.r_prime += dphiJ * node_r;
        r0_sum += phi * e.node_r0[inode];

        core.omega += phi * node_v.tail<3>();
        core.u_dot_prime += dphiJ * node_v.head<3>();
        core.omega_prime += dphiJ * node_v.tail<3>();
        core.u_ddot += phi * node_vd.head<3>();
        core.omega_dot += phi * node_vd.tail<3>();
    }
    core.r_norm = r_sum.norm();
    core.r = NormalizeInterpolated(r_sum, core.r_norm);
    // xr = r (x) r0, i.e. R(xr) = R(r) R(r0) = the total section rotation R^c = R R^r.
    const Quat xr = math::QuaternionCompose(core.r, NormalizeInterpolated(r0_sum, r0_sum.norm()));

    core.x0_prime = e.qp_x0_prime[static_cast<std::size_t>(qp)];

    // ---- section matrices in the inertial frame ----------------------------------------
    // Conjugated by the TOTAL rotation xr (report S3.2.3, pitfall 2).
    auto& q = core.v;
    q.C = RotateSectionMatrix(xr, e.qp_Cstar[static_cast<std::size_t>(qp)]);
    q.M = RotateSectionMatrix(xr, e.qp_Mstar[static_cast<std::size_t>(qp)]);
    if (damping) {
        // Dstar = diag(mu) Cstar in the material frame
        // (calculate_quadrature_point_damping_values.hpp:159-164), then rotated.
        Mat6 Dstar = Mat6::Zero();
        for (int i = 0; i < 6; ++i) {
            for (int j = 0; j < 6; ++j) {
                Dstar(i, j) = e.mu[static_cast<std::size_t>(i)] *
                              e.qp_Cstar[static_cast<std::size_t>(qp)](i, j);
            }
        }
        q.D = RotateSectionMatrix(xr, Dstar);
    } else {
        q.D.setZero();
    }

    // ---- strain (relative rotation r; report S3.2.1 / S3.2.2) --------------------------
    // eps = x0' + u' - R(r) x0'. Using R(r) x0' rather than R^r i1 makes this exactly zero
    // at every xi in the reference configuration, including between nodes.
    core.r_xr_prime = math::RotateVectorByQuaternion(core.r, core.x0_prime);
    q.strain.head<3>() = core.x0_prime + core.u_prime - core.r_xr_prime;
    // kappa = 2 E(r) r'
    const Mat34 E = math::QuaternionDerivative(core.r);
    q.strain.tail<3>() = 2.0 * (E * core.r_prime);

    // ---- strain rate (calculate_strain_dot.hpp:39-47) ---------------------------------
    // eps_dot = u_dot' - omega~ (R(r) x0');  kappa_dot = omega' + omega~ kappa
    core.omega_tilde = tilde(core.omega);
    q.strain_dot.head<3>() = core.u_dot_prime - core.omega_tilde * core.r_xr_prime;
    q.strain_dot.tail<3>() = core.omega_prime + core.omega_tilde * q.strain.tail<3>();

    // ---- elastic sectional force and moment -------------------------------------------
    q.FC = q.C * q.strain;

    // ---- geometric moment arm: FD(3:6) = (x0'+u')^T FC(0:3) ---------------------------
    core.x0pupSS = tilde(core.x0_prime + core.u_prime);
    q.FD.setZero();
    q.FD.tail<3>() = core.x0pupSS.transpose() * q.FC.head<3>();

    // ---- damping forces (only when mu != 0) -------------------------------------------
    if (damping) {
        q.FD1 = q.D * q.strain_dot;
        // FD2(3:6) = tilde(x0'+u')^T (D11 eps_dot + D12 kappa_dot)
        q.FD2.setZero();
        q.FD2.tail<3>() = core.x0pupSS.transpose() * q.FD1.head<3>();
    } else {
        q.FD1.setZero();
        q.FD2.setZero();
    }

    // ---- rigid-section inertia parameters (masses/calculate_mass_matrix_components.hpp)
    // m = Muu(0,0); eta = (Muu(5,1), -Muu(5,0), Muu(4,0))/m; rho = Muu(3:6,3:6)
    core.mass = q.M(0, 0);
    // Guard the singularity: an element whose section mass per unit length is zero (an
    // invalid input, but reachable from a half-filled M*) would otherwise turn eta into
    // NaN and poison the whole residual. Treat it as a centred section instead.
    const Vec3 first_moment = MassFirstMoment(q.M);
    core.eta = Vec3::Zero();
    if (std::abs(core.mass) > 1e-12) core.eta = first_moment / core.mass;
    core.rho = q.M.block<3, 3>(3, 3);
    const Mat3 eta_tilde = tilde(core.eta);

    // ---- inertial force (masses/calculate_inertial_force.hpp:37-52) -------------------
    // FI(0:3) = m u_ddot + m (omega~ omega~ + omega_dot~) eta
    // FI(3:6) = m eta~ u_ddot + rho omega_dot + omega~ rho omega
    const Mat3 omega_dot_tilde = tilde(core.omega_dot);
    q.FI.head<3>() =
        core.mass * (core.omega_tilde * core.omega_tilde + omega_dot_tilde) * core.eta +
        core.mass * core.u_ddot;
    q.FI.tail<3>() = eta_tilde * (core.mass * core.u_ddot) + core.rho * core.omega_dot +
                     (core.omega_tilde * core.rho) * core.omega;

    // ---- gravity force (masses/calculate_gravity_force.hpp:25-26) ---------------------
    // FG(0:3) = m g, FG(3:6) = eta~ FG(0:3). The couple eta~ (m g) is why gravity must be
    // evaluated here and cannot be folded into State::f as a nodal load.
    q.FG.setZero();
    q.FG.head<3>() = core.mass * e.gravity;
    q.FG.tail<3>() = eta_tilde * q.FG.head<3>();
}

struct QpDerivative {
    Mat6 resultants = Mat6::Zero();  // sectional force and moment
    Mat6 body = Mat6::Zero();        // geometric moment, inertia and gravity
};

QpDerivative DifferentiateConfiguration(const QpCore& core, const Quat& node_r, double phi,
                                        double dphi, const Vec3& gravity, bool damping) {
    const auto& q = core.v;
    const auto& arm = core.x0pupSS;
    QpDerivative out;

    out.resultants.leftCols<3>() = dphi * q.C.leftCols<3>();
    out.body.block<3, 3>(3, 0) =
        dphi * (tilde((q.FC + q.FD1).head<3>()) + arm.transpose() * q.C.block<3, 3>(0, 0));

    // Map each nodal spatial rotation through the normalized quaternion blend.
    // When the raw blend is zero the residual uses the identity fallback, which
    // has no unique derivative. Hold that rotation fixed in the linearization.
    const auto E = math::QuaternionDerivative(core.r);
    const Eigen::Matrix<double, 4, 3> dq = .5 * math::QuaternionDerivative(node_r).transpose();
    Eigen::Matrix<double, 4, 3> dr = Eigen::Matrix<double, 4, 3>::Zero();
    if (core.r_norm > 0.) {
        dr = (phi / core.r_norm) * (dq - core.r * (core.r.transpose() * dq));
    }
    const Mat3 angle = 2. * (E * dr);
    // kappa = 2 E(r) r', where E(dr) r' = -E(r') dr.
    const Mat3 curvature = 2. * (dphi * E * dq - math::QuaternionDerivative(core.r_prime) * dr);
    const Mat3 omega_acceleration =
        core.omega_tilde * core.omega_tilde + tilde(core.omega_dot);
    const Vec3 acceleration = core.u_ddot - gravity;

    for (int col = 0; col < 3; ++col) {
        const Mat3 skew_angle = tilde(angle.col(col));
        Mat6 rotation = Mat6::Zero();
        rotation.block<3, 3>(0, 0) = skew_angle;
        rotation.block<3, 3>(3, 3) = skew_angle;

        Vec6 strain;
        strain << tilde(core.r_xr_prime) * angle.col(col), curvature.col(col);
        // d(C strain) = [rotation, C] strain + C d(strain).
        Vec6 force = rotation * q.FC + q.C * (strain - rotation * q.strain);
        if (damping) {
            Vec6 strain_rate;
            strain_rate << core.omega_tilde * strain.head<3>(), core.omega_tilde * strain.tail<3>();
            force += rotation * q.FD1 + q.D * (strain_rate - rotation * q.strain_dot);
        }
        out.resultants.col(col + 3) = force;

        // Differentiate the rotated mass components used by FI - FG, including
        // the eccentric gravity couple. Match the zero-mass guard in the residual.
        const Mat6 mass = rotation * q.M - q.M * rotation;
        const double dm = mass(0, 0);
        const Vec3 first_moment =
            std::abs(core.mass) > 1e-12 ? MassFirstMoment(mass) : Vec3::Zero();
        const Mat3 rho = mass.block<3, 3>(3, 3);
        out.body.col(col + 3) <<
            omega_acceleration * first_moment + dm * acceleration,
            arm.transpose() * force.head<3>() + tilde(first_moment) * acceleration +
                rho * core.omega_dot + core.omega_tilde * rho * core.omega;
    }
    return out;
}

}  // namespace

// ---------------------------------------------------------------------------------------
// Public: per-qp values
// ---------------------------------------------------------------------------------------

QpValues EvaluateQp(const BeamElementData& e, const State& s, int qp) {
    QpCore core;
    FillCore(e, s, qp, core);
    return core.v;
}

// ---------------------------------------------------------------------------------------
// Public: element residual (report S3.5.4, integrate_residual_vector.hpp:34-53)
// ---------------------------------------------------------------------------------------

void IntegrateResidual(const BeamElementData& e, const State& s, std::vector<Vec6>& out) {
    out.assign(static_cast<std::size_t>(e.n_nodes), Vec6::Zero());
    if (e.n_nodes <= 0 || e.n_qps <= 0) return;

    // Evaluate each qp once, then accumulate into every node: the element loop in kynema
    // is node-outer/qp-inner, but the qp payload is node-independent, so hoisting it is
    // the same arithmetic with n_nodes times less work.
    std::vector<QpCore> cores(static_cast<std::size_t>(e.n_qps));
    for (int k = 0; k < e.n_qps; ++k) FillCore(e, s, k, cores[static_cast<std::size_t>(k)]);

    for (int i = 0; i < e.n_nodes; ++i) {
        const auto inode = static_cast<std::size_t>(i);
        Vec6 node_residual = Vec6::Zero();
        for (int k = 0; k < e.n_qps; ++k) {
            const auto qp = static_cast<std::size_t>(k);
            const QpCore& core = cores[qp];
            const QpValues& q = core.v;
            const double weight = e.qp_weight[qp];
            // The two coefficient families of report S3.5.4: the section resultants are
            // traction-like (w dN/dxi, no J — the J of ds = J dxi cancels against the
            // dN/ds = (dN/dxi)/J of the integration by parts), the body terms are per unit
            // length (w J N).
            const double coeff_c = weight * e.shape_deriv[inode][qp];
            const double coeff_dig = weight * e.qp_jacobian[qp] * e.shape_interp[inode][qp];
            node_residual += coeff_c * (q.FC + q.FD1) +
                             coeff_dig * (q.FD + q.FD2 + q.FI - q.FG);
        }
        // kynema additionally subtracts node_FX here; that slot is never written anywhere
        // in kynema (report S4.8 pitfall 5) and external loads travel through State::f in
        // the assembler, so it is omitted rather than ported as a dead zero.
        out[inode] = node_residual;
    }
}

// ---------------------------------------------------------------------------------------
// Public: element tangent (report S4.2, integrate_*_matrix.hpp + calculate_system_matrix)
// ---------------------------------------------------------------------------------------

void IntegrateTangent(const BeamElementData& e, const State& s, const StepParameters& params,
                      ElementTangentBlocks& out) {
    const auto n = static_cast<std::size_t>(e.n_nodes);
    const auto n_blocks = n * n;
    out.mass.assign(n_blocks, Mat6::Zero());
    out.damping.assign(n_blocks, Mat6::Zero());
    out.stiffness.assign(n_blocks, Mat6::Zero());
    if (e.n_nodes <= 0 || e.n_qps <= 0) return;

    const bool damping_active = IsDampingActive(e.mu);
    // calculate_system_matrix.hpp:53-59: the inertia blocks are always written; the
    // stiffness block is added only when include_stiffness, and is post-multiplied by the
    // column node's tangent operator only when include_tangent.
    const bool want_stiffness = params.include_stiffness;
    const double beta_prime = params.beta_prime;
    const double gamma_prime = params.gamma_prime;

    for (int k = 0; k < e.n_qps; ++k) {
        const auto qp = static_cast<std::size_t>(k);
        QpCore core;
        FillCore(e, s, k, core);

        const auto& q = core.v;
        const double weight = e.qp_weight[qp];
        const double jacobian = e.qp_jacobian[qp];

        // Velocity derivatives have an ordinary shape-function interpolation.
        // The body-velocity block also contains gyroscopic inertia.
        Mat6 velocity_resultants = Mat6::Zero();
        Mat6 velocity_body = Mat6::Zero();
        Mat6 velocity_gradient_body = Mat6::Zero();
        if (gamma_prime != 0.) {
            const Vec3 first_moment = core.mass * core.eta;
            velocity_body.block<3, 3>(0, 3) =
                -tilde(core.omega_tilde * first_moment) - core.omega_tilde * tilde(first_moment);
            velocity_body.block<3, 3>(3, 3) =
                core.omega_tilde * core.rho - tilde(core.rho * core.omega);

            if (damping_active) {
                velocity_resultants.rightCols<3>() =
                    q.D.leftCols<3>() * tilde(core.r_xr_prime) -
                    q.D.rightCols<3>() * tilde(q.strain.tail<3>());
                velocity_body.bottomRows<3>() +=
                    core.x0pupSS.transpose() * velocity_resultants.topRows<3>();
                velocity_gradient_body.bottomRows<3>() = core.x0pupSS.transpose() * q.D.topRows<3>();
            }
        }

        for (std::size_t j = 0; j < n; ++j) {
            const auto col_node = static_cast<std::size_t>(e.node_state_index[j]);
            const double phi_j = e.shape_interp[j][qp];
            const double dphi_j = e.shape_deriv[j][qp] / jacobian;
            QpDerivative configuration;
            if (want_stiffness) {
                configuration = DifferentiateConfiguration(
                    core, s.r[col_node], phi_j, dphi_j, e.gravity, damping_active);
                // State stores the left Jacobian of the exponential increment.
                if (params.include_tangent) {
                    configuration.resultants *= s.tangent[col_node];
                    configuration.body *= s.tangent[col_node];
                }
            }
            for (std::size_t i = 0; i < n; ++i) {
                const double resultants_weight = weight * e.shape_deriv[i][qp];
                const double body_weight = weight * jacobian * e.shape_interp[i][qp];
                const auto ij = i * n + j;

                out.mass[ij] += (beta_prime * body_weight * phi_j) * q.M;
                if (gamma_prime != 0.) {
                    out.damping[ij] += gamma_prime * (
                        resultants_weight * (dphi_j * q.D + phi_j * velocity_resultants) +
                        body_weight * (dphi_j * velocity_gradient_body + phi_j * velocity_body));
                }
                if (want_stiffness) {
                    out.stiffness[ij] += resultants_weight * configuration.resultants +
                                         body_weight * configuration.body;
                }
            }
        }
    }
}

}  // namespace gebt::system
