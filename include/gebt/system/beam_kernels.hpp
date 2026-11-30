#pragma once
// Per-quadrature-point evaluation and element integration.
// kynema-fmb counterpart: src/system/beams/*.hpp (32 files) + src/system/masses/* helpers.
//
// CONVENTIONS PINNED HERE (do not change without changing the report):
//  * section 6-vector order: [axial, shear1, shear2, bend1, bend2, torsion]
//  * strain uses the RELATIVE rotation r for eps/kappa, the TOTAL rotation r(x)r0 only
//    to conjugate the material-frame section matrices.
//  * strain is eps = x0' + u' - R(r) x0'  (not with R^r), guaranteeing zero strain at
//    every xi in the reference configuration; kappa = 2 E(r) r'.
#include "gebt/elements/beams.hpp"
#include "gebt/state/integrator.hpp"

namespace gebt::system {

using gebt::elements::BeamElementData;

// One quadrature point, all fields needed by the residual and the Jacobians.
struct QpValues {
    Vec6 strain = Vec6::Zero();
    Vec6 strain_dot = Vec6::Zero();

    Mat6 C = Mat6::Zero();   // stiffness in inertial frame
    Mat6 M = Mat6::Zero();   // mass in inertial frame
    Mat6 D = Mat6::Zero();   // damping in inertial frame

    Vec6 FC = Vec6::Zero();  // C * [eps; kappa]
    Vec6 FD = Vec6::Zero();  // geometric moment-arm term
    Vec6 FD1 = Vec6::Zero();
    Vec6 FD2 = Vec6::Zero();
    Vec6 FI = Vec6::Zero();  // inertial force
    Vec6 FG = Vec6::Zero();  // gravity force
};

// Interpolate node state to one qp, build strain and the inertia/elastic/damping terms.
// beta', gamma' are only needed by the Jacobian path; pass 0 for residual-only evaluation.
QpValues EvaluateQp(const BeamElementData& e, const State& s, int qp);

// Element residual: sum over qps with the two coefficient families documented in the
// report (S3.5): w*phi' multiplies the section resultants, w*J*phi the body terms.
void IntegrateResidual(const BeamElementData& e, const State& s, std::vector<Vec6>& out);

// Element tangent: M_e, G_e, K_e blocks, each [(i*n+j)] of 6x6 matrices, with the
// stiffness block already post-multiplied by T^T of the column node when
// params.include_tangent. These are the exact Newton Jacobians of IntegrateResidual.
struct ElementTangentBlocks {
    std::vector<Mat6> mass;       // beta' * M_ij
    std::vector<Mat6> damping;    // gamma' * G_ij
    std::vector<Mat6> stiffness;  // K_ij * T_j^T
};

void IntegrateTangent(const BeamElementData& e, const State& s, const StepParameters& params,
                      ElementTangentBlocks& out);

}  // namespace gebt::system
