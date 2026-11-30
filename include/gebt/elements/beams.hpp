#pragma once
// Per-element views and the beam kernels. kynema-fmb counterpart: src/elements/beams/
// (construction) and src/system/beams/ (per-QP evaluation). Here the SoA views become
// plain vectors of fixed-size Eigen types; the math is unchanged.
#include <vector>

#include "gebt/math/types.hpp"
#include "gebt/model/model.hpp"
#include "gebt/state/state.hpp"

namespace gebt::elements {

// Per-element, per-node scratch (all indexed [element][local_node]).
struct BeamElementData {
    int n_nodes{0};
    int n_qps{0};

    std::vector<int> node_state_index;      // global node index per local node
    std::vector<int> node_freedom_table;    // 6 * local node: base global dof
    std::array<double, 6> mu{0., 0., 0., 0., 0., 0.};

    // Gravity vector (m/s^2). Fed from Model::gravity; needed by FG = [m g; eta~ m g]
    // in the per-QP body term. Cannot be folded into State::f without losing the
    // eta~ couple on sections whose centre of mass is offset from the reference line.
    Vec3 gravity = Vec3::Zero();

    // node-level
    std::vector<Vec3> node_x0;
    std::vector<Quat> node_r0;
    std::vector<Vec3> node_u;
    std::vector<Quat> node_r;
    std::vector<Vec6> node_u_dot;
    std::vector<Vec6> node_u_ddot;
    std::vector<Vec6> node_FX;             // reserved, unused (loads go through State::f)

    // quadrature-level
    std::vector<double> qp_weight;
    std::vector<double> qp_jacobian;
    std::vector<Mat6> qp_Mstar;
    std::vector<Mat6> qp_Cstar;
    std::vector<Vec3> qp_x0_prime;         // unit initial tangent

    // shape functions, [local_node][qp]
    std::vector<std::vector<double>> shape_interp;
    std::vector<std::vector<double>> shape_deriv;

    // outputs
    std::vector<Vec6> residual;            // [local_node]
    std::vector<Mat6> system_matrix;       // [(i * n_nodes) + j]
};

struct Beams {
    int n_elems{0};
    std::vector<BeamElementData> elems;

    // Builds element views (nodes, qps, shape functions, jacobians) from the model.
    // Counterpart of kynema-fmb CreateBeams + PopulateElementViews.
    void Build(const Model& model);
};

}  // namespace gebt::elements
