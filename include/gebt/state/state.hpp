#pragma once
// Simulation state: one row per node. Layout mirrors kynema-fmb src/state/state.hpp:29-38
// so the integrator port is a line-by-line comparison.
//
//   x0, x, q, q_prev : [n][7]  position + unit quaternion (w,x,y,z)
//   q_delta, v, vd, a, f : [n][6]
//   tangent : [n][6][6]  STORED TRANSPOSED (T^T), see note below.
//
// NOTE (verified, kynema-fmb system/calculate_tangent_operator.hpp:65): the kernel writes
// T_gbl via CopyMatrixTranspose, so `tangent` holds T^T, not T.
#include <vector>

#include "gebt/math/types.hpp"
#include "gebt/model/model.hpp"

namespace gebt {

struct State {
    int n_nodes{0};
    std::size_t time_step{0};

    // 7-component rows are stored as (Vec3 position, Quat rotation) pairs.
    std::vector<Vec3> x0;      // reference position
    std::vector<Quat> q0;      // reference orientation
    std::vector<Vec3> u;       // displacement            (dof 0..2 of q)
    std::vector<Quat> r;       // rotational displacement (dof 3..5 of q), unit
    std::vector<Vec3> u_prev;
    std::vector<Quat> r_prev;

    std::vector<Vec6> q_delta;  // velocity-scaled step increment (disp = h * q_delta)
    std::vector<Vec6> v;        // velocity     [u_dot, omega]
    std::vector<Vec6> vd;       // acceleration [u_ddot, omega_dot]
    std::vector<Vec6> a;        // algorithmic acceleration
    std::vector<Vec6> f;        // external nodal force/moment

    std::vector<Mat6> tangent;  // T^T per node

    std::vector<Vec3> x;        // current global position  = x0 + u
    std::vector<Quat> q_total;  // total orientation        = r (x) q0

    explicit State(int n = 0) { Resize(n); }
    void Resize(int n);
    void ZeroForces();

    // Initialises reference pose and initial kinematic state from the model.
    // Counterpart of kynema-fmb model/copy_nodes_to_state.hpp. Call once after
    // Model::Finalize() and before the first step; without it x0/q0 stay zero/identity
    // and x = x0 + u, q_total = r (x) q0 are wrong.
    void InitFromModel(const Model& model);
};

}  // namespace gebt
