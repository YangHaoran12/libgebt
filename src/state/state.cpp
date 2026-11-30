// State container: allocation + initialization.
// kynema-fmb counterpart: src/state/state.hpp:40-67 (State constructor) together with
// src/model/copy_nodes_to_state.hpp:26-59 (the deep_copies that pin the initial state).
//
// Storage convention (do not change): a node's 7-component state row is stored here as a
// (Vec3, Quat) pair, exactly like kynema's double[7] rows:
//   u  <-> q(0:3)   displacement             (dofs 0..2)
//   r  <-> q(3:7)   relative rotation        (dofs 3..5), unit quaternion, w first
//   x  <-> state.x  current global position  = x0 + u
//   q_total <-> state.x(3:7)                 = r (x) q0
#include "gebt/state/state.hpp"

#include <cstddef>

#include "gebt/math/quaternion.hpp"

namespace gebt {

namespace {
// kynema initializes the rotation part of q and q_prev to identity (state.hpp:64-66).
const Quat kIdentityQuat = [] {
    Quat q;
    q << 1., 0., 0., 0.;
    return q;
}();
}  // namespace

void State::Resize(int n) {
    n_nodes = n;
    const auto size = static_cast<std::size_t>(n > 0 ? n : 0);

    // Reference configuration. The caller (step/model driver) overwrites these with the
    // model's node x0/q0; Resize() only guarantees they are finite and unit.
    x0.assign(size, Vec3::Zero());
    q0.assign(size, kIdentityQuat);

    // Relative configuration: zero displacement, identity relative rotation.
    u.assign(size, Vec3::Zero());
    r.assign(size, kIdentityQuat);
    u_prev.assign(size, Vec3::Zero());
    r_prev.assign(size, kIdentityQuat);

    // Velocity-level state.
    q_delta.assign(size, Vec6::Zero());
    v.assign(size, Vec6::Zero());
    vd.assign(size, Vec6::Zero());
    a.assign(size, Vec6::Zero());
    f.assign(size, Vec6::Zero());

    tangent.assign(size, Mat6::Zero());

    // Absolute configuration, consistent with UpdateGlobalPosition at t = 0.
    x.assign(size, Vec3::Zero());
    q_total.assign(size, kIdentityQuat);
    for (std::size_t i = 0; i < size; ++i) {
        x[i] = x0[i] + u[i];
        q_total[i] = math::QuaternionCompose(r[i], q0[i]);
    }
}

void State::ZeroForces() {
    for (auto& f_i : f) {
        f_i.setZero();
    }
}


// kynema-fmb model/copy_nodes_to_state.hpp:14-60.
void State::InitFromModel(const Model& model) {
    const auto& nodes = model.GetNodes();
    Resize(static_cast<int>(nodes.size()));
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        const auto& n = nodes[i];
        x0[i] = n.x0;
        q0[i] = math::NormalizeQuaternion(n.q0);
        u[i] = n.u0;
        r[i] = math::NormalizeQuaternion(n.qu0);
        u_prev[i] = u[i];
        r_prev[i] = r[i];
        v[i] = n.v0;
        vd[i] = n.vd0;
        a[i] = n.vd0;      // algorithmic acceleration starts at the physical one
        f[i] = Vec6::Zero();
        q_delta[i] = Vec6::Zero();
        tangent[i] = Mat6::Identity();
        x[i] = x0[i] + u[i];
        q_total[i] = math::QuaternionCompose(r[i], q0[i]);
    }
}

}  // namespace gebt
