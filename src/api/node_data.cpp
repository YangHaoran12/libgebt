// api::NodeData -- the exchange struct between a caller and the solver.
//
// kynema-fmb counterpart: src/interfaces/node_data.cpp (GetMotion/SetLoads/ClearLoads). The only
// difference is the state container it binds to: kynema copies in and out of a HostState mirror
// of the device state, libgebt reads/writes the host-side gebt::State directly (there is no
// device). See include/gebt/api/node_data.hpp for why HostState is deliberately absent.
#include <cstddef>
#include <stdexcept>
#include <string>

#include "gebt/api/node_data.hpp"
#include "gebt/state/state.hpp"

namespace gebt::api {

namespace {

void RequireNode(const State& state, std::size_t node) {
    if (node >= static_cast<std::size_t>(state.n_nodes)) {
        throw std::out_of_range(
            "NodeData: node " + std::to_string(node) + " is out of range (state has " +
            std::to_string(state.n_nodes) + " nodes)");
    }
}

}  // namespace

void NodeData::ClearLoads() { loads = {0., 0., 0., 0., 0., 0.}; }

// kynema node_data.cpp:13-22, with state.x + state.q_total standing in for the HostState x row and
// state.u/state.r for its q row (state/state.hpp:22-28 documents the correspondence).
void NodeData::GetMotion(const State& state) {
    RequireNode(state, id);
    const auto row = static_cast<std::size_t>(id);

    // position = [x, y, z, qw, qx, qy, qz] with q_total = r (x) q0.
    for (std::size_t c = 0; c < 3; ++c) position[c] = state.x[row](static_cast<Eigen::Index>(c));
    for (std::size_t c = 0; c < 4; ++c) position[3 + c] = state.q_total[row](static_cast<Eigen::Index>(c));

    // displacement = the state row q = [u (relative translation), r (relative rotation)].
    for (std::size_t c = 0; c < 3; ++c) displacement[c] = state.u[row](static_cast<Eigen::Index>(c));
    for (std::size_t c = 0; c < 4; ++c) displacement[3 + c] = state.r[row](static_cast<Eigen::Index>(c));

    for (std::size_t c = 0; c < 6; ++c) {
        velocity[c] = state.v[row](static_cast<Eigen::Index>(c));
        acceleration[c] = state.vd[row](static_cast<Eigen::Index>(c));
    }
}

// kynema node_data.cpp:24-29: ASSIGNS the row (the accumulate variant is
// BeamInterface::AddNodeLoad). The load is global-frame; the residual is R_internal - f, so a
// positive component pulls the node towards +component.
void NodeData::SetLoads(State& state) const {
    RequireNode(state, id);
    const auto row = static_cast<std::size_t>(id);
    for (std::size_t c = 0; c < 6; ++c) state.f[row](static_cast<Eigen::Index>(c)) = loads[c];
}

}  // namespace gebt::api
