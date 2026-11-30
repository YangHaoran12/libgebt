#pragma once
// NodeData: the exchange struct a caller uses to feed loads in and read motion back out.
//
// kynema-fmb counterpart: src/interfaces/node_data.hpp:16-52. Field-for-field identical:
//   id, position[7], displacement[7], velocity[6], acceleration[6], loads[6]
// so `nodes[i].loads[4] = -moment;` -- the idiom kynema's own rollup verification uses
// (kynema tests/.../verification/static_isotropic_beam_rollup.cpp, "tip_node.loads[4]") -- reads
// the same way here. This matters: it is the single most-used line in the six libgebt cases.
//
// DELIBERATE DIFFERENCE -- no HostState, no Kokkos.
// kynema needs HostState (host_state.hpp:21-62) as a host mirror of a device State, so NodeData
// can copy in/out of it. libgebt has no device: gebt::State is already a host-side container of
// std::vector (state/state.hpp:18-50). Adding a HostState wrapper would be a copy of a copy. So
// NodeData binds directly to gebt::State, and HostState is dropped. The *semantics* of
// GetMotion/SetLoads are unchanged, which is what callers actually depend on.
//
// Field layout note: gebt::State stores a node's 7-component row as a (Vec3, Quat) pair while
// kynema stores a flat double[7] (state/state.hpp:22-28 documents the correspondence). NodeData
// keeps the flat double[7] form because it is the POD interchange type; GetMotion/SetLoads do the
// packing/unpacking.
#include <array>
#include <cstddef>

#include "gebt/api/types.hpp"

namespace gebt {
struct State;  // gebt/state/state.hpp
}  // namespace gebt

namespace gebt::api {

/**
 * @brief State and load data for a single node.
 *
 * A collection of data defining the state at a given node, providing an ergonomic way to extract
 * that data from the State object or to set the loads therein. Mirrors
 * kynema-fmb src/interfaces/node_data.hpp:16-52.
 *
 * Default-constructed motion is the identity pose: position/displacement {0,0,0,1,0,0,0},
 * velocity/acceleration/loads zero.
 */
struct NodeData {
    /// @brief Node identifier in model (index into Model::GetNodes(), == State row)
    std::size_t id;

    /// @brief Absolute position of node in global coordinates: [x, y, z, qw, qx, qy, qz]
    Pose position{0., 0., 0., 1., 0., 0., 0.};

    /// @brief Displacement from the reference position: [ux, uy, uz, qw, qx, qy, qz]
    Pose displacement{0., 0., 0., 1., 0., 0., 0.};

    /// @brief Velocity of node in global coordinates: [vx, vy, vz, wx, wy, wz]
    Vector6 velocity{0., 0., 0., 0., 0., 0.};

    /// @brief Acceleration of node in global coordinates: [ax, ay, az, alpha_x, alpha_y, alpha_z]
    Vector6 acceleration{0., 0., 0., 0., 0., 0.};

    /// @brief Point loads/moment applied to node in global coordinates: [Fx, Fy, Fz, Mx, My, Mz]
    Vector6 loads{0., 0., 0., 0., 0., 0.};

    /// @brief Node data constructor
    /// @param id_ Node identifier in model
    explicit NodeData(std::size_t id_) : id(id_) {}

    /// @brief Set point loads and moments to zero
    void ClearLoads();

    /**
     * @brief Populates position, displacement, velocity and acceleration from state data.
     *
     * Reads State::x, State::u, State::r, State::v and State::vd. Safe to call after any Step().
     * @param state State from which to obtain data
     */
    void GetMotion(const State& state);

    /**
     * @brief Writes this node's loads into the state's external force vector.
     *
     * Assigns (does not accumulate) State::f[id]. Accumulation is deliberate API surface, not an
     * accident: see BeamInterface::AddLoad for the add-into variant.
     * @param state State to update
     */
    void SetLoads(State& state) const;
};

}  // namespace gebt::api
