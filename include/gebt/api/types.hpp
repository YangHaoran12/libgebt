#pragma once
// Shared vocabulary for the libgebt public API layer.
//
// ---------------------------------------------------------------------------------------------
// THE ONE RULE: POD AT THE BOUNDARY, EIGEN INSIDE.
// ---------------------------------------------------------------------------------------------
// Every type that crosses INTO or OUT OF the public API as *data* is a plain aggregate of
// doubles: std::array, std::vector, enums, no Eigen, no user-declared constructors, no
// behaviour. Every type used to *compute* inside the implementation is the native Eigen alias
// from gebt/math/types.hpp (Vec3, Vec6, Mat6, Quat).
//
// Why the boundary is POD:
//   * It is kynema-fmb's own choice. src/interfaces/components/beam_input.hpp:19,26,39,74,77 all
//     use std::array<double,...>; src/interfaces/node_data.hpp:24-36 likewise. The fluent
//     builders take std::array too (beam_builder.hpp:97,127,135,143,159). Matching that means a
//     model transcribed from a kynema example needs no vocabulary change.
//   * These structs are aggregates, so brace-initialisation and designated initialisers work, and
//     `Model::AddNode(...)`-style call sites stay readable.
//   * libgebt still owes its users a C ABI (README "Not yet implemented": include/gebt/gebt_c.h)
//     and a Python/Julia layer (bindings/python/gebt.py is a placeholder). std::array is
//     layout-compatible with a C struct of doubles; Eigen::Matrix is not (fixed-size Eigen types
//     carry their own alignment requirements, and passing them across an ABI boundary is a known
//     source of crashes). Drawing the line here means the C ABI can be a thin wrapper over these
//     exact structs instead of a second, parallel data model.
//
// Why the inside is Eigen: gebt::Model/State/Beams already speak Vec3/Mat6
// (gebt/math/types.hpp:7-14) and the kernels are written against them. Converting once inside the
// implementation (at the boundary between the builders and Model/State) is cheaper and less
// error-prone than maintaining a POD mirror of the whole solver.
//
// Consequence for *Output* types: NodeData/BodyData are POD/aggregate as well, so a caller who
// only ever reads results never includes Eigen. Only the fluent builders name Eigen-free types
// too, so <gebt/api/gebt.hpp> is Eigen-clean except for math/types.hpp pulled in by the
// conversion declarations at the bottom of this header.
#include <array>
#include <cstddef>
#include <cstdint>
#include <stdexcept>

namespace gebt::api {

//------------------------------------------------------------------------------
// POD value types (Eigen-free). These are the ONLY types that appear in *Input and *Data.
//------------------------------------------------------------------------------

/// 3-vector: a position, a direction, or a reference-axis keypoint coordinate. Metres.
using Vector3 = std::array<double, 3>;

/// 6-vector: a load, a velocity, an acceleration, or a stiffness-proportional damping vector.
/// Order is [axial, shear1, shear2, bend1, bend2, torsion] for section quantities and
/// [vx, vy, vz, wx, wy, wz] for motion quantities.
using Vector6 = std::array<double, 6>;

/// Quaternion [w, x, y, z], scalar first, unit norm.
using Quaternion = std::array<double, 4>;

/// 7-component pose: [x, y, z, qw, qx, qy, qz]. Mirrors kynema's NodeData::position
/// (src/interfaces/node_data.hpp:24) and the 7-vector that Model::AddNode's builder takes.
using Pose = std::array<double, 7>;

/// 6x6 section matrix in POD form. Same shape kynema uses at
/// src/interfaces/components/beam_input.hpp:39, so the sectional data in a kynema example
/// transfers without a translation table.
using Matrix6 = std::array<std::array<double, 6>, 6>;

//------------------------------------------------------------------------------
// Conventions, pinned once. Violating one of these is the most common way to get a wrong answer,
// so they are stated here, restated in docs/abi_overview.md, and asserted in the compile proof.
//------------------------------------------------------------------------------
//
//  6-vector order   [axial, shear1, shear2, bend1, bend2, torsion]
//                   == gebt::SectionComponent {kAxial..kTorsion}, gebt/math/types.hpp:21.
//                   The beam tangent is material axis 1, so component 0 is the axial strain.
//  quaternion       [w, x, y, z], scalar FIRST, unit norm (gebt/math/types.hpp:14).
//  rotation compose r <- exp(psi) (x) r_prev: LEFT / spatial increment
//                   (state/integrator.cpp:80, "the increment is applied in the SPATIAL (left)
//                   frame").
//  orientation      q_total = r (x) q0. The reference orientation q0 is GEOMETRY, not state
//                   (state/state.cpp:87). Reference twist therefore never goes into q0.
//  angles           radians everywhere: reference twist, revolute axes, tolerances on rotations.
//  positions        metres. Positions along the reference axis are parametric `s` in [0, 1] --
//                   NEVER arc length -- in every *Input struct. The low-level API is inconsistent
//                   about this (BeamSection::s is [0,1], BeamElement::quadrature is [-1,1];
//                   model/model.hpp:29 vs :37); the api layer takes everything in [0,1] and
//                   converts internally.
//  loads            global frame. Positive `loads[c]` pulls the node in +c, because the residual
//                   is R_internal - f (solver/assembler.cpp:67).
//  gravity          m/s^2, default {0, 0, 0} -- see SolutionInput::gravity for why this differs
//                   from gebt::Model's default.

//------------------------------------------------------------------------------
// Error policy: exceptions, exactly as kynema-fmb's interface layer does it
//------------------------------------------------------------------------------
//
//  std::invalid_argument  caller-supplied input is self-inconsistent and cannot be built:
//                         fewer than two reference-axis points (kynema beam.cpp:66), unmatched
//                         grid/coordinate sizes (beam.cpp:68), no sections (beam.cpp:72),
//                         element_order < 1 (beam.cpp:75), a section location outside [0,1]
//                         (beam_input.hpp:56), twist grid not strictly ascending, static load
//                         retries == 0, degenerate revolute axis (solver/constraints.cpp:112).
//  std::out_of_range      an index is out of range (node id >= NumNodes(), body id >= NumBodies(),
//                         a negative/NaN scalar that must be positive: time_step, dt, tolerances
//                         -- kynema solution_builder.cpp:38 throws out_of_range for a bad
//                         time_step).
//  std::runtime_error     the call is legal in principle but the object is in the wrong phase:
//                         AddConstraint() after the first Step(), SetRootDisplacement() on a body
//                         with no prescribed root constraint (kynema blade_interface.cpp:106
//                         "prescribed root motion was not enabled"), RestoreState() with nothing
//                         saved, no convergence after the static retries are exhausted is NOT an
//                         exception (it is reported through the bool returned by Step()).
//
// Rationale for exceptions rather than codes, and for keeping Step()'s bool out of it:
// Step() already returns bool meaning "did the nonlinear solve converge at full load", which is
// a physical outcome, not a programming error. kynema overloads neither channel, and neither do
// we: a malformed model throws, a hard load returns false.

//------------------------------------------------------------------------------
// Sentinels (mirror kynema's Beam::invalid_id / kMaxGeometryPoints)
//------------------------------------------------------------------------------

/// Reported by the *Id() accessors when the object in question was never created.
inline constexpr std::size_t kInvalidId = 9999999;

/// kynema caps the reference-axis definition at 10 key points and projects beyond that
/// (beam.hpp:33, beam.cpp:89). Kept as the same cap so a model ported from kynema fits
/// identically, and so the fit cost stays bounded.
inline constexpr std::size_t kMaxGeometryPoints = 10;

}  // namespace gebt::api
