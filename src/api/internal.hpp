#pragma once
// Internal helpers shared by the src/api/*.cpp translation units.
//
// NOT part of the public API and not installed: everything here converts the Eigen-free POD of
// <gebt/api/*.hpp> into the native Eigen data structures of the solver, and re-implements the
// three pieces of kynema-fmb's interface layer that the public headers promise but the core does
// not have:
//
//   * the reference-line fit            (kynema interfaces/components/beam.cpp:86-125, 190-215)
//   * twist-rotated section matrices     (beam.cpp:218-470)
//   * the quadraure built on top of them (beam.cpp:139-157 + elements/beams/beam_quadrature.hpp)
//
// plus the root translation/rotation of the fitted line (beam.cpp:162-186). Everything here is a
// transcription of those upstream functions: same order of operations, same helper formulas, so a
// model built through this layer discretises exactly like the reference implementation.
#include <array>
#include <cstddef>
#include <vector>

#include "gebt/api/inputs.hpp"
#include "gebt/math/types.hpp"
#include "gebt/model/model.hpp"

namespace gebt::api::internal {

//------------------------------------------------------------------------------
// POD -> Eigen. The public boundary is POD (see api/types.hpp); the solver speaks Eigen.
//------------------------------------------------------------------------------
Vec3 ToVec3(const Vector3& v);
Vec3 ToVec3(const Pose& pose);   // [x, y, z, ...]
Quat ToQuat(const Quaternion& q);  // normalised, as the solver requires
Quat ToQuat(const Pose& pose);     // [x, y, z, qw, qx, qy, qz]; normalised
Vec6 ToVec6(const Vector6& v);
Vector6 ToVector6(const Vec6& v);
Mat6 ToMat6(const Matrix6& m);

// Standalone node input -> core Node. x0/u0 are split into the translation and the (normalised)
// quaternion; v0/vd0 are stored verbatim. `s` is forced to 0 even when the caller set it: a
// standalone node belongs to no element, so it has no parametric location (model/model.hpp:24
// documents `s` as "inside its element").
Node MakeStandaloneNode(const NodeInput& input);

// Explicit-geometry node input -> core Node (v1.3). Same conversion as MakeStandaloneNode, except
// that `s` is KEPT: it is the node's element coordinate, and elements::Beams::Build turns it into
// the Lagrange basis (node_xi = 2 s - 1), so an explicit beam node with a wrong s is a wrong model.
Node MakeExplicitNode(const NodeInput& input);

//------------------------------------------------------------------------------
// Validation. Throws std::invalid_argument (the api/types.hpp error policy) for input that cannot
// be built: too few keypoints, out-of-range or unsorted locations, no sections, element_order 0,
// a degenerate (zero-length) reference axis. In explicit geometry mode (BeamInput::nodes
// non-empty) it validates that list instead: >= 2 nodes, finite values, non-decreasing s, and a
// non-empty quadrature with every xi in [-1, 1].
//------------------------------------------------------------------------------
void ValidateBeamInput(const BeamInput& input);
void ValidateSolutionInput(const SolutionInput& input);

//------------------------------------------------------------------------------
// Reference-line fit (kynema Beam::SetupNodeLocations + CreateNodeGeometry + CalcNodeTangents).
//
// The caller supplies sparse reference-axis keypoints; this fits them onto the element's GLL
// basis by least squares and derives each node's reference orientation q0 from the fitted tangent:
//
//   n_geometry_pts < n_nodes : fit the keypoints onto a GLL(n_geometry_pts-1) representation,
//                              then project that polynomial onto the element's GLL nodes
//   otherwise                : least-squares fit the keypoints directly at the GLL nodes
//
// The projection path is what makes the common "two keypoints, ten nodes" case work; the direct
// path is used when the caller already supplied at least as many keypoints as nodes.
//------------------------------------------------------------------------------
struct FittedGeometry {
    std::vector<double> node_xi;   // element locations of the nodes (GLL points, [-1, 1])
    std::vector<Vec3> positions;   // fitted node positions, in the beam's own (unpositioned) frame
    std::vector<Vec3> tangents;    // unit tangent at each node
    std::vector<Quat> q0;          // TangentTwistToQuaternion(tangent, 0): geometry, not twist
};
FittedGeometry FitReferenceAxis(const BeamInput& input);

//------------------------------------------------------------------------------
// Section matrices and quadrature (kynema Beam::BuildBeamSections* + CreateGaussLegendre*).
//
// The returned sections are the REFINED list (twist rotated at every refined location, never
// interpolated after rotation); the returned quadrature integrates that list. `Beams::Build`
// re-interpolates the sections linearly at the quadrature points exactly as kynema's
// PopulateElementViews does, so the two stages compose to the reference discretisation.
//------------------------------------------------------------------------------
struct SectionQuadrature {
    std::vector<BeamSection> sections;              // location in [0,1], ascending
    std::vector<std::array<double, 2>> quadrature;  // {xi, weight}, xi in [-1, 1]
};
SectionQuadrature BuildSectionsAndQuadrature(const BeamInput& input);

// Explicit geometry mode (v1.3): the caller already supplied the final sections, so there is no
// refinement and no interpolation -- only the reference twist (if any) rotates each supplied
// matrix at its own s, exactly as the fitted path does at every refined location. Twist-empty
// input is copied through verbatim (no rotation algebra at all), which is what makes an explicit
// model built here and the same data handed to Model::AddBeamElement bit-identical.
std::vector<BeamSection> BuildExplicitSections(const BeamInput& input);

//------------------------------------------------------------------------------
// Root placement (kynema Beam::PositionBladeInSpace):
//   1. translate the body by root.position[0..2]
//   2. rotate it about that point by root.position[3..6]
//   3. set each node's initial velocity/acceleration as a rigid body turning about that point
// The translation happens BEFORE the rotation, so the keypoints may be given in the beam's own
// frame -- the same order kynema uses (beam.cpp:170-186).
//
// Step 3 has two modes, selected by RootInput::velocity_sets_acceleration (see inputs.hpp):
//   true  -> vd0 = acceleration + alpha x r + omega x (omega x r)   (v1.0 behaviour, default)
//   false -> vd0 = acceleration + alpha x r                         (no centripetal term)
// with r = (node.x0 + node.u0) - root_location in both modes, and v0 unchanged.
//------------------------------------------------------------------------------
void PositionBodyInSpace(const RootInput& root, std::vector<Node>& nodes);

//-----------------------------------------------------------------------------
// Node weights for distributing a point load at parametric location s (kynema
// Beam::GetNodeWeights, but with the INTERPOLATION weights the public contract specifies -- see
// BeamInterface::SetLoad). `node_xi` is in [-1, 1].
//-----------------------------------------------------------------------------
std::vector<double> NodeInterpolationWeights(double s, const std::vector<double>& node_xi);

}  // namespace gebt::api::internal
