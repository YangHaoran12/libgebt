// Transcription of kynema-fmb's beam geometry/preprocessing interface layer
// (src/interfaces/components/beam.cpp and the math helpers it calls).
//
// Everything in this file is a line-by-line port of the upstream functions named in each comment,
// using the libgebt math helpers where they are the same function (they are: the ported
// math/{gll,gl}_quadrature.hpp and interpolation.hpp are bit-compatible transcriptions of the
// reference). Keeping the order of every arithmetic operation identical is deliberate: it is what
// lets a model built through the public api reproduce a kynema-fmb trajectory to ~1e-10 instead of
// only to the discretisation error.
#include "internal.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <stdexcept>
#include <string>
#include <vector>

#include <Eigen/Dense>
#include <Eigen/Geometry>

#include "gebt/math/quadrature.hpp"
#include "gebt/math/quaternion.hpp"

namespace gebt::api::internal {
namespace {

using Eigen::MatrixXd;

//------------------------------------------------------------------------------
// math/interpolation.hpp
//------------------------------------------------------------------------------

// kynema math/interpolation.hpp:54-61. `xs` must be ascending; empty `values` means "no twist
// data" and returns zero (upstream would index an empty vector, the api contract says empty ==
// zero twist everywhere).
double LinearInterp(double x, const std::vector<double>& xs, const std::vector<double>& values) {
    if (xs.empty()) return 0.;
    std::vector<double> weights(xs.size());
    math::LinearInterpWeights(x, xs, weights);
    double sum = 0.;
    for (std::size_t i = 0; i < weights.size(); ++i) sum += weights[i] * values[i];
    return sum;
}

// kynema math/least_squares_fit.hpp:29-72 (MapGeometricLocations).
std::vector<double> MapGeometricLocations(const std::vector<double>& locations) {
    if (locations.size() < 2) {
        throw std::invalid_argument("beam: at least two reference-axis keypoints are required");
    }
    const double domain_start = locations.front();
    const double domain_end = locations.back();
    if (domain_end == domain_start) {
        throw std::invalid_argument(
            "beam: reference-axis keypoints span a zero-length domain");
    }
    const double span = domain_end - domain_start;
    std::vector<double> mapped(locations.size(), 0.);
    for (std::size_t i = 0; i < locations.size(); ++i) {
        mapped[i] = (2. * (locations[i] - domain_start) / span) - 1.;
    }
    return mapped;
}

// kynema math/least_squares_fit.hpp:83-118 (ComputeShapeFunctionValues) and :129-166
// (ComputeShapeFunctionDerivatives). Result is [output][input]; entry (o, i) is the value (or the
// derivative) at evaluation point `input_points[i]` of the Lagrange basis function belonging to
// `output_points[o]`.
std::vector<std::vector<double>> ComputeShapeFunctionValues(const std::vector<double>& input_points,
                                                            const std::vector<double>& output_points) {
    const std::size_t n_input = input_points.size();
    const std::size_t n_output = output_points.size();
    std::vector<std::vector<double>> shape(n_output, std::vector<double>(n_input, 0.));
    std::vector<double> weights(n_output, 0.);
    for (std::size_t i = 0; i < n_input; ++i) {
        math::LagrangeInterpWeights(input_points[i], output_points, weights);
        for (std::size_t o = 0; o < n_output; ++o) shape[o][i] = weights[o];
    }
    return shape;
}

std::vector<std::vector<double>> ComputeShapeFunctionDerivatives(
    const std::vector<double>& input_points, const std::vector<double>& output_points) {
    const std::size_t n_input = input_points.size();
    const std::size_t n_output = output_points.size();
    std::vector<std::vector<double>> shape(n_output, std::vector<double>(n_input, 0.));
    std::vector<double> weights(n_output, 0.);
    for (std::size_t i = 0; i < n_input; ++i) {
        math::LagrangeDerivWeights(input_points[i], output_points, weights);
        for (std::size_t o = 0; o < n_output; ++o) shape[o][i] = weights[o];
    }
    return shape;
}

// kynema math/least_squares_fit.cpp:11-62 (PerformLeastSquaresFitting). The shape matrix S is
// p x n (p interpolation coefficients, n keypoints); the coefficients X solve the least-squares
// problem X = argmin ||S^T X - P|| with the first and last coefficient PINNED to the first and
// last keypoint (the A row edits at least_squares_fit.cpp:40-49). That pinning is what makes the
// fitted line pass exactly through the two end keypoints.
std::vector<Vec3> PerformLeastSquaresFitting(
    const std::vector<std::vector<double>>& shape_functions, const std::vector<Vec3>& points_to_fit) {
    if (shape_functions.empty()) {
        throw std::invalid_argument("beam: empty shape-function matrix in the reference-axis fit");
    }
    const auto p = shape_functions.size();
    const auto n = shape_functions.front().size();
    for (const auto& row : shape_functions) {
        if (row.size() != n) {
            throw std::invalid_argument(
                "beam: inconsistent number of columns in the reference-axis fit matrix");
        }
    }
    if (points_to_fit.size() != n || p < 2 || n < 2) {
        throw std::invalid_argument("beam: inconsistent reference-axis fit sizes");
    }

    MatrixXd S(static_cast<Eigen::Index>(p), static_cast<Eigen::Index>(n));
    for (std::size_t i = 0; i < p; ++i)
        for (std::size_t j = 0; j < n; ++j) S(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)) = shape_functions[i][j];

    MatrixXd P(static_cast<Eigen::Index>(n), 3);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < 3; ++j) P(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)) = points_to_fit[i](static_cast<Eigen::Index>(j));

    MatrixXd A = S * S.transpose();
    A(0, 0) = 1.;
    A(static_cast<Eigen::Index>(p - 1), static_cast<Eigen::Index>(p - 1)) = 1.;
    for (std::size_t i = 0; i + 1 < p; ++i) {
        A(0, static_cast<Eigen::Index>(i + 1)) = 0.;
        A(static_cast<Eigen::Index>(p - 1), static_cast<Eigen::Index>(i)) = 0.;
    }

    MatrixXd B = S * P;
    for (std::size_t dim = 0; dim < 3; ++dim) {
        B(0, static_cast<Eigen::Index>(dim)) = points_to_fit.front()(static_cast<Eigen::Index>(dim));
        B(static_cast<Eigen::Index>(p - 1), static_cast<Eigen::Index>(dim)) =
            points_to_fit.back()(static_cast<Eigen::Index>(dim));
    }

    const MatrixXd X = A.partialPivLu().solve(B);
    std::vector<Vec3> result(p, Vec3::Zero());
    for (std::size_t i = 0; i < p; ++i)
        for (std::size_t dim = 0; dim < 3; ++dim)
            result[i](static_cast<Eigen::Index>(dim)) = X(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(dim));
    return result;
}

// kynema math/project_points_to_target_polynomial.hpp:37-63.
std::vector<Vec3> ProjectPointsToTargetPolynomial(std::size_t num_inputs, std::size_t num_outputs,
                                                  const std::vector<Vec3>& input_points) {
    if (num_inputs < 2 || num_outputs < 2 || input_points.size() != num_inputs) {
        throw std::invalid_argument("beam: bad sizes in ProjectPointsToTargetPolynomial");
    }
    // Upstream passes (GenerateGLLPoints(num_outputs-1), GenerateGLLPoints(num_inputs-1)) as
    // (input_points, output_points); the resulting matrix is [num_inputs][num_outputs] because
    // ComputeShapeFunctionValues returns [output][input].
    const auto gll_input = math::GetGllLocations(static_cast<int>(num_inputs) - 1);
    const auto gll_output = math::GetGllLocations(static_cast<int>(num_outputs) - 1);
    const auto shape = ComputeShapeFunctionValues(gll_output, gll_input);
    std::vector<Vec3> output_points(num_outputs, Vec3::Zero());
    for (std::size_t out = 0; out < num_outputs; ++out) {
        for (std::size_t in = 0; in < num_inputs; ++in) {
            output_points[out] += shape[in][out] * input_points[in];
        }
    }
    return output_points;
}

//------------------------------------------------------------------------------
// Twist / section-matrix rotation (kynema Beam::BuildBeamSections_* and
// math/matrix_operations.hpp:51-90 RotateMatrix6).
//------------------------------------------------------------------------------

// Linear interpolation of the reference twist at `s` (kynema math::LinearInterp over the twist
// grid). Empty grid -> zero twist, which is the api contract for BeamInput::twist.
struct TwistInterpolation {
    std::vector<double> s;
    std::vector<double> twist;
    double At(double location) const { return LinearInterp(location, s, twist); }
    static TwistInterpolation From(const BeamInput& input) {
        TwistInterpolation out;
        out.s.reserve(input.twist.size());
        out.twist.reserve(input.twist.size());
        for (const auto& t : input.twist) {
            out.s.push_back(t.s);
            out.twist.push_back(t.twist);
        }
        return out;
    }
};

// Eigen::Quaternion<double>(Eigen::AngleAxis<double>(twist, UnitX())) as the 4-array that
// RotateMatrix6 consumes (kynema beam.cpp:243-245).
std::array<double, 4> TwistQuaternion(double twist) {
    const Eigen::Quaternion<double> q(Eigen::AngleAxis<double>(twist, Eigen::Matrix<double, 3, 1>::Unit(0)));
    return {q.w(), q.x(), q.y(), q.z()};
}

// kynema math/matrix_operations.hpp:51-90. R C R^T on the two 3x6 row blocks.
Mat6 RotateMatrix6(const Mat6& m, const std::array<double, 4>& q) {
    Eigen::Quaternion<double> quat(q[0], q[1], q[2], q[3]);
    Mat3 rm = quat.toRotationMatrix();

    Mat6 mt;
    mt.block<3, 6>(0, 0) = rm * m.block<3, 6>(0, 0);
    mt.block<3, 6>(3, 0) = rm * m.block<3, 6>(3, 0);

    rm.transposeInPlace();
    Mat6 mo;
    mo.block<6, 3>(0, 0) = mt.block<6, 3>(0, 0) * rm;
    mo.block<6, 3>(0, 3) = mt.block<6, 3>(0, 3) * rm;
    return mo;
}

// Upstream interpolates the (unrotated) end matrices component by component
// (beam.cpp:305-313, 321), then rotates the result. Same order, same rounding.
Mat6 InterpolateMatrix(const Mat6& left, const Mat6& right, double alpha) {
    Mat6 out;
    for (int i = 0; i < 6; ++i) {
        for (int j = 0; j < 6; ++j) {
            out(i, j) = (1. - alpha) * left(i, j) + alpha * right(i, j);
        }
    }
    return out;
}

// One entry of the refined section list: matrices already twist-rotated.
BeamSection MakeSection(double location, const Mat6& mass, const Mat6& stiffness,
                        double twist) {
    const auto q = TwistQuaternion(twist);
    return BeamSection{location, RotateMatrix6(mass, q), RotateMatrix6(stiffness, q)};
}

//------------------------------------------------------------------------------
// kynema elements/beams/beam_quadrature.hpp
//------------------------------------------------------------------------------

// beam_quadrature.hpp:29-55 (CreateGaussLegendreLobattoQuadrature). Quadrature points are the
// grid locations mapped to [-1, 1]; weights come from the GLL rule of `order`, scaled by each
// original section's fraction of the total range, and shared between neighbouring segments at the
// segment boundaries.
std::vector<std::array<double, 2>> CreateGaussLegendreLobattoQuadrature(
    const std::vector<double>& grid, const std::vector<double>& original_grid, std::size_t order) {
    const std::size_t n = grid.size();
    if (n == 0) throw std::invalid_argument("beam: empty quadrature grid");
    if (order < 1) throw std::invalid_argument("beam: quadrature order must be >= 1");
    const auto minmax = std::minmax_element(grid.begin(), grid.end());
    const double grid_min = *minmax.first;
    const double grid_range = *minmax.second - grid_min;
    if (!(grid_range > 0.)) {
        throw std::invalid_argument(
            "beam: quadrature grid spans a zero-length domain (single/degenerate section list)");
    }
    const auto sectional_weights = math::GetGllWeights(static_cast<int>(order));
    const std::size_t sectional_num_nodes = sectional_weights.size();
    if (sectional_num_nodes < 2) throw std::invalid_argument("beam: bad GLL section size");
    const std::size_t num_sections = (n - 1) / (sectional_num_nodes - 1);

    std::vector<std::array<double, 2>> quadrature(n);
    for (std::size_t i = 0; i < n; ++i) {
        quadrature[i] = {(2. * (grid[i] - grid_min) / grid_range) - 1., 0.};
    }

    std::size_t section_index = 0;
    for (std::size_t section = 0; section < num_sections; ++section) {
        if (section + 1 >= original_grid.size() || section_index + sectional_num_nodes > n) {
            throw std::runtime_error(
                "beam: quadrature grid and original section grid are inconsistent");
        }
        const double section_range = original_grid[section + 1] - original_grid[section];
        const double weight_scaling = section_range / grid_range;
        for (std::size_t node = 0; node < sectional_num_nodes; ++node) {
            quadrature[section_index + node][1] += sectional_weights[node] * weight_scaling;
        }
        section_index += sectional_num_nodes - 1;
    }
    return quadrature;
}

// beam_quadrature.hpp:74-120 (CreateGaussLegendreQuadrature). Same idea with the GL rule, whose
// points are all interior, so each segment contributes `order` unmatched points.
std::vector<std::array<double, 2>> CreateGaussLegendreQuadrature(
    const std::vector<double>& grid, const std::vector<double>& original_grid, std::size_t order) {
    const std::size_t n = grid.size();
    if (n == 0) throw std::invalid_argument("beam: empty quadrature grid");
    if (order < 1) throw std::invalid_argument("beam: quadrature order must be >= 1");
    const auto minmax = std::minmax_element(original_grid.begin(), original_grid.end());
    const double grid_min = *minmax.first;
    const double grid_range = *minmax.second - grid_min;
    if (!(grid_range > 0.)) {
        throw std::invalid_argument(
            "beam: quadrature grid spans a zero-length domain (single/degenerate section list)");
    }
    const auto sectional_weights = math::GetGlWeights(static_cast<int>(order));
    const std::size_t sectional_num_nodes = sectional_weights.size();
    const std::size_t num_sections = n / sectional_num_nodes;

    std::vector<std::array<double, 2>> quadrature(n);
    for (std::size_t i = 0; i < n; ++i) {
        quadrature[i] = {(2. * (grid[i] - grid_min) / grid_range) - 1., 0.};
    }

    std::size_t section_index = 0;
    for (std::size_t section = 0; section < num_sections; ++section) {
        if (section + 1 >= original_grid.size() || section_index + sectional_num_nodes > n) {
            throw std::runtime_error(
                "beam: quadrature grid and original section grid are inconsistent");
        }
        const double section_range = original_grid[section + 1] - original_grid[section];
        const double weight_scaling = section_range / grid_range;
        for (std::size_t node = 0; node < sectional_num_nodes; ++node) {
            quadrature[section_index + node][1] += sectional_weights[node] * weight_scaling;
        }
        section_index += sectional_num_nodes;
    }
    return quadrature;
}

//------------------------------------------------------------------------------
// kynema Beam::BuildBeamSections_* (beam.cpp:218-470)
//------------------------------------------------------------------------------

std::vector<BeamSection> BuildBeamSectionsSegmentedGLL(const BeamInput& input,
                                                       const TwistInterpolation& twist) {
    std::vector<BeamSection> sections;
    const auto& user = input.sections;

    // The first user section, rotated for the twist at its own location.
    sections.push_back(MakeSection(user[0].s, ToMat6(user[0].mass), ToMat6(user[0].stiffness),
                                   twist.At(user[0].s)));

    const auto quad_locations =
        math::GetGllLocations(static_cast<int>(input.section_refinement + 1));
    const std::size_t interior_nodes = input.section_refinement;
    for (std::size_t section = 1; section < user.size(); ++section) {
        const double section_location = user[section].s;
        const Mat6 section_mass = ToMat6(user[section].mass);
        const Mat6 section_stiffness = ToMat6(user[section].stiffness);

        for (std::size_t refinement = 0; refinement < interior_nodes; ++refinement) {
            const double left_location = user[section - 1].s;
            const Mat6 left_mass = ToMat6(user[section - 1].mass);
            const Mat6 left_stiffness = ToMat6(user[section - 1].stiffness);

            const double alpha = (quad_locations[refinement + 1] + 1.) / 2.;
            const double grid_value = ((1. - alpha) * left_location) + (alpha * section_location);
            sections.push_back(MakeSection(grid_value, InterpolateMatrix(left_mass, section_mass, alpha),
                                           InterpolateMatrix(left_stiffness, section_stiffness, alpha),
                                           twist.At(grid_value)));
        }

        // The ending section of this segment.
        sections.push_back(MakeSection(section_location, section_mass, section_stiffness,
                                       twist.At(section_location)));
    }
    return sections;
}

std::vector<BeamSection> BuildBeamSectionsSegmentedGL(const BeamInput& input,
                                                      const TwistInterpolation& twist) {
    std::vector<BeamSection> sections;
    const auto& user = input.sections;

    const auto quad_locations =
        math::GetGlLocations(static_cast<int>(input.section_refinement + 1));
    const std::size_t interior_nodes = input.section_refinement + 1;
    for (std::size_t section = 1; section < user.size(); ++section) {
        const double section_location = user[section].s;
        const Mat6 section_mass = ToMat6(user[section].mass);
        const Mat6 section_stiffness = ToMat6(user[section].stiffness);

        for (std::size_t refinement = 0; refinement < interior_nodes; ++refinement) {
            const double left_location = user[section - 1].s;
            const Mat6 left_mass = ToMat6(user[section - 1].mass);
            const Mat6 left_stiffness = ToMat6(user[section - 1].stiffness);

            const double alpha = (quad_locations[refinement] + 1.) / 2.;
            const double grid_value = ((1. - alpha) * left_location) + (alpha * section_location);
            sections.push_back(MakeSection(grid_value, InterpolateMatrix(left_mass, section_mass, alpha),
                                           InterpolateMatrix(left_stiffness, section_stiffness, alpha),
                                           twist.At(grid_value)));
        }
    }
    return sections;
}

std::vector<BeamSection> BuildBeamSectionsWholeBeam(const BeamInput& input,
                                                    const TwistInterpolation& twist,
                                                    const std::vector<double>& quad_locations) {
    std::vector<BeamSection> sections;
    const auto& user = input.sections;
    const double min_location = user.front().s;
    const double max_location = user.back().s;

    std::vector<double> grid_locations(quad_locations.size(), 0.);
    for (std::size_t i = 0; i < quad_locations.size(); ++i) {
        const double alpha = (quad_locations[i] + 1.) / 2.;
        grid_locations[i] = ((1. - alpha) * min_location) + (alpha * max_location);
    }

    for (const double grid_value : grid_locations) {
        const double twist_value = twist.At(grid_value);

        // First user section with location <= grid_value: the left bracket of the interval that
        // contains grid_value (user sections are validated ascending).
        auto left_bound = std::find_if(user.begin(), user.end(), [grid_value](const SectionInput& s) {
            return s.s <= grid_value;
        });
        if (left_bound == user.end()) {
            throw std::runtime_error("beam: section grid does not bracket a quadrature location");
        }
        if (left_bound->s == grid_value) {
            sections.push_back(MakeSection(grid_value, ToMat6(left_bound->mass),
                                           ToMat6(left_bound->stiffness), twist_value));
            continue;
        }
        auto right_bound = std::next(left_bound);
        if (right_bound == user.end()) {
            throw std::runtime_error("beam: section grid does not bracket a quadrature location");
        }
        const double alpha =
            (grid_value - left_bound->s) / (right_bound->s - left_bound->s);
        sections.push_back(MakeSection(grid_value,
                                       InterpolateMatrix(ToMat6(left_bound->mass),
                                                         ToMat6(right_bound->mass), alpha),
                                       InterpolateMatrix(ToMat6(left_bound->stiffness),
                                                         ToMat6(right_bound->stiffness), alpha),
                                       twist_value));
    }
    return sections;
}

// Eigen's QuaternionBase::_transformVector (Eigen/src/Geometry/Quaternion.h:588-597). Written out
// rather than called so the rotation used for the root placement is the same formula kynema's
// Node::RotateAboutPoint ends up using.
Vec3 TransformVectorByQuaternion(const Quat& q, const Vec3& v) {
    Vec3 uv = q.tail<3>().cross(v);
    uv += uv;
    return v + q(0) * uv + q.tail<3>().cross(uv);
}

}  // namespace

//------------------------------------------------------------------------------
// POD -> Eigen
//------------------------------------------------------------------------------
Vec3 ToVec3(const Vector3& v) { return Vec3{v[0], v[1], v[2]}; }
Vec3 ToVec3(const Pose& pose) { return Vec3{pose[0], pose[1], pose[2]}; }

Quat ToQuat(const Quaternion& q) { return math::NormalizeQuaternion(Quat{q[0], q[1], q[2], q[3]}); }
Quat ToQuat(const Pose& pose) {
    return math::NormalizeQuaternion(Quat{pose[3], pose[4], pose[5], pose[6]});
}

Vec6 ToVec6(const Vector6& v) { return Vec6{v[0], v[1], v[2], v[3], v[4], v[5]}; }
Vector6 ToVector6(const Vec6& v) {
    return Vector6{v(0), v(1), v(2), v(3), v(4), v(5)};
}

Mat6 ToMat6(const Matrix6& m) {
    Mat6 out;
    for (int i = 0; i < 6; ++i) {
        for (int j = 0; j < 6; ++j) out(i, j) = m[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)];
    }
    return out;
}

Node MakeStandaloneNode(const NodeInput& input) {
    Node node;
    node.s = 0.;  // no element, so no parametric location (input.s is deliberately ignored)
    node.x0 = ToVec3(input.x0);
    node.q0 = ToQuat(input.x0);
    node.u0 = ToVec3(input.u0);
    node.qu0 = ToQuat(input.u0);
    node.v0 = ToVec6(input.v0);
    node.vd0 = ToVec6(input.vd0);
    return node;
}

// v1.3 explicit geometry: same conversion, but the caller's element coordinate is KEPT.
Node MakeExplicitNode(const NodeInput& input) {
    Node node;
    node.s = input.s;
    node.x0 = ToVec3(input.x0);
    node.q0 = ToQuat(input.x0);
    node.u0 = ToVec3(input.u0);
    node.qu0 = ToQuat(input.u0);
    node.v0 = ToVec6(input.v0);
    node.vd0 = ToVec6(input.vd0);
    return node;
}

//------------------------------------------------------------------------------
// Validation
//------------------------------------------------------------------------------
namespace {

// Explicit geometry mode (v1.3) is a different input contract, so it gets its own validation. The
// caller hands over a discretisation that was computed elsewhere; the one thing the library must
// not do here is guess, so everything the element build depends on is checked up front:
//   * at least two nodes (a beam element needs a basis of degree >= 1: src/elements/beams.cpp);
//   * finite numbers only -- a NaN node poisons every residual with no diagnostic;
//   * non-decreasing s (elements::Beams::Build turns s into the Lagrange grid, so the list must be
//     ordered. Equal neighbours are accepted because the contract only asks for monotonicity --
//     the usual, non-degenerate case is strictly increasing);
//   * a non-empty quadrature with every abscissa in [-1, 1], the element's own domain.
void ValidateExplicitGeometry(const BeamInput& input) {
    const auto& nodes = input.nodes;
    if (nodes.size() < 2) {
        throw std::invalid_argument(
            "BeamBuilder: explicit geometry requires at least two nodes");
    }
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        const NodeInput& node = nodes[i];
        bool finite = std::isfinite(node.s);
        for (const double value : node.x0) finite = finite && std::isfinite(value);
        for (const double value : node.u0) finite = finite && std::isfinite(value);
        for (const double value : node.v0) finite = finite && std::isfinite(value);
        for (const double value : node.vd0) finite = finite && std::isfinite(value);
        if (!finite) {
            throw std::invalid_argument("BeamBuilder: explicit node " + std::to_string(i) +
                                        " contains a NaN or infinite value");
        }
        if (i > 0 && node.s < nodes[i - 1].s) {
            throw std::invalid_argument(
                "BeamBuilder: explicit node locations (NodeInput::s) must be non-decreasing");
        }
    }

    if (input.quadrature.empty()) {
        throw std::invalid_argument(
            "BeamBuilder: explicit geometry requires at least one quadrature point");
    }
    for (std::size_t i = 0; i < input.quadrature.size(); ++i) {
        const double xi = input.quadrature[i][0];
        // Written as a positive test so a NaN abscissa is rejected too (NaN compares false).
        if (!(xi >= -1. && xi <= 1.)) {
            throw std::invalid_argument("BeamBuilder: explicit quadrature point " +
                                        std::to_string(i) + " has xi = " + std::to_string(xi) +
                                        ", outside [-1, 1]");
        }
    }
}

}  // namespace

void ValidateBeamInput(const BeamInput& input) {
    // The two geometry modes are exclusive: non-empty `nodes` selects the explicit path and the
    // fitted-path fields (ref_axis, element_order) are ignored, exactly as BeamInput documents.
    if (input.nodes.empty()) {
        if (input.ref_axis.size() < 2) {
            throw std::invalid_argument(
                "BeamBuilder: at least two reference-axis points are required");
        }
        for (std::size_t i = 0; i < input.ref_axis.size(); ++i) {
            const double s = input.ref_axis[i].s;
            if (!(s >= 0. && s <= 1.)) {
                throw std::invalid_argument("BeamBuilder: reference-axis location " +
                                            std::to_string(s) + " is outside [0, 1]");
            }
            if (i > 0 && s < input.ref_axis[i - 1].s) {
                throw std::invalid_argument(
                    "BeamBuilder: reference-axis locations must be non-decreasing");
            }
        }
        if (input.ref_axis.front().s != 0. || input.ref_axis.back().s != 1.) {
            throw std::invalid_argument(
                "BeamBuilder: the reference axis must start at s = 0 and end at s = 1");
        }

        if (input.element_order < 1) {
            throw std::invalid_argument("BeamBuilder: element order must be at least 1");
        }
    }

    if (input.sections.empty()) {
        throw std::invalid_argument("BeamBuilder: at least one section is required");
    }
    for (std::size_t i = 0; i < input.sections.size(); ++i) {
        const double s = input.sections[i].s;
        if (!(s >= 0. && s <= 1.)) {
            throw std::invalid_argument("BeamBuilder: section location " + std::to_string(s) +
                                        " is outside [0, 1]");
        }
        if (i > 0 && !(s > input.sections[i - 1].s)) {
            throw std::invalid_argument("BeamBuilder: section locations must be strictly ascending");
        }
    }

    for (std::size_t i = 0; i < input.twist.size(); ++i) {
        const double s = input.twist[i].s;
        if (!(s >= 0. && s <= 1.)) {
            throw std::invalid_argument("BeamBuilder: twist location " + std::to_string(s) +
                                        " is outside [0, 1]");
        }
        if (i > 0 && !(s > input.twist[i - 1].s)) {
            throw std::invalid_argument("BeamBuilder: twist locations must be strictly ascending");
        }
    }

    if (!input.nodes.empty()) ValidateExplicitGeometry(input);
}

void ValidateSolutionInput(const SolutionInput& input) {
    if (!std::isfinite(input.time_step) || !(input.time_step > 0.)) {
        throw std::out_of_range("SolutionBuilder: time step must be finite and > 0");
    }
    if (!(input.rho_inf >= 0. && input.rho_inf <= 1.)) {
        throw std::out_of_range("SolutionBuilder: rho_inf must lie in [0, 1]");
    }
    if (!std::isfinite(input.atol) || input.atol < 0.) {
        throw std::out_of_range("SolutionBuilder: absolute tolerance must be finite and >= 0");
    }
    if (!std::isfinite(input.rtol) || input.rtol < 0.) {
        throw std::out_of_range("SolutionBuilder: relative tolerance must be finite and >= 0");
    }
    if (input.atol <= 0. && input.rtol <= 0.) {
        throw std::out_of_range("SolutionBuilder: at least one tolerance must be positive");
    }
    if (input.static_load_retries < 1) {
        throw std::invalid_argument("SolutionBuilder: static load retries must be at least 1");
    }
}

//------------------------------------------------------------------------------
// Reference-line fit
//------------------------------------------------------------------------------
FittedGeometry FitReferenceAxis(const BeamInput& input) {
    const std::size_t n_nodes = input.element_order + 1;

    FittedGeometry geometry;
    geometry.node_xi = math::GetGllLocations(static_cast<int>(input.element_order));

    std::vector<double> keypoint_s;
    std::vector<Vec3> keypoint_positions;
    keypoint_s.reserve(input.ref_axis.size());
    keypoint_positions.reserve(input.ref_axis.size());
    for (const auto& point : input.ref_axis) {
        keypoint_s.push_back(point.s);
        keypoint_positions.push_back(ToVec3(point.position));
    }
    const auto keypoint_xi = MapGeometricLocations(keypoint_s);

    // kynema Beam::CreateNodeGeometry (beam.cpp:86-125).
    const std::size_t n_geometry_pts =
        std::min({input.ref_axis.size(), n_nodes, kMaxGeometryPoints});
    if (n_geometry_pts < n_nodes) {
        // Fit the keypoints onto a lower-order polynomial, then project it onto the element's
        // nodes. This is the path a two-keypoint reference axis takes.
        const auto gll_points = math::GetGllLocations(static_cast<int>(n_geometry_pts) - 1);
        const auto shape = ComputeShapeFunctionValues(keypoint_xi, gll_points);
        const auto geometry_points = PerformLeastSquaresFitting(shape, keypoint_positions);
        geometry.positions =
            ProjectPointsToTargetPolynomial(n_geometry_pts, n_nodes, geometry_points);
    } else {
        const auto shape = ComputeShapeFunctionValues(keypoint_xi, geometry.node_xi);
        geometry.positions = PerformLeastSquaresFitting(shape, keypoint_positions);
    }

    // kynema Beam::CalcNodeTangents (beam.cpp:190-215): derivative of the fitted line with respect
    // to the element coordinate, evaluated at the nodes, then normalised.
    const auto phi_prime = ComputeShapeFunctionDerivatives(geometry.node_xi, geometry.node_xi);
    const std::size_t n = geometry.positions.size();
    geometry.tangents.assign(n, Vec3::Zero());
    for (std::size_t node_1 = 0; node_1 < n; ++node_1) {
        for (std::size_t node_2 = 0; node_2 < n; ++node_2) {
            geometry.tangents[node_2] += phi_prime[node_1][node_2] * geometry.positions[node_1];
        }
    }
    geometry.q0.resize(n);
    for (std::size_t node = 0; node < n; ++node) {
        const double norm = geometry.tangents[node].norm();
        if (!(norm > 0.)) {
            throw std::invalid_argument(
                "BeamBuilder: degenerate reference axis (zero tangent at node " +
                std::to_string(node) + ")");
        }
        geometry.tangents[node] /= norm;
        // kynema passes twist = 0 here on purpose: the reference twist is applied to the section
        // matrices, never to q0 (docs/archive/api_design.md trap 2).
        geometry.q0[node] = math::TangentTwistToQuaternion(geometry.tangents[node], 0.);
    }
    return geometry;
}

//------------------------------------------------------------------------------
// Sections + quadrature: the fitted path, then the explicit one
//------------------------------------------------------------------------------
SectionQuadrature BuildSectionsAndQuadrature(const BeamInput& input) {
    const TwistInterpolation twist = TwistInterpolation::From(input);

    std::vector<BeamSection> sections;
    if (input.quadrature_style == QuadratureStyle::Segmented) {
        sections = (input.quadrature_rule == QuadratureRule::GaussLobatto)
                       ? BuildBeamSectionsSegmentedGLL(input, twist)
                       : BuildBeamSectionsSegmentedGL(input, twist);
    } else {
        const auto quad_locations =
            (input.quadrature_rule == QuadratureRule::GaussLobatto)
                ? math::GetGllLocations(static_cast<int>(input.section_refinement + 1))
                : math::GetGlLocations(static_cast<int>(input.section_refinement + 1));
        sections = BuildBeamSectionsWholeBeam(input, twist, quad_locations);
    }
    // kynema Beam::CreateBeamElement (beam.cpp:139-157).
    std::vector<double> section_grid(sections.size(), 0.);
    for (std::size_t i = 0; i < sections.size(); ++i) section_grid[i] = sections[i].s;

    std::vector<double> original_section_grid;
    if (input.quadrature_style == QuadratureStyle::Segmented) {
        original_section_grid.reserve(input.sections.size());
        for (const auto& section : input.sections) original_section_grid.push_back(section.s);
    } else {
        original_section_grid = {input.sections.front().s, input.sections.back().s};
    }

    const std::size_t order = input.section_refinement + 1;
    SectionQuadrature out;
    out.sections = std::move(sections);
    out.quadrature = (input.quadrature_rule == QuadratureRule::GaussLobatto)
                         ? CreateGaussLegendreLobattoQuadrature(section_grid, original_section_grid, order)
                         : CreateGaussLegendreQuadrature(section_grid, original_section_grid, order);
    return out;
}

// Explicit geometry mode (v1.3). The caller already decided the section grid, so there is no
// refinement and no interpolation: the list is exactly what was supplied. The reference twist is
// the one transformation that still applies here, because it belongs to the SECTION FRAME (it
// rotates M-star and C-star about the material 1-axis) rather than to the discretisation; it is
// evaluated at each supplied section's own s, like kynema does per refined location
// (beam.cpp:305-321,379,442). With no twist the matrices are copied through untouched -- no
// rotation algebra at all -- so an explicit model and a hand-built low-level twin are identical.
std::vector<BeamSection> BuildExplicitSections(const BeamInput& input) {
    std::vector<BeamSection> sections;
    sections.reserve(input.sections.size());
    if (input.twist.empty()) {
        for (const SectionInput& section : input.sections) {
            sections.push_back(
                BeamSection{section.s, ToMat6(section.mass), ToMat6(section.stiffness)});
        }
        return sections;
    }

    const TwistInterpolation twist = TwistInterpolation::From(input);
    for (const SectionInput& section : input.sections) {
        sections.push_back(MakeSection(section.s, ToMat6(section.mass),
                                       ToMat6(section.stiffness), twist.At(section.s)));
    }
    return sections;
}

//------------------------------------------------------------------------------
// Root placement
//------------------------------------------------------------------------------
void PositionBodyInSpace(const RootInput& root, std::vector<Node>& nodes) {
    // The quaternion is used exactly as supplied (kynema does not normalise it either); the api
    // contract says it is a unit quaternion.
    const Quat q_root{root.position[3], root.position[4], root.position[5], root.position[6]};
    const Vec3 root_location = ToVec3(root.position);
    const Vec3 velocity{root.velocity[0], root.velocity[1], root.velocity[2]};
    const Vec3 omega{root.velocity[3], root.velocity[4], root.velocity[5]};
    const Vec3 acceleration{root.acceleration[0], root.acceleration[1], root.acceleration[2]};
    const Vec3 alpha{root.acceleration[3], root.acceleration[4], root.acceleration[5]};

    for (auto& node : nodes) {
        // 1) Translate, 2) rotate about the root location (kynema node.hpp:84-132).
        node.x0 += root_location;
        const Vec3 r = node.x0 - root_location;
        node.x0 = TransformVectorByQuaternion(q_root, r) + root_location;
        node.q0 = math::QuaternionCompose(q_root, node.q0);

        // 3) Initial velocity/acceleration of a rigid body turning about the root location
        // (kynema node.hpp:191-246). The reference point is the DISPLACED position, which at build
        // time is x0 + u0.
        const Vec3 r_v = (node.x0 + node.u0) - root_location;
        node.v0.head<3>() = velocity + omega.cross(r_v);
        node.v0.tail<3>() = omega;

        const Vec3 r_a = (node.x0 + node.u0) - root_location;
        Vec3 angular_contribution = alpha.cross(r_a);
        if (root.velocity_sets_acceleration) {
            // The full rigid-body field: an element of the body at r also accelerates towards the
            // axis by omega x (omega x r). This is the v1.0 behaviour and kynema's
            // Node::SetVelocity/SetAcceleration pair.
            angular_contribution += omega.cross(omega.cross(r_a));
        }
        // false: only the tangential (Euler) term. A caller that supplied a velocity and no
        // acceleration then gets vd0 == 0 exactly, which is the initial condition the reference
        // implementation's velocity-only tests actually have.
        node.vd0.head<3>() = acceleration + angular_contribution;
        node.vd0.tail<3>() = alpha;
    }
}

//------------------------------------------------------------------------------
// Load distribution weights
//------------------------------------------------------------------------------
std::vector<double> NodeInterpolationWeights(double s, const std::vector<double>& node_xi) {
    std::vector<double> weights;
    math::LagrangeInterpWeights((2. * s) - 1., node_xi, weights);
    return weights;
}

}  // namespace gebt::api::internal
