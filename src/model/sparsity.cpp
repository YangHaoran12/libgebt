// Block CSR pattern generation. kynema-fmb counterpart: src/solver/{compute_row_ptrs,
// compute_col_inds, compute_system_row_entries, compute_system_col_inds,
// compute_constraints_row_entries, compute_constraints_col_inds}.hpp composed by
// create_full_matrix.hpp. The Kokkos kernels become a host-side two-pass build (rows, then
// columns) over std::vector; their masses/springs branches are dropped (beam nodes plus
// constraints only) and the counting pass collapses into "append + prefix sum" because every
// row is assembled once instead of being pre-counted for a Kokkos view allocation.
#include "gebt/model/sparsity.hpp"

#include <algorithm>
#include <cstddef>
#include <vector>

#include "gebt/math/types.hpp"
#include "gebt/model/model.hpp"

namespace gebt {

namespace detail {

namespace {

// A joint ties two nodes together, so its rows span 12 dofs (target block then base block).
// FixedBC/PrescribedBC constrain a single node, so their rows span 6 dofs (the base block).
// Same partition as kynema-fmb constraints/constraint_type.hpp:28-37 (GetNumberOfNodes).
bool HasTwoNodes(ConstraintType type) {
    // RotationControl is a two-node constraint exactly like RigidJoint (same position + rotation
    // residual, only the relative rotation is measured against the commanded Rc), so leaving it
    // out here drops the target node's 6 columns from its rows. Nothing consumes the pattern in
    // the current assembler (it rebuilds from triplets), which is why the omission never fired;
    // it is still wrong for anyone who uses Model::SparsityPattern() directly.
    return type == ConstraintType::RigidJoint || type == ConstraintType::RevoluteJoint ||
           type == ConstraintType::RotationControl ||
           type == ConstraintType::RigidJoint6DOFsTo3DOFs;
}

// Appends the 6 global dof columns of `node`.
void AppendBlock(std::vector<int>& columns, int node, const DofLayout& layout) {
    const int first = layout.node_freedom_map[static_cast<std::size_t>(node)];
    for (int component = 0; component < kDofsPerNode; ++component) {
        columns.push_back(first + component);
    }
}

void SortUnique(std::vector<int>& v) {
    std::sort(v.begin(), v.end());
    v.erase(std::unique(v.begin(), v.end()), v.end());
}

}  // namespace

// Builds row_ptr / col_ind for the KKT system:
//   * node row (6 per node): its own dofs, then the dofs of every node sharing an element,
//     then the lambda columns of every constraint whose base or target is this node.
//   * constraint row: the target's 6 dofs followed by the base's 6 dofs (only the base's 6
//     for the single-node FixedBC/PrescribedBC).
// Columns are sorted ascending and duplicate-free within each row, row_ptr is the standard
// prefix sum, and nnz == row_ptr[n_dofs] (kynema-fmb reaches the same invariant by calling
// KokkosSparse::sort_crs_graph after its counting/emit kernels).
void BuildBlockSparsity(const std::vector<BeamElement>& beams,
                        const std::vector<Constraint>& constraints, const DofLayout& layout,
                        Sparsity& sparsity) {
    const auto num_dofs = static_cast<std::size_t>(layout.n_dofs);
    const auto num_nodes = static_cast<std::size_t>(layout.n_nodes);

    // ---- node adjacency: every node sharing at least one element, self included ----
    // kynema-fmb ORs freedom signatures per element; every beam node here carries
    // AllComponents, so the pattern reduces to "the other nodes of each incident element".
    std::vector<std::vector<int>> element_neighbors(num_nodes);
    for (const auto& beam : beams) {
        for (const auto node_id : beam.node_ids) {
            auto& neighbors = element_neighbors[static_cast<std::size_t>(node_id)];
            for (const auto other_id : beam.node_ids) {
                neighbors.push_back(static_cast<int>(other_id));
            }
        }
    }
    for (auto& neighbors : element_neighbors) {
        SortUnique(neighbors);
    }

    // ---- per node: lambda columns of every constraint touching it ----
    // A constraint owns the absolute matrix rows [row_begin, row_begin + n_rows), and the
    // lambda/NT column of a constraint row IS that row index (kynema-fmb
    // compute_constraints_col_inds.hpp writes `num_system_dofs + k` where its `k` is the
    // 0-based constraint row, so the column always equals the absolute matrix row). Since
    // Constraint::row_begin here is already absolute (it starts at n_system_dofs), the column
    // is simply row_begin + offset. Both endpoints of a joint see its lambdas.
    std::vector<std::vector<int>> lambda_columns(num_nodes);
    for (const auto& constraint : constraints) {
        const int num_rows = NumRowsForConstraint(constraint.type);
        std::vector<int> columns;
        columns.reserve(static_cast<std::size_t>(num_rows));
        for (int row = 0; row < num_rows; ++row) {
            columns.push_back(constraint.row_begin + row);
        }

        auto& base_lambdas = lambda_columns[static_cast<std::size_t>(constraint.base)];
        base_lambdas.insert(base_lambdas.end(), columns.begin(), columns.end());
        if (HasTwoNodes(constraint.type)) {
            auto& target_lambdas = lambda_columns[static_cast<std::size_t>(constraint.target)];
            target_lambdas.insert(target_lambdas.end(), columns.begin(), columns.end());
        }
    }
    for (auto& columns : lambda_columns) {
        SortUnique(columns);
    }

    // The constraint rows occupy [n_system_dofs, n_dofs) contiguously and the node rows occupy
    // [0, n_system_dofs); rows are emitted in ascending order, so each row_ptr entry can be
    // stamped with the current output size as its row is appended (this is the prefix sum).
    sparsity.n_dofs = layout.n_dofs;
    sparsity.col_ind.clear();
    sparsity.col_ind.reserve(num_dofs * static_cast<std::size_t>(kDofsPerNode));
    sparsity.row_ptr.assign(num_dofs + 1, 0);

    const auto emit = [&sparsity](std::size_t row, const std::vector<int>& columns) {
        sparsity.row_ptr[row] = static_cast<int>(sparsity.col_ind.size());
        sparsity.col_ind.insert(sparsity.col_ind.end(), columns.begin(), columns.end());
    };

    // ---- pass 1: node rows ----
    for (std::size_t node = 0; node < num_nodes; ++node) {
        std::vector<int> columns;
        const auto& neighbors = element_neighbors[node];
        columns.reserve(neighbors.size() * kDofsPerNode + lambda_columns[node].size());
        for (const auto other : neighbors) {
            AppendBlock(columns, other, layout);
        }
        // A node with no element still owns its own dofs.
        AppendBlock(columns, static_cast<int>(node), layout);
        SortUnique(columns);
        columns.insert(columns.end(), lambda_columns[node].begin(), lambda_columns[node].end());

        const auto first = static_cast<std::size_t>(layout.node_freedom_map[node]);
        for (int component = 0; component < kDofsPerNode; ++component) {
            emit(first + static_cast<std::size_t>(component), columns);
        }
    }

    // ---- pass 2: constraint rows (target dofs, then base dofs) ----
    for (const auto& constraint : constraints) {
        std::vector<int> columns;
        columns.reserve(2 * kDofsPerNode);
        if (HasTwoNodes(constraint.type)) {
            AppendBlock(columns, static_cast<int>(constraint.target), layout);
        }
        AppendBlock(columns, static_cast<int>(constraint.base), layout);
        SortUnique(columns);

        const int num_rows = NumRowsForConstraint(constraint.type);
        for (int row = 0; row < num_rows; ++row) {
            emit(static_cast<std::size_t>(constraint.row_begin + row), columns);
        }
    }

    // Terminator: nnz == row_ptr[n_dofs].
    sparsity.row_ptr[num_dofs] = static_cast<int>(sparsity.col_ind.size());
    sparsity.nnz = static_cast<long>(sparsity.col_ind.size());
}

}  // namespace detail

}  // namespace gebt
