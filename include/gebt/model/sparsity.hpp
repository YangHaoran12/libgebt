#pragma once
// Block CSR pattern: node rows see their own dofs plus all dofs of nodes sharing an
// element, plus the lambda columns of every constraint touching them; constraint rows
// see target dofs then base dofs. Mirrors kynema-fmb solver/create_full_matrix.hpp.
#include <cstdint>
#include <vector>

namespace gebt {

struct Sparsity {
    int n_dofs{0};
    std::vector<int> row_ptr;   // size n_dofs + 1
    std::vector<int> col_ind;   // size nnz, sorted within each row
    long nnz{0};
};

}  // namespace gebt
