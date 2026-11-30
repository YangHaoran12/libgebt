#pragma once
// Reader + comparator for kynema-fmb cross-validation golden data.
//
// WHY THIS EXISTS
// The static tests in tests/ reproduce kynema-fmb's own asserts (BeamDyn reference values with
// generous tolerances). That cannot catch a port that is self-consistently wrong: both sides
// would agree with neither. The golden files here are trajectories produced by kynema-fmb itself
// on the same case, so the test measures the port against the reference implementation rather
// than against a published table.
//
// The generator is xval/kynema/gen_<case>.cpp, which drives kynema-fmb through its *public
// library interface* (interfaces/blade/... or interfaces/components/...), not through internal
// headers, so the reference is the API the user actually gets. Regenerate with
// xval/kynema/regenerate.sh; see xval/README.md.
//
// FILE FORMAT (all metadata is '#' lines, order-independent)
//   # case: dynamic_composite
//   # upstream: kynema-fmb be5bd1b
//   # tol: rtol=1e-6 atol=1e-8        <- required: acceptance criterion, see below
//   # columns: ux uy uz qw qx qy qz   <- required: data column names
//   # step_gap: 100                   <- optional, default 1: rows advance by this many steps
//   # vector <name>: v0 v1 ...        <- optional named numeric vector (metadata, not a column)
//   step ux uy ...
//   1 2.09e-2 1.0 ...
// The step column must be 1,2,3,... with no gaps: a step the reference skipped is a step the
// port did not run, and silently comparing a prefix would hide it.
//
// ACCEPTANCE CRITERION (same mixed form as the solver's own convergence norm)
//   |actual - golden| <= atol + rtol * |golden|
// Both are recorded per case because the achievable agreement depends on step count: a 1 s
// transient accumulates more round-off divergence than a 0.2 s one. The values in the checked-in
// goldens are the measured worst case times a margin, never a guess; xval/README.md has the
// measured numbers.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace gebt::xval {

struct Golden {
    std::string case_name;
    std::string upstream;
    std::string backend;
    std::string generator;
    std::vector<std::string> columns;
    std::vector<int> steps;
    int step_gap{1};  // rows must advance by exactly this many steps (see '# step_gap:')
    std::vector<std::vector<double>> values;  // one row per step, aligned with `columns`
    double rtol{1e-6};
    double atol{1e-8};
    // Extra named numeric vectors, written as "# vector <name>: v0 v1 ...". They carry things the
    // per-step rows cannot, e.g. the initial velocity a generator derived from an eigenproblem.
    std::map<std::string, std::vector<double>> vectors;
    std::string path;
};

// Parses one '# key: value' line into `key`/`value`. Returns false if the line is not key:value.
inline bool ParseMeta(const std::string& line, std::string& key, std::string& value) {
    const auto colon = line.find(':');
    if (colon == std::string::npos) return false;
    key = line.substr(1, colon - 1);
    value = line.substr(colon + 1);
    // The space after '#' is part of the comment convention, not of the key.
    while (!key.empty() && (key.front() == ' ' || key.front() == '\t')) key.erase(0, 1);
    while (!key.empty() && (key.back() == ' ' || key.back() == '\t')) key.pop_back();
    while (!value.empty() && (value.front() == ' ' || value.front() == '\t')) value.erase(0, 1);
    return true;
}

inline std::vector<std::string> Split(const std::string& s) {
    std::vector<std::string> out;
    std::istringstream in{s};
    std::string tok;
    while (in >> tok) out.push_back(tok);
    return out;
}

inline bool LoadGolden(const std::string& path, Golden& g, std::string& error) {
    std::ifstream in{path};
    if (!in) {
        error = "cannot open " + path;
        return false;
    }
    g = Golden{};
    g.path = path;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        if (line[0] == '#') {
            std::string key, value;
            if (ParseMeta(line, key, value)) {
                if (key == "case") g.case_name = value;
                else if (key == "upstream") g.upstream = value;
                else if (key == "backend") g.backend = value;
                else if (key == "generator") g.generator = value;
                else if (key == "columns") g.columns = Split(value);
                else if (key == "step_gap") g.step_gap = std::stoi(value);
                else if (key.rfind("vector ", 0) == 0) {
                    std::vector<double> values;
                    for (const auto& tok : Split(value)) values.push_back(std::stod(tok));
                    g.vectors[key.substr(7)] = std::move(values);
                }
                else if (key == "tol") {
                    for (const auto& tok : Split(value)) {
                        if (tok.rfind("rtol=", 0) == 0) g.rtol = std::stod(tok.substr(5));
                        else if (tok.rfind("atol=", 0) == 0) g.atol = std::stod(tok.substr(5));
                    }
                }
            }
            continue;
        }
        std::istringstream row{line};
        int step = 0;
        if (!(row >> step)) {
            error = "bad data row: " + line;
            return false;
        }
        std::vector<double> values;
        values.reserve(g.columns.size());
        double v = 0.;
        while (row >> v) values.push_back(v);
        if (values.size() != g.columns.size()) {
            error = "row " + std::to_string(step) + " has " + std::to_string(values.size()) +
                    " values, expected " + std::to_string(g.columns.size());
            return false;
        }
        if (!g.steps.empty() && step != g.steps.back() + g.step_gap) {
            error = "step gap: " + std::to_string(g.steps.back()) + " then " + std::to_string(step) +
                    " (declared step_gap = " + std::to_string(g.step_gap) + ")";
            return false;
        }
        g.steps.push_back(step);
        g.values.push_back(std::move(values));
    }
    if (g.columns.empty()) { error = "no '# columns:' line in " + path; return false; }
    if (g.values.empty()) { error = "no data rows in " + path; return false; }
    return true;
}

struct Mismatch {
    int step;
    std::string column;
    double got;
    double want;
    double tolerance;
};

struct Comparison {
    bool ok{true};
    double worst_excess{0.};  // max over elements of |d| / (atol + rtol|golden|); <=1 means pass
    double worst_abs{0.};
    double worst_rel{0.};
    int worst_step{0};
    std::string worst_column;
    int rows{0};
    std::vector<Mismatch> failures;  // capped at 10 so a broken build does not flood ctest
};

// Compares `actual` (one row per step, aligned with golden.steps and golden.columns) against `g`.
inline Comparison Compare(const Golden& g, const std::vector<std::vector<double>>& actual) {
    Comparison c;
    if (actual.size() != g.values.size()) {
        c.ok = false;
        c.failures.push_back({0, "<rows>", static_cast<double>(actual.size()),
                              static_cast<double>(g.values.size()), 0.});
        return c;
    }
    c.rows = static_cast<int>(actual.size());
    for (std::size_t r = 0; r < actual.size(); ++r) {
        if (actual[r].size() != g.columns.size()) {
            c.ok = false;
            c.failures.push_back({g.steps[r], "<columns>", static_cast<double>(actual[r].size()),
                                  static_cast<double>(g.columns.size()), 0.});
            return c;
        }
        for (std::size_t k = 0; k < g.columns.size(); ++k) {
            const double want = g.values[r][k];
            const double got = actual[r][k];
            const double diff = std::abs(got - want);
            const double tol = g.atol + g.rtol * std::abs(want);
            const double excess = diff / tol;
            if (diff > c.worst_abs) c.worst_abs = diff;
            if (want != 0. && diff / std::abs(want) > c.worst_rel) c.worst_rel = diff / std::abs(want);
            if (excess > c.worst_excess) {
                c.worst_excess = excess;
                c.worst_step = g.steps[r];
                c.worst_column = g.columns[k];
            }
            if (diff > tol) {
                c.ok = false;
                if (c.failures.size() < 10)
                    c.failures.push_back({g.steps[r], g.columns[k], got, want, tol});
            }
        }
    }
    return c;
}

// Prints the standard two-line report and the first failures. Returns the process exit code.
inline int Report(const std::string& label, const Golden& g, const Comparison& c) {
    std::printf(
        "%s: %d steps x %zu columns vs kynema-fmb golden (atol=%.1e rtol=%.1e)\n"
        "  worst |d|=%.3e  worst rel=%.3e  worst ratio-to-tol=%.3f at step %d (%s)\n",
        label.c_str(), c.rows, g.columns.size(), g.atol, g.rtol, c.worst_abs, c.worst_rel,
        c.worst_excess, c.worst_step, c.worst_column.c_str());
    for (const auto& f : c.failures) {
        std::printf("  FAIL step %d %-6s got %+.12e want %+.12e (|d|=%.3e > tol %.3e)\n", f.step,
                    f.column.c_str(), f.got, f.want, std::abs(f.got - f.want), f.tolerance);
    }
    std::printf("  %s\n", c.ok ? "PASS" : "FAIL");
    return c.ok ? 0 : 1;
}

}  // namespace gebt::xval
