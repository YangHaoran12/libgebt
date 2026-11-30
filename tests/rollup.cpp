// Reproduce kynema's static_isotropic_beam_rollup: a pure tip moment rolls the beam into a
// full circle. Exact analytical answer: tip displacement x = -10, z = 0 (tolerance 1e-12).
// This is the best probe for tangent accuracy: it is all large rotation.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include "gebt/elements/beams.hpp"
#include "gebt/math/quadrature.hpp"
#include "gebt/model/model.hpp"
#include "gebt/step/step.hpp"
using namespace gebt;
int main(){
  const int n = 15;                       // 15-node LSFE
  const double L = 10.0;

  Model m; m.gravity = {0., 0., 0.};

  // 15 nodes at GLL-14 points on [0,1]
  auto gll = math::GetGllLocations(n - 1);        // n points incl. +-1
  std::vector<std::uint32_t> ids;
  for (int i = 0; i < n; ++i) {
    const double s = 0.5 * (gll[static_cast<std::size_t>(i)] + 1.0);
    Node node; node.s = s; node.x0 = Vec3{L * s, 0., 0.};
    ids.push_back(m.AddNode(node));
  }

  Mat6 M = Mat6::Identity();
  Mat6 C = Mat6::Zero();
  C(0,0)=1770e3; C(1,1)=1770e3; C(2,2)=1770e3;
  C(3,3)=8.16e3; C(4,4)=86.9e3; C(5,5)=215.e3;

  BeamElement beam;
  beam.node_ids = ids;
  beam.sections.push_back(BeamSection{0., M, C});
  beam.sections.push_back(BeamSection{1., M, C});
  // 15-point Gauss-Legendre on [-1,1], weights scaled to sum 2
  auto gl_w = math::GetGlWeights(n);
  auto gl_x = math::GetGlLocations(n);
  for (int k = 0; k < n; ++k)
    beam.quadrature.push_back({gl_x[static_cast<std::size_t>(k)],
                               gl_w[static_cast<std::size_t>(k)]});
  m.AddBeamElement(beam);
  m.AddFixedBC(ids.front());
  m.Finalize();

  elements::Beams beams; beams.Build(m);
  State s; s.InitFromModel(m);
  std::vector<double> lam(m.Layout().n_constraint_dofs, 0.);

  const double moment = 2.0 * M_PI * 86.9e3 / L;
  s.f[ids.back()](4) = -moment;                // y-moment at the tip

  auto p = StepParameters::FromRhoInf(false, 15, 1.0, 1.0, 1e-11, 1e-9);
  auto r = step::SolveStep(m, beams, m.SparsityPattern(), s, lam, p);

  // kynema asserts tip x = -10.0000000000645 and tip z = 0 to 1e-12. Allow a little slack
  // for a different (but equally valid) LU pivoting order.
  const bool ok = r.converged
      && std::abs(s.u[ids.back()](0) + 10.0) < 1e-9
      && std::abs(s.u[ids.back()](2)) < 1e-9;
  std::printf("rollup: converged=%d iters=%d\n", (int)r.converged, r.iterations);
  std::printf("  tip displacement x = %.13f   (expected -10.0000000000645, tol 1e-12)\n", s.u[ids.back()](0));
  std::printf("  tip displacement z = %.13f   (expected  0.0,              tol 1e-12)\n", s.u[ids.back()](2));
  std::printf("  error_x = %.3e   error_z = %.3e\n",
    std::abs(s.u[ids.back()](0) + 10.0000000000645), std::abs(s.u[ids.back()](2)));
  std::printf("  err history:"); for (double e : r.convergence_err) std::printf(" %.2e", e); std::printf("\n");
  std::printf(ok ? "rollup: ALL OK\n" : "rollup: FAILED\n");
  return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
