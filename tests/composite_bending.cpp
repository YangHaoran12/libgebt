// kynema verification: static_composite_beam_bending
// 15-node LSFE, 15-pt GL, composite (coupled) stiffness, transverse tip force 150.
// Expected: ux=-9.02726627566299e-2, uy=-6.47488486259036e-2, uz=1.22973648292371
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
  const int n = 15; const double L = 10.0;
  Model m; m.gravity = {0.,0.,0.};
  auto gll = math::GetGllLocations(n - 1);
  std::vector<std::uint32_t> ids;
  for (int i = 0; i < n; ++i) {
    const double s = 0.5*(gll[i] + 1.0);
    Node node; node.s = s; node.x0 = Vec3{L*s, 0., 0.};
    ids.push_back(m.AddNode(node));
  }
  Mat6 M = Mat6::Identity();
  Mat6 C = Mat6::Zero();
  C(0,0)=1368.17e3; C(1,1)=88.56e3; C(2,2)=38.78e3;
  C(3,3)=16.9600e3; C(3,4)=17.6100e3; C(3,5)=-0.3510e3;
  C(4,3)=17.6100e3; C(4,4)=59.1200e3; C(4,5)=-0.3700e3;
  C(5,3)=-0.3510e3; C(5,4)=-0.3700e3; C(5,5)=141.470e3;
  BeamElement beam; beam.node_ids = ids;
  beam.sections.push_back(BeamSection{0., M, C});
  beam.sections.push_back(BeamSection{1., M, C});
  auto wx = math::GetGlWeights(n), xx = math::GetGlLocations(n);
  for (int k = 0; k < n; ++k) beam.quadrature.push_back({xx[k], wx[k]});
  m.AddBeamElement(beam); m.AddFixedBC(ids.front()); m.Finalize();

  elements::Beams beams; beams.Build(m);
  State s; s.InitFromModel(m);
  std::vector<double> lam(m.Layout().n_constraint_dofs, 0.);
  s.f[ids.back()](2) = 150.;
  auto p = StepParameters::FromRhoInf(false, 15, 1.0, 1.0, 1e-11, 1e-9);
  auto r = step::SolveStep(m, beams, m.SparsityPattern(), s, lam, p);
  const auto t = ids.back();
  const double ex=-9.02726627566299E-02, ey=-6.47488486259036E-02, ez=1.22973648292371E+00;
  std::printf("composite bending: converged=%d iters=%d\n",(int)r.converged,r.iterations);
  std::printf("  ux=%.14f (want %.14f) err=%.2e\n", s.u[t](0), ex, std::abs(s.u[t](0)-ex));
  std::printf("  uy=%.14f (want %.14f) err=%.2e\n", s.u[t](1), ey, std::abs(s.u[t](1)-ey));
  std::printf("  uz=%.14f (want %.14f) err=%.2e\n", s.u[t](2), ez, std::abs(s.u[t](2)-ez));
  const bool ok = r.converged && std::abs(s.u[t](0)-ex)<1e-9 && std::abs(s.u[t](1)-ey)<1e-9 && std::abs(s.u[t](2)-ez)<1e-9;
  std::printf(ok?"composite: ALL OK\n":"composite: FAILED\n");
  return ok?EXIT_SUCCESS:EXIT_FAILURE;
}
