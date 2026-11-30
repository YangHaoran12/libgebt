// Validate bisection against the model that HAS an exact answer: the circular rollup
// (pure tip moment, analytical tip displacement -10).
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <vector>
#include "gebt/elements/beams.hpp"
#include "gebt/math/quadrature.hpp"
#include "gebt/model/model.hpp"
#include "gebt/step/step.hpp"
using namespace gebt;
int main(){
  const int n=15; const double L=10.0;
  Model m; m.gravity={0.,0.,0.};
  auto gll=math::GetGllLocations(n-1);
  std::vector<std::uint32_t> ids;
  for(int i=0;i<n;++i){ double s=0.5*(gll[i]+1.0);
    Node node; node.s=s; node.x0=Vec3{L*s,0.,0.}; ids.push_back(m.AddNode(node)); }
  Mat6 M=Mat6::Identity(), C=Mat6::Zero();
  C(0,0)=1770e3;C(1,1)=1770e3;C(2,2)=1770e3;C(3,3)=8.16e3;C(4,4)=86.9e3;C(5,5)=215.e3;
  BeamElement e; e.node_ids=ids;
  e.sections.push_back(BeamSection{0.,M,C}); e.sections.push_back(BeamSection{1.,M,C});
  auto wx=math::GetGlWeights(n), xx=math::GetGlLocations(n);
  for(int k=0;k<n;++k) e.quadrature.push_back({xx[k],wx[k]});
  m.AddBeamElement(e); m.AddFixedBC(ids.front()); m.Finalize();
  elements::Beams beams; beams.Build(m);
  State s; s.InitFromModel(m);
  std::vector<double> lam(m.Layout().n_constraint_dofs,0.);
  const double moment=2.0*M_PI*86.9e3/L;
  s.f[ids.back()](4)=-moment;
  // rollup converges at full load with SolveStep; with Step() it must give the SAME answer
  auto p=StepParameters::FromRhoInf(false,15,1.,1.,1e-11,1e-9);
  State s2=s; std::vector<double> lam2=lam;
  auto r1=step::SolveStep(m,beams,m.SparsityPattern(),s,lam,p);
  auto r2=step::Step(m,beams,m.SparsityPattern(),s2,lam2,p);
  std::printf("SolveStep: conv=%d iters=%d uz=%.13f  (want -10.0000000000645)\n",
    (int)r1.converged,r1.iterations,s.u[ids.back()](0));
  std::printf("Step()   : conv=%d iters=%d lf=%.4f uz=%.13f\n",
    (int)r2.converged,r2.iterations,r2.load_factor,s2.u[ids.back()](0));
  std::printf("difference between the two paths: %.3e\n",
    std::abs(s.u[ids.back()](0)-s2.u[ids.back()](0)));
  bool ok=r2.converged && std::abs(s2.u[ids.back()](0)+10.0)<1e-9;

  // A failing bisection must still report how far it got. The rollup above always converges, so
  // it cannot show this, and its bending stiffness is far higher than the cantilever this was
  // measured on. Build the cantilever section explicitly: a 1e4 N*m tip moment there fails at
  // full load and the bisection reaches 0.560364 of it.
  {
    Model c;
    c.gravity = {0., 0., 0.};
    Mat6 Mc = Mat6::Zero();
    Mat6 Cc = Mat6::Zero();
    Mc(0,0)=Mc(1,1)=Mc(2,2)=8.538e-2; Mc(3,3)=1.4433e-2; Mc(4,4)=0.4097e-2; Mc(5,5)=1.0336e-2;
    Cc(0,0)=1368.17e3; Cc(1,1)=88.56e3; Cc(2,2)=38.78e3;
    Cc(3,3)=16.9600e3; Cc(3,4)=17.6100e3; Cc(3,5)=-0.3510e3;
    Cc(4,3)=17.6100e3; Cc(4,4)=59.1200e3; Cc(4,5)=-0.3700e3;
    Cc(5,3)=-0.3510e3; Cc(5,4)=-0.3700e3; Cc(5,5)=141.470e3;
    const auto gll2 = math::GetGllLocations(n - 1);
    std::vector<std::uint32_t> ids2;
    for (int i = 0; i < n; ++i) {
      Node node; node.s = 0.5 * (gll2[i] + 1.0); node.x0 = Vec3{L * node.s, 0., 0.};
      ids2.push_back(c.AddNode(node));
    }
    BeamElement e2; e2.node_ids = ids2;
    e2.sections.push_back(BeamSection{0., Mc, Cc});
    e2.sections.push_back(BeamSection{1., Mc, Cc});
    for (int k = 0; k < n; ++k) e2.quadrature.push_back({xx[k], wx[k]});
    c.AddBeamElement(e2); c.AddFixedBC(ids2.front()); c.Finalize();

    elements::Beams beams2;
    beams2.Build(c);
    State s3;
    s3.InitFromModel(c);
    std::vector<double> lam3(static_cast<std::size_t>(c.Layout().n_constraint_dofs), 0.);
    s3.f[ids2.back()](4) = 1.0e4;                 // pure tip moment about y
    const auto p3 = StepParameters::FromRhoInf(false, 20, 1.0, 1.0, 1e-11, 1e-9);
    const auto r3 = step::Step(c, beams2, c.SparsityPattern(), s3, lam3, p3);
    std::printf("failing case: conv=%d reported load_factor=%.6f\n",
                static_cast<int>(r3.converged), r3.load_factor);
    if (r3.converged) { std::printf("  expected this case to fail at full load\n"); ok = false; }
    if (r3.load_factor >= 1.0) {
      std::printf("  a failed bisection must not report 1.0: it never reached full load\n");
      ok = false;
    }
    if (r3.load_factor <= 0.0) {
      std::printf("  it did converge part of the way, so 0 would discard that\n");
      ok = false;
    }
  }

  std::printf("%s\n", ok?"BISECTION: OK":"BISECTION: FAILED");
  return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
