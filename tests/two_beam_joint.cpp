// kynema-style two-beam model: two INDEPENDENT beams, joined by a rigid joint between their
// end nodes (each beam keeps its own node at the junction, same position). This is how
// test_rotating_beam.cpp connects blades to the hub -- never by sharing a node.
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <vector>
#include "gebt/model/model.hpp"
#include "gebt/elements/beams.hpp"
#include "gebt/math/quadrature.hpp"
#include "gebt/step/step.hpp"
using namespace gebt;
static Mat6 Sm(){ Mat6 M=Mat6::Zero();
  M(0,0)=M(1,1)=M(2,2)=8.538e-2; M(3,3)=1.4433e-2; M(4,4)=0.4097e-2; M(5,5)=1.0336e-2; return M; }
static Mat6 Sc(){ Mat6 C=Mat6::Zero();
  C(0,0)=1368.17e3; C(1,1)=88.56e3; C(2,2)=38.78e3;
  C(3,3)=16.9600e3; C(3,4)=17.6100e3; C(3,5)=-0.3510e3;
  C(4,3)=17.6100e3; C(4,4)=59.1200e3; C(4,5)=-0.3700e3;
  C(5,3)=-0.3510e3; C(5,4)=-0.3700e3; C(5,5)=141.470e3; return C; }

struct Built { Model m; std::vector<std::uint32_t> ids; };

// One independent beam of length L starting at x0, with its own nodes.
static std::vector<std::uint32_t> AddBeam(Model& m, int NN, double x_start, double L){
  auto gll=math::GetGllLocations(NN-1);
  auto wx=math::GetGlWeights(NN), xx=math::GetGlLocations(NN);
  Mat6 M=Sm(), C=Sc();
  std::vector<std::uint32_t> ids;
  for(int i=0;i<NN;++i){
    double s=0.5*(gll[i]+1.0);
    Node n; n.s=s; n.x0=Vec3{x_start+L*s,0,0}; ids.push_back(m.AddNode(n));
  }
  BeamElement e; e.node_ids=ids;
  e.sections.push_back(BeamSection{0.,M,C}); e.sections.push_back(BeamSection{1.,M,C});
  for(int k=0;k<NN;++k) e.quadrature.push_back({xx[k],wx[k]});
  m.AddBeamElement(e);
  return ids;
}

int main(){
  bool ok = true;
  const int NN=7; const double L=10.0;
  for (double F : {1.0, 10.0, 100.0, 1e3}) {
    Model m; m.gravity={0,0,0};
    auto a=AddBeam(m,NN,0.0,L);          // beam A: x in [0,10]
    auto b=AddBeam(m,NN,L,L);            // beam B: x in [10,20], its own root node at x=10
    m.AddFixedBC(a.front());
    // rigid joint ties A's tip to B's root; offset = x0_target - x0_base = 0 (co-located)
    m.AddRigidJoint(a.back(), b.front(), Vec3::Zero());
    m.Finalize();
    elements::Beams beams; beams.Build(m);
    State s; s.InitFromModel(m);
    std::vector<double> lam(m.Layout().n_constraint_dofs,0.);
    s.f[b.back()](2)=F;
    auto p=StepParameters::FromRhoInf(false,20,1.,1.,1e-11,1e-9);
    auto r=step::Step(m,beams,m.SparsityPattern(),s,lam,p);
    std::printf("F=%8.1f: conv=%d iters=%2d lf=%.4f  tip uz=%+.6e  |lam|=%.3e\n",
      F,(int)r.converged,r.iterations,r.load_factor,s.u[b.back()](2),
      [&]{double n=0;for(double v:lam)n+=v*v;return std::sqrt(n);}());
    if (F <= 100.0 && !r.converged) ok = false;              // must solve up to 100
    if (F <= 10.0 && std::abs(r.load_factor - 1.0) > 1e-9) ok = false;  // full load reached
  }
  return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
