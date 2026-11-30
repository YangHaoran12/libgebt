// One hub node, N blades radiating from it, each blade root tied to the hub by its own joint.
// This is kynema's blade-to-hub topology (test_rotating_beam.cpp): the hub is a separate node
// co-located with each blade root, and one joint per blade.
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <cstdlib>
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

// A blade of length L starting at the hub position, pointing along `dir`.
static std::vector<std::uint32_t> AddBlade(Model& m,int NN,const Vec3& root,const Vec3& dir,double L){
  auto gll=math::GetGllLocations(NN-1), wx=math::GetGlWeights(NN), xx=math::GetGlLocations(NN);
  Mat6 M=Sm(),C=Sc(); std::vector<std::uint32_t> ids;
  for(int i=0;i<NN;++i){ double s=0.5*(gll[i]+1.0);
    Node n; n.s=s; n.x0=root+dir*(L*s); ids.push_back(m.AddNode(n)); }
  BeamElement e; e.node_ids=ids;
  e.sections.push_back(BeamSection{0.,M,C}); e.sections.push_back(BeamSection{1.,M,C});
  for(int k=0;k<NN;++k) e.quadrature.push_back({xx[k],wx[k]});
  m.AddBeamElement(e); return ids;
}

int main(){
  bool ok = true; double ref = 0.;
  const int NN=7; const double L=10.0;
  for (int nblade : {1,2,3,4}) {
    Model m; m.gravity={0,0,0};
    // hub node, fixed
    Node hub; hub.s=0.; hub.x0=Vec3::Zero();
    auto hub_id=m.AddNode(hub);
    m.AddFixedBC(hub_id);
    std::vector<std::uint32_t> tips;
    for(int b=0;b<nblade;++b){
      const double ang=2.0*M_PI*b/nblade;
      const Vec3 dir{std::cos(ang),std::sin(ang),0.};
      auto ids=AddBlade(m,NN,Vec3::Zero(),dir,L);
      // one rigid joint from the hub to this blade's root; both are co-located so offset=0
      m.AddRigidJoint(hub_id, ids.front(), Vec3::Zero());
      tips.push_back(ids.back());
    }
    m.Finalize();
    elements::Beams beams; beams.Build(m);
    State s; s.InitFromModel(m);
    std::vector<double> lam(m.Layout().n_constraint_dofs,0.);
    for(auto t:tips) s.f[t](2)=1.0;      // same tip force on every blade
    auto p=StepParameters::FromRhoInf(false,20,1.,1.,1e-11,1e-9);
    auto r=step::Step(m,beams,m.SparsityPattern(),s,lam,p);
    double lmax=0; for(double v:lam) lmax=std::max(lmax,std::abs(v));
    std::printf("%d blade(s): conv=%d iters=%2d lf=%.3f  uz(tip0)=%+.6e  max|lam|=%.4e\n",
      nblade,(int)r.converged,r.iterations,r.load_factor,s.u[tips[0]](2),lmax);
    if (!r.converged) ok = false;
    // Symmetric blades under identical tip loads must all deflect identically, and the answer
    // must not depend on how many blades share the hub.
    if (nblade == 1) ref = s.u[tips[0]](2);
    else if (std::abs(s.u[tips[0]](2) - ref) > 1e-12) {
      std::printf("  MISMATCH: blade count changed the answer (%.6e vs %.6e)\n",
                  s.u[tips[0]](2), ref);
      ok = false;
    }
  }
  return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
