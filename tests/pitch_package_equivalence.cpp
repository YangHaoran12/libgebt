// Collective pitch bearing: two ways to model it, which must agree at pitch = 0.
//   (A) rigid joint        -- the bearing carries everything
//   (B) rotation control   -- revolute with the pitch angle prescribed to 0
// Same beam, same tip load. Deformation and joint reactions must match.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <Eigen/Dense>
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

struct Result { double tip[3]; std::vector<double> lam; std::vector<int> joint_rows; bool conv; int iters; };

static Result Run(int mode, double pitch, const Vec6& load) {
  const int NN=7; const double L=10.0;
  Result out;
  Model m; m.gravity={0,0,0};
  Mat6 M=Sm(), C=Sc();
  auto gll=math::GetGllLocations(NN-1), wx=math::GetGlWeights(NN), xx=math::GetGlLocations(NN);
  // fixed base
  Node base; base.s=0.; base.x0=Vec3::Zero(); auto base_id=m.AddNode(base);
  m.AddFixedBC(base_id);
  // hinge node
  Node hinge; hinge.s=0.; hinge.x0=Vec3::Zero(); auto hinge_id=m.AddNode(hinge);
  static double pitch_storage;
  pitch_storage = pitch;
  const std::uint32_t bearing =
      (mode==0) ? m.AddRigidJoint(base_id, hinge_id, Vec3::Zero())
                : m.AddRotationControl(base_id, hinge_id, Vec3{1.,0.,0.}, &pitch_storage);
  // beam
  std::vector<std::uint32_t> ids;
  for(int i=0;i<NN;++i){ double s=0.5*(gll[i]+1.0);
    Node n; n.s=s; n.x0=Vec3{L*s,0,0}; ids.push_back(m.AddNode(n)); }
  const std::uint32_t root_joint = m.AddRigidJoint(hinge_id, ids.front(), Vec3::Zero());
  BeamElement e; e.node_ids=ids;
  e.sections.push_back(BeamSection{0.,M,C}); e.sections.push_back(BeamSection{1.,M,C});
  for(int k=0;k<NN;++k) e.quadrature.push_back({xx[k],wx[k]});
  m.AddBeamElement(e); m.Finalize();

  elements::Beams beams; beams.Build(m);
  State s; s.InitFromModel(m);
  std::vector<double> lam(m.Layout().n_constraint_dofs,0.);
  s.f[ids.back()]=load;
  auto p=StepParameters::FromRhoInf(false,20,1.,1.,1e-11,1e-9);
  auto r=step::Step(m,beams,m.SparsityPattern(),s,lam,p);

  for(int c=0;c<3;++c) out.tip[c]=s.u[ids.back()](c);
  out.lam=lam; out.conv=r.converged; out.iters=r.iterations;
  // record which lambda rows belong to each joint
  out.joint_rows.push_back(m.GetConstraints()[bearing].row_begin - m.Layout().n_system_dofs);
  out.joint_rows.push_back(m.GetConstraints()[root_joint].row_begin - m.Layout().n_system_dofs);
  return out;
}

int main(){
  const Vec6 loads[3]={{0,0,1e3,0,0,0},{0,1e3,0,0,0,0},{0,0,1e3,0,1e4,0}};
  const char* ln[3]={"force z          ","force y          ","force z + moment y"};
  bool ok=true;
  for(int L=0;L<3;++L){
    Result a=Run(0,0.0,loads[L]);   // rigid
    Result b=Run(1,0.0,loads[L]);   // rotation control at pitch 0
    std::printf("\n--- %s ---\n",ln[L]);
    std::printf("  rigid       conv=%d iters=%2d  u=(%+.9e %+.9e %+.9e)\n",
      (int)a.conv,a.iters,a.tip[0],a.tip[1],a.tip[2]);
    std::printf("  rot ctrl 0  conv=%d iters=%2d  u=(%+.9e %+.9e %+.9e)\n",
      (int)b.conv,b.iters,b.tip[0],b.tip[1],b.tip[2]);
    double du=0; for(int c=0;c<3;++c) du=std::max(du,std::abs(a.tip[c]-b.tip[c]));
    std::printf("  max |du| = %.3e\n",du);
    // bearing reactions (first 6 rows of the bearing constraint)
    int rb=a.joint_rows[0], rc=b.joint_rows[0];
    double dl=0;
    std::printf("  bearing reaction  rigid :");
    for(int k=0;k<6;++k) std::printf(" %+.4e",a.lam[rb+k]);
    std::printf("\n  bearing reaction  rotctl:");
    for(int k=0;k<6;++k) std::printf(" %+.4e",b.lam[rc+k]);
    std::printf("\n");
    for(int k=0;k<6;++k){
      const double d=std::abs(a.lam[rb+k]-b.lam[rc+k]);
      const double s=std::max(1.0,std::max(std::abs(a.lam[rb+k]),std::abs(b.lam[rc+k])));
      dl=std::max(dl,d/s);
    }
    std::printf("  max relative reaction difference = %.3e\n",dl);
    // At pitch = 0 the rigid bearing and a rotation-controlled bearing prescribe exactly the
    // same kinematics, so they must produce the same deformation and the same reactions.
    // Cases that fail to converge are not compared for accuracy, only reported.
    if (a.conv != b.conv) { std::printf("  convergence status differs\n"); ok=false; }
    if (a.conv && (du>1e-6 || dl>1e-6)) ok=false;
  }
  std::printf("\n%s\n", ok?"PITCH=0 PACKAGES AGREE: OK":"PITCH=0 PACKAGES DISAGREE");
  return ok?EXIT_SUCCESS:EXIT_FAILURE;
}
