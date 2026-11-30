// When is a bare revolute joint singular in a static solve? Vary
//   - the hinge axis relative to the beam axis
//   - rigid vs revolute
//   - the applied load direction
// and report the KKT rank defect.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <Eigen/Dense>
#include "gebt/model/model.hpp"
#include "gebt/elements/beams.hpp"
#include "gebt/math/quadrature.hpp"
#include "gebt/solver/assembler.hpp"
#include "gebt/state/integrator.hpp"
using namespace gebt;
static Mat6 Sm(){ Mat6 M=Mat6::Zero();
  M(0,0)=M(1,1)=M(2,2)=8.538e-2; M(3,3)=1.4433e-2; M(4,4)=0.4097e-2; M(5,5)=1.0336e-2; return M; }
static Mat6 Sc(){ Mat6 C=Mat6::Zero();
  C(0,0)=1368.17e3; C(1,1)=88.56e3; C(2,2)=38.78e3;
  C(3,3)=16.9600e3; C(3,4)=17.6100e3; C(3,5)=-0.3510e3;
  C(4,3)=17.6100e3; C(4,4)=59.1200e3; C(4,5)=-0.3700e3;
  C(5,3)=-0.3510e3; C(5,4)=-0.3700e3; C(5,5)=141.470e3; return C; }

static int Defect(const Vec3& axis, int mode, const Vec6& tipLoad) {
  const int NN=7; const double L=10.0;
  Model m; m.gravity={0,0,0};
  Mat6 M=Sm(), C=Sc();
  auto gll=math::GetGllLocations(NN-1), wx=math::GetGlWeights(NN), xx=math::GetGlLocations(NN);
  Node base; base.s=0.; base.x0=Vec3::Zero(); auto base_id=m.AddNode(base);
  m.AddFixedBC(base_id);
  Node hinge; hinge.s=0.; hinge.x0=Vec3::Zero(); auto hinge_id=m.AddNode(hinge);
  static double pitch = 0.;
  if (mode==1)      m.AddRigidJoint(base_id, hinge_id, Vec3::Zero());
  else if (mode==2) m.AddRotationControl(base_id, hinge_id, axis, &pitch);
  else              m.AddRevoluteJoint(base_id, hinge_id, axis, nullptr);
  std::vector<std::uint32_t> ids;
  for(int i=0;i<NN;++i){ double s=0.5*(gll[i]+1.0);
    Node n; n.s=s; n.x0=Vec3{L*s,0,0}; ids.push_back(m.AddNode(n)); }
  m.AddRigidJoint(hinge_id, ids.front(), Vec3::Zero());
  BeamElement e; e.node_ids=ids;
  e.sections.push_back(BeamSection{0.,M,C}); e.sections.push_back(BeamSection{1.,M,C});
  for(int k=0;k<NN;++k) e.quadrature.push_back({xx[k],wx[k]});
  m.AddBeamElement(e); m.Finalize();
  elements::Beams beams; beams.Build(m);
  State s; s.InitFromModel(m);
  s.f[ids.back()] = tipLoad;
  auto p=StepParameters::FromRhoInf(false,20,1.,1.,1e-11,1e-9);
  solver::Assembler as(m,m.SparsityPattern());
  solver::SparseMat A=solver::MakeMatrix(m.SparsityPattern());
  as.AssembleSystemMatrix(beams,s,p,A);
  const int n=(int)A.rows();
  Eigen::MatrixXd D=Eigen::MatrixXd::Zero(n,n);
  for(int k=0;k<A.outerSize();++k) for(solver::SparseMat::InnerIterator it(A,k);it;++it) D(it.row(),it.col())=it.value();
  Eigen::JacobiSVD<Eigen::MatrixXd> svd(D);
  auto sv=svd.singularValues();
  // count singular values below a relative threshold
  const double thr=1e-10*sv(0);
  int def=0; for(int i=0;i<n;++i) if(sv(i)<thr) ++def;
  return def;
}
int main(){
  const Vec3 axes[3]={{1,0,0},{0,1,0},{0,0,1}};
  const char* an[3]={"x (along beam)","y            ","z            "};
  const Vec6 loads[3]={{0,0,1e3,0,0,0},{0,1e3,0,0,0,0},{0,0,0,1e3,0,0}};
  const char* ln[3]={"force z","force y","moment x"};
  std::printf("%-16s %-10s | %-12s %-12s %-12s\n","joint","axis","load","","");
  int worst[3]={0,0,0};
  for (int mode=0; mode<3; ++mode) {
    for (int a=0; a<3; ++a) for (int l=0; l<3; ++l)
      worst[mode]=std::max(worst[mode],Defect(axes[a],mode,loads[l]));
    const char* nm = mode==0?"revolute": mode==1?"rigid":"rotation control";
    std::printf("%-18s worst defect over 9 (axis,load) combos = %d\n", nm, worst[mode]);
  }
  // The rule this library follows:
  //   rigid            -> always full rank
  //   revolute         -> leaves the spin angle undetermined, so the static KKT matrix is
  //                       deficient by exactly one, whatever the axis or the load direction
  //   rotation control -> pins that angle, full rank again
  // A caller who wants a static revolute bearing must therefore either use RotationControl or
  // accept that the angle is not determined by the loads.
  bool ok = true;
  if (worst[0] != 1) { std::printf("revolute should be deficient by 1\n"); ok=false; }
  if (worst[1] != 0) { std::printf("rigid should be full rank\n"); ok=false; }
  if (worst[2] != 0) { std::printf("RotationControl should be full rank\n"); ok=false; }
  std::printf("%s\n", ok?"JOINT RANK RULE: OK":"JOINT RANK RULE: FAILED");
  return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
