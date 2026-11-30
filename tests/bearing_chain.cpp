// The kynema topology the user described:
//
//    fixed base node  --revolute-->  hinge node  --rigid-->  beam root
//
// The base is clamped. A revolute joint pins the hinge node to it (one rotation free). A rigid
// joint then carries that hinge to the beam root. This is how test_rotating_beam.cpp builds the
// azimuth/pitch bearings, and it keeps the beam root independent of the base node.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdlib>
#include <vector>
#include <Eigen/Dense>
#include "gebt/model/model.hpp"
#include "gebt/elements/beams.hpp"
#include "gebt/math/quadrature.hpp"
#include "gebt/solver/assembler.hpp"
#include "gebt/state/integrator.hpp"
#include "gebt/step/step.hpp"
using namespace gebt;
static Mat6 Sm(){ Mat6 M=Mat6::Zero();
  M(0,0)=M(1,1)=M(2,2)=8.538e-2; M(3,3)=1.4433e-2; M(4,4)=0.4097e-2; M(5,5)=1.0336e-2; return M; }
static Mat6 Sc(){ Mat6 C=Mat6::Zero();
  C(0,0)=1368.17e3; C(1,1)=88.56e3; C(2,2)=38.78e3;
  C(3,3)=16.9600e3; C(3,4)=17.6100e3; C(3,5)=-0.3510e3;
  C(4,3)=17.6100e3; C(4,4)=59.1200e3; C(4,5)=-0.3700e3;
  C(5,3)=-0.3510e3; C(5,4)=-0.3700e3; C(5,5)=141.470e3; return C; }

// Build the chain: base(revolute)hinge(rigid)beam, beam along `dir` from the hinge.
static void Build(Model& m, int NN, const Vec3& dir, double L, bool dynamic,
                  std::vector<std::uint32_t>& beam_ids, std::uint32_t& hinge_id,
                  double* pitch = nullptr) {
  Mat6 M=Sm(), C=Sc();
  auto gll=math::GetGllLocations(NN-1), wx=math::GetGlWeights(NN), xx=math::GetGlLocations(NN);
  // 1) fixed base node at the origin
  Node base; base.s=0.; base.x0=Vec3::Zero();
  auto base_id=m.AddNode(base);
  m.AddFixedBC(base_id);
  // 2) hinge node, co-located with the base
  Node hinge; hinge.s=0.; hinge.x0=Vec3::Zero();
  hinge_id=m.AddNode(hinge);
  if (pitch == nullptr)
    m.AddRevoluteJoint(base_id, hinge_id, Vec3{1.,0.,0.}, nullptr);   // free to spin about x
  else
    m.AddRotationControl(base_id, hinge_id, Vec3{1.,0.,0.}, pitch);   // angle pinned
  // 3) beam, its root co-located with the hinge, tied by a rigid joint
  for(int i=0;i<NN;++i){ double s=0.5*(gll[i]+1.0);
    Node n; n.s=s; n.x0=dir*(L*s); beam_ids.push_back(m.AddNode(n)); }
  m.AddRigidJoint(hinge_id, beam_ids.front(), Vec3::Zero());
  BeamElement e; e.node_ids=beam_ids;
  e.sections.push_back(BeamSection{0.,M,C}); e.sections.push_back(BeamSection{1.,M,C});
  for(int k=0;k<NN;++k) e.quadrature.push_back({xx[k],wx[k]});
  m.AddBeamElement(e);
}

int main(){
  bool ok = true;
  const int NN=7; const double L=10.0;
  for (int mode=0; mode<3; ++mode) {
    const int dyn = (mode==1) ? 1 : 0;
    const bool use_rc = (mode==2);
    double pitch = 0.0;
    Model m; m.gravity={0,0,0};
    std::vector<std::uint32_t> ids; std::uint32_t hinge;
    Build(m, NN, Vec3{1.,0.,0.}, L, dyn==1, ids, hinge, use_rc ? &pitch : nullptr);
    m.Finalize();
    elements::Beams beams; beams.Build(m);
    State s; s.InitFromModel(m);
    auto p=StepParameters::FromRhoInf(dyn==1,20,dyn?1e-3:1.0,1.0,1e-11,1e-9);
    solver::Assembler as(m,m.SparsityPattern());
    solver::SparseMat A=solver::MakeMatrix(m.SparsityPattern());
    as.AssembleSystemMatrix(beams,s,p,A);
    const int n=(int)A.rows();
    Eigen::MatrixXd D=Eigen::MatrixXd::Zero(n,n);
    for(int k=0;k<A.outerSize();++k) for(solver::SparseMat::InnerIterator it(A,k);it;++it) D(it.row(),it.col())=it.value();
    const int rk=(int)Eigen::FullPivLU<Eigen::MatrixXd>(D).rank();
    std::vector<double> lam(m.Layout().n_constraint_dofs,0.);
    s.f[ids.back()](2)=1e3;
    auto r=step::Step(m,beams,m.SparsityPattern(),s,lam,p);
    std::printf("%s: n=%d rank=%d defect=%d  conv=%d iters=%2d  tip uz=%+.6e\n",
      mode==0?"STATIC  revolute     ": mode==1?"DYNAMIC revolute     ":"STATIC  RotationControl",
      n,rk,n-rk,(int)r.converged,r.iterations,s.u[ids.back()](2));
    // The chain has to solve in every arrangement. A bare revolute joint leaves one rotation
    // undetermined, so the static KKT matrix is rank deficient by one; RotationControl pins that
    // angle and makes it full rank. Assert the ranks, because that is the whole point of the
    // topology: without it the static system is singular even when the LU happens to return.
    if (!r.converged) ok = false;
    if (mode == 0 && n - rk != 1) { std::printf("  bare revolute should be deficient by 1\n"); ok = false; }
    if (mode == 1 && n - rk != 0) { std::printf("  dynamic revolute should be full rank\n"); ok = false; }
    if (mode == 2 && n - rk != 0) { std::printf("  RotationControl must give full rank\n"); ok = false; }
  }
  return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
