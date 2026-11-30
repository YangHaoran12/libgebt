// A revolute hinge with a free rotational DOF is singular under pure static load -- the angle
// about the hinge axis is undetermined. Give it something to react against (inertia in a
// dynamic step, or a load that the hinge must carry) and it becomes well posed.
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <vector>
#include <Eigen/Dense>
#include "gebt/model/model.hpp"
#include "gebt/elements/beams.hpp"
#include "gebt/solver/assembler.hpp"
#include "gebt/state/integrator.hpp"
#include "gebt/step/step.hpp"
using namespace gebt;
static Mat6 Sm(){ Mat6 M=Mat6::Zero(); M(0,0)=M(1,1)=M(2,2)=1.0; M(3,3)=0.1; M(4,4)=0.05; M(5,5)=0.05; return M; }
static Mat6 Sc(){ Mat6 C=Mat6::Zero(); C(0,0)=1e4;C(1,1)=1e4;C(2,2)=1e4;C(3,3)=1e3;C(4,4)=1e3;C(5,5)=1e3; return C; }

int main(){
  // (a) STATIC with a revolute hinge: singular, as expected
  // (b) DYNAMIC with the same hinge: the inertia of the free rotation makes it well posed
  bool ok = true;
  for (int dyn=0; dyn<2; ++dyn) {
    Model m; m.gravity={0,0,0};
    Mat6 M=Sm(), C=Sc();
    Node hub; hub.s=0.; hub.x0=Vec3::Zero(); auto hub_id=m.AddNode(hub);
    m.AddFixedBC(hub_id);
    std::vector<std::uint32_t> ids;
    for(int i=0;i<5;++i){ Node n; n.s=i*0.25; n.x0=Vec3{2.*i,0,0}; ids.push_back(m.AddNode(n)); }
    BeamElement e; e.node_ids=ids;
    e.sections.push_back(BeamSection{0.,M,C}); e.sections.push_back(BeamSection{1.,M,C});
    e.quadrature={{-.5,1.},{.5,1.}}; m.AddBeamElement(e);
    m.AddRevoluteJoint(hub_id, ids.front(), Vec3{1.,0.,0.}, nullptr);   // free to spin about x
    m.Finalize();
    elements::Beams beams; beams.Build(m);
    State s; s.InitFromModel(m);
    std::vector<double> lam(m.Layout().n_constraint_dofs,0.);
    s.f[ids.back()](2)=1e3;                       // transverse force, the hinge must carry it
    auto p=StepParameters::FromRhoInf(dyn==1, 20, 1e-3, 1.0, 1e-11, 1e-9);
    auto r=step::Step(m,beams,m.SparsityPattern(),s,lam,p);
    std::printf("%s revolute: conv=%d iters=%2d lf=%.3f  tip uz=%+.6e\n",
      dyn?"DYNAMIC ":"STATIC ", (int)r.converged,r.iterations,r.load_factor,s.u[ids.back()](2));
    // A revolute hinge leaves the angle about its own axis undetermined, so a purely static
    // solve is singular -- the matrix has a one-dimensional null space and the LU must fail.
    // With inertia (a dynamic step) the same model is well posed and must converge.
    if (dyn && !r.converged) { std::printf("  dynamic revolute joint must converge\n"); ok = false; }
    if (!dyn && r.converged) { std::printf("  static revolute joint should be singular\n"); ok = false; }
  }
  return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
