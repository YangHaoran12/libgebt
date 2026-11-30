#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

#include "gebt/elements/beams.hpp"
#include "gebt/model/model.hpp"
#include "gebt/solver/assembler.hpp"
#include "gebt/step/step.hpp"

namespace {

gebt::BeamElement MakeUnitBeam(std::uint32_t first, std::uint32_t last) {
    using namespace gebt;
    BeamElement beam;
    beam.node_ids = {first, last};
    beam.sections = {{0., Mat6::Identity(), Mat6::Identity()},
                     {1., Mat6::Identity(), Mat6::Identity()}};
    const double gauss = 1. / std::sqrt(3.);
    beam.quadrature = {{-gauss, 1.}, {gauss, 1.}};
    return beam;
}

}  // namespace

int fails=0;
void ck(bool ok,const char*n,long got=0){ if(!ok){std::printf("FAIL %s (%ld)\n",n,got);++fails;} }
int main(){
  using namespace gebt;
  // case A: 2 nodes, 1 beam, FixedBC on node 0
  {
    Model m;
    Node n0,n1; n0.s=0; n1.s=1; n1.x0=Vec3{1,0,0};
    m.AddNode(n0); m.AddNode(n1);
    BeamElement b; b.node_ids={0,1}; b.sections.resize(2); b.quadrature={{-1,1},{1,1}};
    m.AddBeamElement(b);
    m.AddFixedBC(0);
    const auto& L = m.Finalize();
    ck(L.n_nodes==2,"A n_nodes",L.n_nodes);
    ck(L.n_system_dofs==12,"A n_system_dofs",L.n_system_dofs);
    ck(L.n_constraint_dofs==6,"A m=6",L.n_constraint_dofs);
    ck(L.n_dofs==18,"A n_dofs",L.n_dofs);
    const auto& sp = m.SparsityPattern();
    ck(sp.col_ind.size()==(size_t)sp.nnz,"A nnz consistent",sp.nnz);
    ck(m.GetConstraints()[0].row_begin==12,"A row_begin=12",m.GetConstraints()[0].row_begin);
    // node 0 rows must contain lambda column 12
    bool found=false;
    for(int k=sp.row_ptr[0];k<sp.row_ptr[1];++k) if(sp.col_ind[k]==12) found=true;
    ck(found,"A node0 row sees lambda col");
    // each row sorted & unique
    bool sorted=true;
    for(int r=0;r<sp.n_dofs;++r) for(int k=sp.row_ptr[r]+1;k<sp.row_ptr[r+1];++k)
      if(sp.col_ind[k]<=sp.col_ind[k-1]) sorted=false;
    ck(sorted,"A cols sorted unique");
    std::printf("A: nnz=%ld\n",sp.nnz);
  }
  // case B: RigidJoint base 0 target 1
  {
    Model m;
    Node n0,n1; n0.s=0; n1.s=1; n1.x0=Vec3{1,0,0};
    m.AddNode(n0); m.AddNode(n1);
    BeamElement b; b.node_ids={0,1}; b.sections.resize(2); b.quadrature={{-1,1},{1,1}};
    m.AddBeamElement(b);
    m.AddRigidJoint(0,1,Vec3::Zero());
    const auto& L = m.Finalize();
    ck(L.n_constraint_dofs==6,"B m=6",L.n_constraint_dofs);
    const auto& sp = m.SparsityPattern();
    // constraint row 12 must have >= 12 columns (target 6 then base 6)
    const int width = sp.row_ptr[13]-sp.row_ptr[12];
    ck(width>=12,"B constraint row width>=12",width);
    std::printf("B: nnz=%ld width=%d\n",sp.nnz,width);
  }
  {
    Model model;
    for (int i = 0; i < 3; ++i) {
      Node node;
      node.s = .5 * i;
      node.x0.x() = i;
      model.AddNode(node);
    }
    model.AddBeamElement(MakeUnitBeam(0, 1));
    model.AddBeamElement(MakeUnitBeam(1, 2));
    const auto& layout = model.Finalize();
    elements::Beams beams;
    beams.Build(model);
    State state;
    state.InitFromModel(model);
    state.f[1](2) = 9.;
    std::vector<double> residual(layout.n_dofs);
    const solver::Assembler assembler(model, model.SparsityPattern());
    assembler.AssembleResidual(beams, state, {}, true, residual);
    ck(std::abs(residual[layout.node_freedom_map[1] + 2] + 9.) < 1e-12,
       "shared node's load contributes once");
  }
  {
    Model model;
    for (int i = 0; i < 3; ++i) model.AddNode(Node{});
    model.AddFixedBC(0);
    model.AddRigidJoint(1, 2, Vec3::Zero());
    const auto& layout = model.Finalize();
    State state;
    state.InitFromModel(model);
    std::vector<double> lambda(layout.n_constraint_dofs);
    lambda[0] = 3.;
    lambda[6] = 7.;
    std::vector<double> residual(layout.n_dofs);
    const solver::Assembler assembler(model, model.SparsityPattern());
    assembler.AssembleResidual(elements::Beams{}, state, lambda, false, residual);
    ck(residual[layout.node_freedom_map[0]] == 3., "fixed node's reaction uses its multiplier");
    ck(residual[layout.node_freedom_map[1]] == -7., "joint base uses its joint's multiplier");
    ck(residual[layout.node_freedom_map[2]] == 7., "joint target uses its joint's multiplier");
  }
  {
    Model model;
    model.AddNode(Node{});
    Node tip;
    tip.s = 1.;
    tip.x0.x() = 1.;
    tip.v0(0) = 2.;
    model.AddNode(tip);
    model.AddBeamElement(MakeUnitBeam(0, 1));
    model.AddFixedBC(0);
    const auto& layout = model.Finalize();
    elements::Beams beams;
    beams.Build(model);
    State state;
    state.InitFromModel(model);
    std::vector<double> lambda;
    const auto params = StepParameters::FromRhoInf(true, 5, .1, 0.);
    const auto result = step::SolveStep(model, beams, model.SparsityPattern(), state, lambda, params);
    ck(result.converged, "axial motion with initial velocity converges");
    // For unit stiffness and mass per unit length, the tip has effective mass 1/3.
    // With beta_prime = 200, its force balance is 200*(u - .2)/3 + u = 0.
    ck(std::abs(state.u[1].x() - .2 * 200. / 203.) < 1e-12,
       "the first dynamic step corrects the predicted axial displacement");
    std::vector<double> residual(layout.n_dofs);
    const solver::Assembler assembler(model, model.SparsityPattern());
    assembler.AssembleResidual(beams, state, lambda, false, residual);
    ck(std::abs(residual[layout.node_freedom_map[1]]) < 1e-10,
       "the first dynamic step balances axial force");
  }
  std::printf(fails==0?"model: ALL OK\n":"model: %d FAILURES\n",fails);
  return fails?1:0;
}
