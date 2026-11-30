#pragma once
// Umbrella header for the libgebt public API.
//
// Include this and nothing else to drive a beam simulation. The three tiers:
//
//   tier 1  *Input      (inputs.hpp)   POD aggregates, no behaviour, Eigen-free
//   tier 2  *Builder    (builders.hpp) fluent setters returning *this, own their input by value
//   tier 3  *Interface  (interface.hpp) the facade: owns model/state/multipliers/solver params
//
// and the exchange type NodeData/BodyData (node_data.hpp), on the shared vocabulary in types.hpp.
//
//     #include <gebt/api/gebt.hpp>
//
//     gebt::api::InterfaceBuilder builder;
//     builder.Solution().EnableStaticSolve().SetTolerances(1e-11, 1e-9);
//     builder.Beam().SetElementOrder(14).FixRoot()
//         .AddRefAxisPoint(0., {0., 0., 0.})
//         .AddRefAxisPoint(1., {10., 0., 0.})
//         .AddSection(0., M, C)
//         .AddSection(1., M, C);
//     auto beam = builder.Build();
//     beam.SetTipLoad(2, -moment);
//     if (!beam.Step()) { /* handle non-convergence */ }
//     const auto tip = beam.GetNode(beam.TipNode());
//
// AERODYNAMICS IS ABSENT BY DESIGN -- see the closing note in inputs.hpp for why there is no
// AeroInput/AeroBuilder yet, and where they will attach when the module exists.
//
// Units and conventions are pinned in types.hpp: radians, metres, quaternion [w,x,y,z], section
// 6-vector [axial, shear1, shear2, bend1, bend2, torsion], parametric positions s in [0,1].

#include "gebt/api/builders.hpp"
#include "gebt/api/inputs.hpp"
#include "gebt/api/interface.hpp"
#include "gebt/api/node_data.hpp"
#include "gebt/api/types.hpp"
