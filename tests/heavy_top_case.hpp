#pragma once
// Shared heavy-top fixture for the two kynema-fmb heavy-top cases.
//
// Both variants are the same rigid body (m = 15, J = diag(0.234375, 0.46875, 0.234375)) at
// (0,1,0), spinning at omega = (0,150,-4.61538), held by a 3-row spherical joint to a fixed ground
// node, under gravity (0,0,-9.81). They differ only in the initial accelerations and the step
// parameters:
//   verification/dynamic_heavy_top.cpp:9-121  -> vd = (0,0,-0.654, -692.307,0,0),
//                                                dt=2e-4, 10000 steps, atol 1e-7/rtol 1e-6, max 15
//   regression/test_heavy_top.cpp:8-83        -> vd = (0,-21.3017325444,-30.9608307692,
//                                                661.3461692307691919,0,0),
//                                                dt=2e-3, 400 steps, atol 1e-5/rtol 1e-3, max 10
#include <cstdint>
#include <vector>

#include "gebt/model/model.hpp"
#include "gebt/state/state.hpp"
#include "gebt/step/step.hpp"

namespace gebt::test {

class HeavyTopCase {
public:
    HeavyTopCase(const Vec6& initial_acceleration, std::size_t max_iter, double dt, double rho_inf,
                 double atol, double rtol) {
        model_.gravity = {0., 0., -9.81};

        Node body;
        body.x0 = Vec3{0., 1., 0.};
        body.v0 = Vec6{4.61538, 0., 0., 0., 150., -4.61538};  // v = omega x x
        body.vd0 = initial_acceleration;
        body_id_ = model_.AddNode(body);

        MassElement mass;
        mass.node = body_id_;
        mass.M_star = Mat6::Zero();
        mass.M_star(0, 0) = mass.M_star(1, 1) = mass.M_star(2, 2) = 15.;
        mass.M_star(3, 3) = 0.234375;
        mass.M_star(4, 4) = 0.46875;
        mass.M_star(5, 5) = 0.234375;
        model_.AddMassElement(mass);

        Node ground;
        ground.x0 = Vec3::Zero();
        ground_id_ = model_.AddNode(ground);

        model_.AddRigidJoint6DOFsTo3DOFs(body_id_, ground_id_);
        // kynema gives the ground a 3-DOF (position-only) signature; a 6-dof fixed node is
        // equivalent here because the spherical joint only reads positions.
        model_.AddFixedBC(ground_id_);

        model_.Finalize();
        state_.InitFromModel(model_);
        lambda_.assign(static_cast<std::size_t>(model_.Layout().n_constraint_dofs), 0.);
        params_ = StepParameters::FromRhoInf(true, max_iter, dt, rho_inf, atol, rtol);
    }

    bool Step() {
        return step::SolveStep(model_, beams_, model_.SparsityPattern(), state_, lambda_, params_)
            .converged;
    }

    std::vector<double> Pose() const {
        std::vector<double> row;
        row.reserve(7);
        for (int k = 0; k < 3; ++k) row.push_back(state_.u[body_id_](k));
        for (int k = 0; k < 4; ++k) row.push_back(state_.r[body_id_](k));
        return row;
    }

private:
    Model model_;
    std::uint32_t body_id_{0};
    std::uint32_t ground_id_{0};
    elements::Beams beams_;  // empty
    State state_;
    std::vector<double> lambda_;
    StepParameters params_{StepParameters::FromRhoInf(true, 1, 1., 0.9)};
};

}  // namespace gebt::test
