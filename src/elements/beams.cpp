// Element view construction. kynema-fmb counterpart: src/elements/beams/create_beams.hpp
// and populate_element_views.hpp, minus the Kokkos views and minus the setup-time
// InterpolateToQuadraturePoints call (which reads uninitialised data upstream; see the
// porting report, pitfall 7 — quadrature-point state is recomputed every evaluation).
#include "gebt/elements/beams.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "gebt/math/quadrature.hpp"

namespace gebt::elements {

void Beams::Build(const Model& model) {
    const auto& model_beams = model.GetBeams();
    const auto& nodes = model.GetNodes();
    const auto& layout = model.Layout();

    n_elems = static_cast<int>(model_beams.size());
    elems.assign(static_cast<std::size_t>(n_elems), BeamElementData{});

    for (int e = 0; e < n_elems; ++e) {
        const auto& src = model_beams[static_cast<std::size_t>(e)];
        auto& dst = elems[static_cast<std::size_t>(e)];

        const auto n_local = static_cast<int>(src.node_ids.size());
        const auto n_qp = static_cast<int>(src.quadrature.size());
        if (n_local < 2) throw std::invalid_argument("beam element needs >= 2 nodes");
        if (n_qp < 1) throw std::invalid_argument("beam element needs >= 1 quadrature point");

        dst.n_nodes = n_local;
        dst.n_qps = n_qp;
        dst.mu = src.mu;
        dst.gravity = Vec3{model.gravity[0], model.gravity[1], model.gravity[2]};

        dst.node_state_index.resize(n_local);
        dst.node_freedom_table.resize(n_local);
        dst.node_x0.resize(n_local);
        dst.node_r0.resize(n_local);
        dst.node_u.resize(n_local);
        dst.node_r.resize(n_local);
        dst.node_u_dot.resize(n_local);
        dst.node_u_ddot.resize(n_local);
        dst.node_FX.assign(n_local, Vec6::Zero());

        // Node data. Freedom base comes from the finalised layout when available;
        // otherwise fall back to the contiguous 6-per-node numbering.
        const bool finalised = model.IsFinalized();
        for (int i = 0; i < n_local; ++i) {
            const auto id = src.node_ids[static_cast<std::size_t>(i)];
            if (id >= nodes.size()) throw std::out_of_range("beam references unknown node");
            const auto& n = nodes[id];
            dst.node_state_index[i] = static_cast<int>(id);
            dst.node_freedom_table[i] =
                finalised ? layout.node_freedom_map[id] : 6 * static_cast<int>(id);
            dst.node_x0[i] = n.x0;
            dst.node_r0[i] = n.q0;
            dst.node_u[i] = n.u0;
            dst.node_r[i] = n.qu0;
            dst.node_u_dot[i] = n.v0;
            dst.node_u_ddot[i] = n.vd0;
        }

        // Quadrature.
        dst.qp_weight.resize(n_qp);
        dst.qp_jacobian.resize(n_qp);
        dst.qp_Mstar.resize(n_qp);
        dst.qp_Cstar.resize(n_qp);
        dst.qp_x0_prime.resize(n_qp);
        for (int k = 0; k < n_qp; ++k) dst.qp_weight[k] = src.quadrature[static_cast<std::size_t>(k)][1];

        // Node parametric positions mapped to [-1, 1] (kynema-fmb MapNodePositions).
        std::vector<double> node_xi(n_local);
        for (int i = 0; i < n_local; ++i) node_xi[i] = 2. * nodes[src.node_ids[i]].s - 1.;

        // Shape functions and derivatives, [local_node][qp].
        dst.shape_interp.assign(n_local, std::vector<double>(n_qp, 0.));
        dst.shape_deriv.assign(n_local, std::vector<double>(n_qp, 0.));
        std::vector<double> w;
        for (int k = 0; k < n_qp; ++k) {
            const double xi = src.quadrature[static_cast<std::size_t>(k)][0];
            math::LagrangeInterpWeights(xi, node_xi, w);
            for (int i = 0; i < n_local; ++i) dst.shape_interp[i][k] = w[i];
            math::LagrangeDerivWeights(xi, node_xi, w);
            for (int i = 0; i < n_local; ++i) dst.shape_deriv[i][k] = w[i];
        }

        // Jacobian and unit tangent of the reference line at each qp
        // (kynema-fmb calculate_jacobian.hpp:35-76). Note qp_x0_prime is the UNIT
        // tangent, not the derivative.
        for (int k = 0; k < n_qp; ++k) {
            Vec3 pos_deriv = Vec3::Zero();
            for (int i = 0; i < n_local; ++i) pos_deriv += dst.shape_deriv[i][k] * dst.node_x0[i];
            const double jac = pos_deriv.norm();
            if (jac <= 0.) throw std::runtime_error("degenerate beam element: zero jacobian");
            dst.qp_jacobian[k] = jac;
            dst.qp_x0_prime[k] = pos_deriv / jac;
        }

        // Section mass/stiffness linearly interpolated from the user sections
        // (kynema-fmb PopulateQPMstar / PopulateQPCstar, populate_element_views.hpp:90-141).
        const auto n_sec = static_cast<int>(src.sections.size());
        if (n_sec < 1) throw std::invalid_argument("beam element needs >= 1 section");
        std::vector<double> section_xi(n_sec);
        for (int i = 0; i < n_sec; ++i) section_xi[i] = 2. * src.sections[i].s - 1.;
        for (int k = 0; k < n_qp; ++k) {
            const double xi = src.quadrature[static_cast<std::size_t>(k)][0];
            math::LinearInterpWeights(xi, section_xi, w);
            Mat6 Mk = Mat6::Zero();
            Mat6 Ck = Mat6::Zero();
            for (int i = 0; i < n_sec; ++i) {
                Mk += w[i] * src.sections[i].M_star;
                Ck += w[i] * src.sections[i].C_star;
            }
            dst.qp_Mstar[k] = Mk;
            dst.qp_Cstar[k] = Ck;
        }

        dst.residual.assign(n_local, Vec6::Zero());
        dst.system_matrix.assign(static_cast<std::size_t>(n_local) * n_local, Mat6::Zero());
    }
}

}  // namespace gebt::elements
