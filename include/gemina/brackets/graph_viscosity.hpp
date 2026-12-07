/**
 * @file graph_viscosity.hpp
 * @brief The first-order graph viscosity of Guermond and Popov, as a metric bracket in (rho, m, s).
 */
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "gemina/functionals/thermodynamics.hpp"
#include "gemina/system/bracket.hpp"

namespace gemina {

/**
 * @brief `graph-viscosity`: the identity viscosity of the conservative
 *        variables U = (rho, m, E) on every face, the dissipation of
 *        Guermond and Popov's first-order invariant-domain-preserving scheme,
 *        written as a metric bracket in the state (rho, m, s).
 *
 * On a face f with neighbours i, j the conservative variables diffuse with
 * one coefficient for all of them,
 *
 *     d U_i / dt += |f| / h nu_f (U_j - U_i),   nu_f = c_max h max(lambda_i, lambda_j),
 *
 * lambda = |u| + c (Rusanov's local wave speed; `c_max` default 0.5 makes
 * nu_f / h half the largest wave speed). In the state's own variables rho and
 * m change by these fluxes and s by the chain rule,
 *
 *     ds_i/dt = v_i . dU_i/dt,   v = ds/dU = (-B_rho, -u, 1) / T,
 *
 * the entropy variables. Because s(U) is concave, v_i . (U_j - U_i) >= s_j - s_i:
 * the entropy density gains at least what the same identity viscosity
 * applied to s would give it. That is the property the invariant-domain
 * argument needs (see docs/theory/invariant-domains.md).
 *
 * Bracket form. With w(a) = (a_rho - B_rho a_s / T, a_m - u a_s / T, a_s / T),
 * the gradient of a functional in the coordinates U (cell by cell, at the
 * frozen B_rho, u, T), the bracket is
 *
 *     (A, G) = sum_f [w(dA)]_f . L_f [w(dG)]_f,   L_f = W_f [U]_f [U]_f^T / (-[v]_f . [U]_f),
 *
 * W_f = |f| / h nu_f, a symmetric positive semidefinite rank-one matrix per
 * face with L_f [v]_f = -W_f [U]_f, so the entropy gradient reproduces the
 * identity viscosity. -[v] . [U] > 0 for any two distinct admissible states by
 * strict concavity. w(dH) = (0, 0, 1) on every cell, so every force vanishes on
 * dH and energy is conserved exactly; the energy flux of a face is W_f [E]_f.
 * L_f, nu_f and the cell values are frozen in prepare(). Boundary faces carry
 * no flux.
 *
 * Needs a fluid Hamiltonian (`compressible-euler`), the `lie-poisson`
 * momentum m and `twisted-on-primal`.
 *
 * YAML: `c_max` (default 0.5).
 *
 * Statistics: `max_viscosity` (the largest nu_f of the last application).
 */
class GraphViscosity final : public MetricBracket {
public:
    /// @brief Build from the bracket block. @throws ConfigError on bad keys or values.
    GraphViscosity(std::shared_ptr<const DecContext> ctx, const Config& block);
    ~GraphViscosity() override;

    [[nodiscard]] std::string name() const override { return "graph-viscosity"; }
    void bind(const VariableSet& vars, const Hamiltonian& H) override;
    void prepare(const State& x, const Gradient& dH, const State& poisson) const override;
    void apply(const State& x, const Gradient& dH, const Gradient& dS, State& xdot) const override;
    void statistics(const State& x, StatsRow& row) const override;

private:
    struct Ops;
    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    Real c_max_ = 0.5;
    const FluidHamiltonian* fluid_ = nullptr;
    std::size_t im_ = 0, irho_ = 0, is_ = 0;
    std::unique_ptr<Ops> ops_;
    mutable Real max_nu_ = 0;
};

} // namespace gemina
