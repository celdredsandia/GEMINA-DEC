/**
 * @file heat_step.hpp
 * @brief An implicit step of heat conduction with the internal energy of the maxwell Hamiltonian.
 */
#pragma once

#include <memory>

#include <declib/declib.hpp>

#include "gemina/functionals/maxwell.hpp"

namespace gemina {

class HeatWalls;

/**
 * @brief The step of length h of c |V| T' = -d0^T M d0 phi(T) + q / h, for the temperatures T of the vertices and the heat q that
 *        each takes up during the step.
 *
 * M is a mass matrix of the edges and phi' the conductivity of Fourier's law: phi = kappa T, or C T^2 / 2 and -C / T for the constant
 * coefficients `hat` and `ottinger` of DissipativeEM. The walls are adiabatic, or exchange heat (HeatWalls): then each vertex also takes up
 * q_i - b_i T_i, with the temperature of the end of each stage, and the temperatures that the walls fix stay. The step is SDIRK2 (second order, L-stable), so the
 * temperatures do not swing however large h is; for the diagonal star each stage has a maximum principle. Each
 * stage is found by Newton's method for phi, with positive definite systems solved by conjugate gradients with one cycle of algebraic multigrid
 * (or Jacobi at small steps) as the preconditioner (auxiliary_space_inverse()); Fourier's law takes one such solve. The
 * internal energy changes by the sum of q and of the heat through the walls to round-off.
 */
class HeatStep {
public:
    /// @brief The conductivity phi'(T): C, C T or C / T^2.
    enum class Law { Fourier, Linear, InverseSquare };

    /**
     * @param H    The energy, bound, with an internal energy.
     * @param law  How the conductivity depends on T.
     * @param C    Its coefficient.
     * @param mass M, from the edges to themselves.
     * @param low  A sparse operator that is equivalent to it.
     * @param vertices The space of T.
     * @param walls Walls that exchange heat, bound, or null. Must outlive the step.
     */
    HeatStep(const MaxwellHamiltonian& H, Law law, Real C, const declib::OpPtr& mass, const declib::OpPtr& low, declib::SpacePtr vertices,
             const HeatWalls* walls = nullptr);

    /// @brief The energy that each vertex gains over the step from the entropies @p s, in their layout, with the heat @p q (in that
    ///        layout too). @throws Error when a stage does not converge.
    ///        @p through, if given, takes the heat that enters through the walls at each vertex; at a fixed temperature it is negative for
    ///        what flows into the wall.
    [[nodiscard]] declib::Form gain(const declib::Form& s, const declib::Form& q, Real h, declib::Form* through = nullptr);

private:
    /// Solve c |V| T + tau A phi(T) = R from the guess in @p T.
    void stage(const declib::Form& R, Real tau, declib::Form& T);
    [[nodiscard]] declib::Form potential(const declib::Form& T) const;    // phi
    [[nodiscard]] declib::Form conductivity(const declib::Form& T) const; // phi'

    const MaxwellHamiltonian* H_;
    Law law_;
    Real C_;
    declib::SpacePtr space_;
    declib::OpPtr A_, low_;
    declib::Form capacity_; // c |V|
    const HeatWalls* walls_;
    declib::OpPtr free_, held_; // the projections on the vertices whose temperature the walls leave free, and on the others; null without those
    declib::OpPtr near_;    // the preconditioner for tau_
    Real tau_ = 0;
    long usual_ = 0; // its iterations when new
};

} // namespace gemina
