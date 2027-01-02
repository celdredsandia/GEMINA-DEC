/**
 * @file implicit_field.hpp
 * @brief The field E of an implicit step of Maxwell's equations, as an operator on the flux D.
 */
#pragma once

#include <functional>
#include <memory>
#include <string>

#include <declib/declib.hpp>

#include "gemina/functionals/maxwell.hpp"

namespace gemina {

/**
 * @brief The operator r -> E with (M + Q) E = r, for a mass matrix M of the edges and a positive semidefinite Q: what an implicit
 *        step adds to it, such as h^2 C^T M_mu C of the waves (C the curl), h/2 M_sigma of a conductor or h K of open faces.
 *
 * r is a flux like D, taken as a covector on the edges, and E is zero on the conducting walls. The matrix is symmetric, and so is
 * the operator in the pairing of the two spaces.
 *
 * A skew part (Part::skew) makes the matrix nonsymmetric; then the solver is GMRES.
 *
 * - Where M is sparse (MaxwellHamiltonian::EdgeMass::mass) the system is solved for E by conjugate gradients.
 * - Where its inverse S is (`sparse_side: dual`), it is solved for D = M E, in (1 + Q S) D = r, by GMRES.
 *
 * The preconditioner is one cycle of the auxiliary-space method of hypre (auxiliary_space_inverse()) for the same matrix of
 * the diagonal stars (Whitney forms where the grid is not orthogonal). These are equivalent to any other star cell by cell, so
 * the iterations grow neither with the grid nor with the step. At small steps it is Jacobi, which is cheaper there.
 */
class ImplicitField final : public declib::LinearOperator {
public:
    /// @brief A symmetric operator from the edge values of E to covectors on them, and a sparse one that is equivalent to it.
    struct Part {
        declib::OpPtr op, low;
        declib::OpPtr skew = nullptr; ///< A skew operator besides, such as that of a Hall current, or null. The preconditioner leaves it out.
    };

    /**
     * @param H      The energy, bound: its spaces and walls.
     * @param mass   M.
     * @param rest   Q.
     * @param prefix The options prefix of the solver; that of the preconditioner has `space_` after it.
     */
    ImplicitField(const MaxwellHamiltonian& H, const MaxwellHamiltonian::EdgeMass& mass, const Part& rest, const std::string& prefix);

    [[nodiscard]] const declib::SpacePtr& domain() const override { return maps_.flux; }
    [[nodiscard]] const declib::SpacePtr& range() const override { return maps_.edges; }
    /// @throws Error when the solve does not converge.
    void apply(const declib::Form& r, declib::Form& E) const override;
    void apply_transpose(const declib::Form& y, declib::Form& x) const override;
    [[nodiscard]] Mat assemble(MatType) const override;
    [[nodiscard]] std::string name() const override { return "implicit field"; }

    /// @brief apply() that reports the solve instead of throwing.
    declib::SolveResult solve(const declib::Form& r, declib::Form& E) const;

    /// @brief The maps between D and E that do not depend on a step.
    struct Maps {
        explicit Maps(const MaxwellHamiltonian& H);
        declib::SpacePtr flux, edges;
        declib::OpPtr to_edges, to_flux; ///< D as a covector on the edges, and back.
        declib::OpPtr curl;              ///< E -> dE.
        declib::OpPtr keep;              ///< Zeroes the edges of the walls; null without any.
        /// @brief C^T M C for the map @p star from dE to a dual 1-form.
        [[nodiscard]] declib::OpPtr curl_curl(const declib::OpPtr& star) const;
        /// @brief curl_curl() of both stars of a pair.
        [[nodiscard]] Part curl_curl(const MaxwellHamiltonian::FaceStar& star) const { return {curl_curl(star.star), curl_curl(star.low)}; }
    };
    [[nodiscard]] const Maps& maps() const noexcept { return maps_; }

private:
    Maps maps_;
    declib::OpPtr inverse_; // S off the walls, where the unknown is D
    mutable std::unique_ptr<declib::LinearSolver> krylov_;
    std::function<std::unique_ptr<ImplicitField>()> transposed_; // builds the operator with the other sign of the skew part; null without one
    mutable std::unique_ptr<ImplicitField> mirror_;
};

} // namespace gemina
