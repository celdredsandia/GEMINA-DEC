/**
 * @file electric_step.hpp
 * @brief A step of D with a constant source and the losses that are linear in E.
 */
#pragma once

#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include <declib/declib.hpp>

#include "gemina/discrete/conduction_factors.hpp"
#include "gemina/functionals/implicit_field.hpp"
#include "gemina/functionals/maxwell.hpp"

namespace gemina {

class AbsorbingBoundary;

/**
 * @brief The step of length h of D' = a - (M_sigma + K + c C^T M C + G) E: Ohmic conduction, the waves that leave through open faces,
 *        magnetization relaxation and a Hall current.
 *
 * With M_eps and M_sigma the mass matrices of the edges with the energy's star, K that of an AbsorbingBoundary, C the curl, M the
 * mass matrix of the faces and c the coefficient of magnetization relaxation, D and the source a as covectors on the edges,
 * and M_eps E = D.
 *
 * - Without magnetization relaxation, where all these matrices are diagonal, or epsilon and sigma are constant and there is no K,
 *   every dof of D decays at a rate r of its own, and the step is exact or a midpoint rule (conduction_factors()).
 * - Else the midpoint rule is a solve for the mean E of the ends, (M_eps + h/2 (M_sigma + K + c C^T M C)) E = D + h a / 2
 *   (constrained_star(), or ImplicitField with relaxation or a star with `sparse_side: dual`); there is no exact step.
 *
 * G is the skew matrix of a Hall current (HallConductivity), which does no work. It always takes a solve, by GMRES.
 *
 * In both the energy of the field changes by the work of a less the heats int E^T M_sigma E dt and int c (C E)^T M C E dt, and
 * less int E^T K E dt. Edges of conducting walls are left out.
 */
class ElectricStep {
public:
    /// @brief The conductivity of a medium.
    struct Conductor {
        declib::OpPtr mass;                                ///< M_sigma, with the edges' coefficients as its range.
        declib::OpPtr low;                                 ///< That of MaxwellHamiltonian::low_order_star(), for a preconditioner.
        std::function<Real(std::span<const Real>)> sigma;  ///< At a point, for the solve; must outlive the step.
        std::optional<Real> uniform;                       ///< sigma where it is constant.
        bool tensor = false;                               ///< sigma is a tensor, which only the matrices have.
    };

    /**
     * @param ctx  The mesh.
     * @param H    The energy, bound.
     * @param how  Exact or midpoint.
     * @param conductor The medium, or nothing.
     * @param open The open faces, or null. Must outlive the step, as @p ctx and @p H must.
     * @param magnetization The coefficient c of magnetization relaxation, a number.
     * @param relaxation A weight inside the star M of magnetization relaxation, or null.
     * @param relaxation_low That for the sparse star of the preconditioner.
     * @param hall The matrix G of a Hall current, zero on the edges of the walls, or null.
     */
    ElectricStep(const DecContext& ctx, const MaxwellHamiltonian& H, Conduction how, std::optional<Conductor> conductor, const AbsorbingBoundary* open,
                 Real magnetization = 0, declib::MaterialPtr relaxation = nullptr, declib::MaterialPtr relaxation_low = nullptr, declib::OpPtr hall = nullptr);

    /// @brief Why there is no step for these losses, or empty. @p uniform_sigma: no conductor, or a constant sigma.
    [[nodiscard]] static std::string obstacle(const MaxwellHamiltonian& H, Conduction how, bool uniform_sigma, bool open, bool magnetization = false, bool hall = false);

    /// @brief Bring the coefficients to the step size @p h. True when the graphs made from expressions() no longer hold.
    bool prepare(Real h);

    /// @brief D after the step, the heat of each edge (empty without a conductor) and of each face (without magnetization relaxation).
    struct Result {
        declib::Expr D, heat, face_heat;
    };
    /// @brief The step as a graph of D and @p impulse = h a. Its coefficients are new leaves at the end of @p args.
    [[nodiscard]] Result expressions(declib::Expr D, declib::Expr impulse, std::vector<declib::Expr>& args) const;
    /// @brief Append the values of the leaves that expressions() added.
    void append(std::vector<const declib::Form*>& in) const;

    [[nodiscard]] Conduction how() const noexcept { return how_; }
    [[nodiscard]] const AbsorbingBoundary* open() const noexcept { return open_; }

private:
    const DecContext* ctx_;
    const MaxwellHamiltonian* H_;
    Conduction how_;
    std::optional<Conductor> conductor_;
    const AbsorbingBoundary* open_;
    Real magnetization_;
    declib::MaterialPtr relaxation_, relaxation_low_;
    declib::OpPtr hall_;
    declib::OpPtr curl_, face_mass_;       // E -> dE, and M on the faces in their layout
    declib::SpacePtr flux_, edges_;
    declib::OpPtr to_edges_, to_flux_;     // D as a covector on the edges, and back
    Real h_ = 0;
    std::unique_ptr<declib::Form> rate_;   // of each dof, or null: a solve
    std::unique_ptr<declib::Form> heating_; // the part of the rate that heats, over the rate; null: all of it
    std::unique_ptr<ConductionFactors> factors_;
    declib::OpPtr solve_;                  // D + h a / 2 -> the mean E
};

} // namespace gemina
