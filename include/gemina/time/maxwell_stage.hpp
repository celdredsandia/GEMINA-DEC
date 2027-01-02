/**
 * @file maxwell_stage.hpp
 * @brief The implicit stages of Maxwell's equations as one positive definite solve for E.
 */
#pragma once

#include <memory>

#include <declib/declib.hpp>

#include "gemina/functionals/implicit_field.hpp"
#include "gemina/system/metriplectic.hpp"

namespace gemina {

class AbsorbingBoundary;

/**
 * @brief Solves Y - h F(t, Y) = R for the `maxwell` energy with the `born-infeld` bracket and any Hodge star.
 *
 * With the mass matrices M_eps and M_mu of the energy, C the curl of the edge values of E and K the admittance of the open
 * faces (AbsorbingBoundary), the stage D = R_D + h (C^T M_mu B - K E), B = R_B - h C E, M_eps E = D is
 *
 *     (M_eps + h^2 C^T M_mu C + h K) E = R_D + h C^T M_mu R_B,
 *
 * on the edges off the conducting walls. Then B and D follow from their own equations, so that div B and the charge keep to
 * round-off whatever the tolerance.
 *
 * ImplicitField solves it, without the E of a D, which is a solve of its own for many stars. PETSc options: prefix `time_` for
 * the solver, `time_space_` for the preconditioner.
 */
class MaxwellStage {
public:
    /// @brief The stage solver for @p system, or null unless it advances `maxwell` without a metric bracket, with sources that depend on the time alone.
    [[nodiscard]] static std::unique_ptr<MaxwellStage> create(const System& system);

    /// @brief Solve Y - h F(t, Y) = R. The forcings and incoming waves may depend on @p t alone.
    declib::SolveResult solve(Real t, Real h, const State& R, State& Y);

    /// @brief The number of operators built: one for each new h.
    [[nodiscard]] long assemblies() const noexcept { return assemblies_; }

private:
    MaxwellStage(const System& system, const MetriplecticSystem& model, const MaxwellHamiltonian& H, const AbsorbingBoundary* open);
    void prepare(Real h);

    const System* system_;
    const MaxwellHamiltonian* H_;
    const AbsorbingBoundary* open_;
    std::size_t iD_, iB_;
    ImplicitField::Maps maps_;
    declib::OpPtr back_; // B -> dH(B) off the walls, the tendency of D
    Real h_ = 0;
    std::unique_ptr<ImplicitField> field_;
    std::unique_ptr<State> f_, zero_;
    std::unique_ptr<declib::Form> E_;
    long assemblies_ = 0;
};

} // namespace gemina
