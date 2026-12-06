/**
 * @file maxwell.hpp
 * @brief The Maxwell Hamiltonian of linear media, with perfectly conducting walls.
 */
#pragma once

#include <memory>

#include "gemina/ic/scalar_field.hpp"
#include "gemina/system/functional.hpp"

namespace gemina {

/**
 * @brief `maxwell`: H = 1/2 <D, P star_{1/eps} D> + 1/2 <B, star_{1/mu} B>.
 *
 * E = dH/dD = P star_{1/eps} D (straight 1-form) and H = dH/dB = star_{1/mu} B
 * (twisted 1-form), with DecLib++'s material Hodge stars. P zeroes E on the
 * boundary edges of the non-periodic axes, which makes those walls perfect
 * electric conductors (tangential E = 0). The same mask is the constraint
 * (constrain()) that keeps D zero on the wall edges, so the system advances
 * with P J P, which stays skew: energy is still conserved exactly. Walls need
 * `mesh.grid_mapping: straight-on-primal` (the Yee layout), where E lives on
 * primal edges and D on their dual faces.
 *
 * YAML: `epsilon` and `mu` (default 1), each a number or a scalar profile
 * block (see make_scalar_field()) for a spatially varying medium.
 *
 * Initial conditions supply the physical fields `E` and `H`; the
 * Hamiltonian discretizes D = eps E and B = mu H as face fluxes. An exact
 * solution of the initial condition is used for errors only in a uniform
 * medium.
 *
 * Statistics: `electric_energy`, `magnetic_energy`.
 */
class MaxwellHamiltonian final : public Hamiltonian {
public:
    /// @brief Build from the `hamiltonian` block. @throws ConfigError unless dim is 3.
    MaxwellHamiltonian(std::shared_ptr<const DecContext> ctx, const Config& block);
    ~MaxwellHamiltonian() override;

    [[nodiscard]] std::vector<std::string> required_variables() const override { return {"D", "B"}; }
    void bind(const VariableSet& vars) override;
    [[nodiscard]] Real value(const State& x) const override;
    void gradient(const State& x, Gradient& g) const override;
    [[nodiscard]] int polynomial_degree() const override { return 2; }
    void statistics(const State& x, StatsRow& row) const override;
    [[nodiscard]] Real max_wavespeed(const State& x) const override;
    [[nodiscard]] bool separable(const std::vector<std::size_t>& group) const override;
    void partial_gradient(const State& x, const std::vector<std::size_t>& vars, Gradient& g) const override;
    bool discretize(std::size_t var, const InitialCondition& ic, Real t, declib::Form& out) const override;

    /// @brief True when some axis has perfectly conducting walls.
    [[nodiscard]] bool has_walls() const noexcept { return projection_ != nullptr; }
    /// @brief Zero D (and its gradient E) on the wall edges.
    void constrain(declib::MultiForm& v, const std::vector<std::size_t>& vars) const override;

private:
    struct Coefficient {
        Real value = 1;
        std::unique_ptr<ScalarField> profile;
        [[nodiscard]] Real operator()(std::span<const Real> x) const { return profile ? (*profile)(x) : value; }
    };
    Coefficient read_coefficient(const Config& block, const std::string& key) const;
    std::shared_ptr<const declib::Material> material(const Coefficient& c) const;
    void electric(const State& x, declib::Form& E) const;
    void magnetic(const State& x, declib::Form& H) const;

    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    Coefficient eps_, mu_;
    std::size_t iD_ = 0, iB_ = 0;
    declib::OpPtr starE_, starH_, projection_;
    std::shared_ptr<const declib::TopologicalPairing> pairD_, pairB_;
    std::unique_ptr<declib::Form> E_, H_;
    std::unique_ptr<declib::Form> wall_mask_; // 0 on wall edges, 1 elsewhere (layout shared by D and E)
    Real speed_ = 1;
};

} // namespace gemina
