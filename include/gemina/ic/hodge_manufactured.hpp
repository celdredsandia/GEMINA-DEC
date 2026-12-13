/**
 * @file hodge_manufactured.hpp
 * @brief Manufactured solutions of the Hodge Laplacian on 0-forms: products of cosines in a box.
 */
#pragma once

#include <memory>
#include <vector>

#include "gemina/core/config.hpp"
#include "gemina/discrete/dec_context.hpp"
#include "gemina/ic/initial_condition.hpp"

namespace gemina {

/**
 * @brief \f$u = A \prod_a \cos(\pi m_a (x_a - o_a) / L_a + \phi_a)\f$ in the
 *        box of the mesh, with the source \f$f = -\Delta u = \sum_a (\pi m_a / L_a)^2 u\f$.
 *
 * `initial-conditions.name: hodge-manufactured`, `params`: `modes` (one
 * \f$m_a\f$ per axis; an even integer on a periodic axis; default 1, and 2 on
 * periodic axes), `phases` (\f$\phi_a\f$ in radians, default 0) and
 * `amplitude` (default 1). Fields: the scalars `u` and `source`, and the
 * vector field `grad_u`, the same at every time (the exact solution of the
 * steady problem and of the heat flow it starts). With phase 0 the profile
 * has zero normal derivative on the faces (natural data zero); with phase
 * \f$-\pi/2\f$ and integer \f$m_a\f$ it vanishes on them (essential data zero).
 */
class HodgeManufactured final : public InitialCondition {
public:
    /// @brief Build from the `params` block. @throws ConfigError for bad keys or values.
    HodgeManufactured(std::shared_ptr<const DecContext> ctx, const Config& params);
    ~HodgeManufactured() override;

    [[nodiscard]] const ScalarField* scalar(const std::string& name) const override;
    bool scalar_at(const std::string& name, Real t, InitialCondition::ScalarFunction& f) const override;
    bool vector_field(const std::string& name, Real t, VectorFunction& f) const override;
    [[nodiscard]] bool has_exact_solution() const override { return true; }

    /// @brief \f$u(x)\f$.
    [[nodiscard]] Real value(std::span<const Real> x) const;
    /// @brief \f$\nabla u(x)\f$ into @p g (dim entries).
    void gradient(std::span<const Real> x, std::span<Scalar> g) const;
    /// @brief \f$\sum_a (\pi m_a / L_a)^2\f$, so that \f$-\Delta u = \kappa u\f$.
    [[nodiscard]] Real eigenvalue() const noexcept { return kappa_; }

private:
    struct Field;
    int n_;
    std::vector<Real> k_, phase_, origin_;
    Real amplitude_ = 1, kappa_ = 0;
    std::unique_ptr<Field> u_, f_;
};

} // namespace gemina
