/**
 * @file hodge_manufactured.hpp
 * @brief Manufactured solutions of the Hodge Laplacian: products of cosines (0-forms), and k-forms
 *        adapted to the box's boundary conditions.
 */
#pragma once

#include <memory>
#include <vector>

#include "gemina/core/config.hpp"
#include "gemina/discrete/dec_context.hpp"
#include "gemina/ic/initial_condition.hpp"
#include "gemina/ic/manufactured_form.hpp"

namespace gemina {

/**
 * @brief `initial-conditions.name: hodge-manufactured`: an exact steady
 *        solution \f$u\f$ of \f$\Delta u = f\f$ in the box of the mesh
 *        (rectilinear meshes), the same at every time.
 *
 * `params.family`:
 *
 * - `product` (the default): the 0-form \f$u = A \prod_a \cos(\pi m_a (x_a -
 *   o_a) / L_a + \phi_a)\f$, with `modes` (one \f$m_a\f$ per axis; an even
 *   integer on a periodic axis; default 1, and 2 on periodic axes), `phases`
 *   (\f$\phi_a\f$ in radians, default 0) and `amplitude` (default 1). With
 *   phase 0 the normal derivative vanishes on the faces, with phase
 *   \f$-\pi/2\f$ and integer \f$m_a\f$ the profile does.
 * - `trig`: a \f$k\f$-form of any degree, ManufacturedForm::exact_solution()
 *   for the faces' types (`essential` and `natural`), with `boundary_data`:
 *   `inhomogeneous` (the default; each of the four traces \f$\mathrm{tr}\,u\f$,
 *   \f$\mathrm{tr}\,\delta u\f$, \f$\mathrm{tr}\star u\f$,
 *   \f$\mathrm{tr}\star du\f$ is nonzero on its faces) or `homogeneous`.
 *
 * Fields: manufactured_form() for the model; for 0-forms also the scalars
 * `u` and `source` (\f$f = \Delta u\f$) and the vector field `grad_u`.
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
    /// @throws ConfigError for a degree other than 0 with `family: product`.
    [[nodiscard]] std::optional<ManufacturedForm> manufactured_form(int degree) const override;

    /// @brief \f$u(x)\f$ of the 0-form.
    [[nodiscard]] Real value(std::span<const Real> x) const;
    /// @brief \f$\nabla u(x)\f$ of the 0-form into @p g (dim entries).
    void gradient(std::span<const Real> x, std::span<Scalar> g) const;

private:
    struct Field;
    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    bool product_ = true, inhomogeneous_ = true;
    ManufacturedForm u0_{1, 0}, f0_{1, 0}, du0_{1, 1};
    std::unique_ptr<Field> u_, f_;
};

} // namespace gemina
