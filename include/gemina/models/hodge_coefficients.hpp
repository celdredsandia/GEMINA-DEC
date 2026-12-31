/**
 * @file hodge_coefficients.hpp
 * @brief Material coefficients of the Hodge Laplacian: physical names, the weights of each degree and the
 *        weighted manufactured forms.
 *
 * A coefficient problem weights the inner product of \f$j\f$-forms by a positive coefficient \f$w_j\f$:
 * \f[ L_w u = w_k^{-1}\delta(w_{k+1} du) + d\big(w_{k-1}^{-1}\delta(w_k u)\big). \f]
 * Users name the coefficients physically (`conductivity`, `density`, `permittivity`, `permeability`,
 * `gauge`); the physics and the degree of the straight form decide which slot (lower \f$w_{k-1}\f$,
 * mass \f$w_k\f$, upper \f$w_{k+1}\f$) each name fills and whether it enters inverted
 * (hodge_physical_slots()). A twisted \f$k\f$-form problem uses the names of its star conjugate, the
 * straight \f$(n-k)\f$-form problem, with reciprocal weights in reverse order. See
 * docs/theory/hodge-laplacian.md.
 */
#pragma once

#include <array>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include <declib/forms/form_type.hpp>
#include <declib/geometry/material.hpp>
#include <declib/operators/derived.hpp>

#include "gemina/core/config.hpp"
#include "gemina/discrete/dec_context.hpp"
#include "gemina/ic/manufactured_form.hpp"
#include "gemina/ic/scalar_field.hpp"

namespace gemina {

/// @brief The physics that names the coefficients.
enum class HodgePhysics {
    None,            ///< No coefficients (all weights 1).
    Diffusion,       ///< `density`, `conductivity`, `gauge`.
    Electromagnetics ///< `permittivity`, `permeability`, `gauge`.
};

/// @brief `none`, `diffusion` or `electromagnetics`.
[[nodiscard]] std::string to_string(HodgePhysics p);

/// @brief Where a physical name enters a straight-form problem: slot, power and tensor reading.
struct HodgeSlot {
    std::string name; ///< Physical name.
    int power = 1;    ///< 1, or -1 if the slot weight is its reciprocal.
    /**
     * @brief How a diagonal tensor acts on the slot, empty where only scalars apply.
     *
     * FieldKind::OneForm when the straight forms of the slot are field intensities (gradients,
     * \f$E\f$), FieldKind::NMinusOneForm when they are fluxes (diffusive flux, \f$D\f$, \f$B\f$). In 2D
     * both are degree 1, so the reading depends on the proxy, not only on the degree.
     */
    std::optional<declib::FieldKind> reading;
};

/// @brief The physical names of the three slots of a straight \f$k_s\f$-form problem.
struct HodgeSlotTable {
    std::optional<HodgeSlot> lower; ///< \f$w_{k_s-1}\f$.
    std::optional<HodgeSlot> mass;  ///< \f$w_{k_s}\f$.
    std::optional<HodgeSlot> upper; ///< \f$w_{k_s+1}\f$.
};

/**
 * @brief The slots of the straight \f$k_s\f$-form problem of @p physics in dimension @p n.
 *
 * | physics | straight \f$k_s\f$ | lower | mass | upper |
 * |---|---|---|---|---|
 * | diffusion | 0 | | `density` | `conductivity` |
 * | diffusion | \f$n-1\f$ (flux, \f$n \ge 2\f$) | `gauge` | 1/`conductivity` | 1/`density` |
 * | diffusion | \f$n\f$ | 1/`conductivity` | 1/`density` | |
 * | electromagnetics | 1 | `gauge` | `permittivity` | 1/`permeability` |
 * | electromagnetics | 2 (\f$n = 3\f$) | `gauge` | 1/`permeability` | |
 * | electromagnetics | 0 (potential) | | | `permittivity` |
 * | electromagnetics | \f$n\f$ | 1/`permittivity` | | |
 *
 * `conductivity`, `permittivity` and `permeability` may be tensors where their slot has a
 * reading (HodgeSlot::reading).
 *
 * @throws Error for a combination with no proxy (diffusion of straight 1-forms in 3D).
 */
[[nodiscard]] HodgeSlotTable hodge_physical_slots(HodgePhysics physics, int n, int ks);

/// @brief The physical names allowed for (physics, n, degree, orientation).
[[nodiscard]] std::vector<std::string> hodge_allowed_names(HodgePhysics physics, int n, int k,
                                                           declib::Orientation o);

/// @brief One physical coefficient: one profile, \f$n\f$ for a diagonal tensor, \f$n(n+1)/2\f$ for a full symmetric one
///        (the upper triangle by rows), or a checkpoint.
struct HodgeCoefficient {
    std::string name;                                       ///< Physical name.
    std::string path;                                       ///< Config path, for errors.
    std::vector<std::shared_ptr<const ScalarField>> fields; ///< Components; empty for a checkpoint.
    std::string file;                                       ///< Checkpoint: the CheckpointFile.
    std::string dataset;                                    ///< Checkpoint: the 0-form's name in it.
    bool cells = true; ///< Piecewise-constant profiles: one value per cell (else the profile at every point asked for).

    /// @brief True if read from a checkpoint.
    [[nodiscard]] bool checkpoint() const noexcept { return !file.empty(); }
    /// @brief Number of components (1, \f$n\f$ or \f$n(n+1)/2\f$; 0 for a checkpoint).
    [[nodiscard]] int components() const noexcept { return static_cast<int>(fields.size()); }
    /// @brief True if every component knows its derivatives (constant, sine).
    [[nodiscard]] bool smooth() const;
    /// @brief True if every component is a constant.
    [[nodiscard]] bool constant() const;
    /// @brief True for a full tensor in dimension @p n with an off-diagonal entry that is not the constant 0.
    [[nodiscard]] bool couples_axes(int n) const;
};

/**
 * @brief The `model.coefficients` block of `hodge-laplacian`.
 *
 * ```yaml
 * coefficients:
 *   physics: diffusion             # diffusion | electromagnetics
 *   average: layered               # point | arithmetic | harmonic | layered (DecLib++ CoefficientAverage)
 *   allow_misaligned: false        # accept layer and step interfaces off the grid planes
 *   conductivity: 2                # a number, a profile block, a list of n (diagonal tensor) or of n(n+1)/2
 *                                  # (symmetric tensor, upper triangle by rows: [K11, K12, K22] in 2D), or
 *   density: {shape: sine, background: 1.5, amplitude: 0.5, wavenumbers: [1, 1], phase: [0.3, 0.7]}
 *   gauge: {checkpoint: coefficient.h5, dataset: gauge}
 * ```
 */
struct HodgeCoefficients {
    HodgePhysics physics = HodgePhysics::None;                                        ///< Names in use.
    std::map<std::string, HodgeCoefficient> by_name;                                  ///< Per physical name.
    declib::CoefficientAverage average = declib::CoefficientAverage::Layered;         ///< Diamond average.
    std::string path;                                                                 ///< Config path.

    /// @brief Read @p block (null: no coefficients). @throws ConfigError naming the key.
    [[nodiscard]] static HodgeCoefficients read(const Config& block, const DecContext& ctx);
    /// @brief True if no coefficient is given.
    [[nodiscard]] bool empty() const noexcept { return by_name.empty(); }
    /// @brief True if every coefficient is smooth.
    [[nodiscard]] bool smooth() const;
};

/**
 * @brief The DecLib++ Material of @p c on @p ctx's geometry: constant, per cell (piecewise-constant
 *        profiles, unless c.cells is false), from the profile at the quadrature points, or read from its checkpoint (collective).
 */
[[nodiscard]] declib::MaterialPtr coefficient_material(const HodgeCoefficient& c, const DecContext& ctx,
                                                       const declib::MaterialOptions& options = {});

/**
 * @brief The weights \f$w_j\f$ of the solved form of a problem.
 *
 * Built for the solved form type, which differs from the problem's on the Hodge-dual route. Gives the
 * continuum factor of each basis component (for the weighted manufactured forms) and the DecLib++
 * MaterialSet of the mesh (for the operators).
 */
class HodgeWeights {
public:
    /// @brief No weights (all 1).
    HodgeWeights() = default;

    /**
     * @brief The weights of @p coefficients for the problem of @p problem_type solved as @p solved.
     * @throws ConfigError if a name does not enter the problem or a tensor is given where a scalar is required.
     */
    [[nodiscard]] static HodgeWeights build(const HodgeCoefficients& coefficients, int n,
                                            const declib::FormType& problem_type, const declib::FormType& solved);

    /// @brief True if some weight is set.
    [[nodiscard]] bool active() const noexcept { return active_; }
    /// @brief True if every set weight is a scalar constant.
    [[nodiscard]] bool scalar_constant() const;
    /// @brief True if every set weight is smooth.
    [[nodiscard]] bool smooth() const;
    /// @brief True if \f$w_j\f$ is set.
    [[nodiscard]] bool has(int j) const noexcept;
    /// @brief True if \f$w_j\f$ is unset or constant.
    [[nodiscard]] bool constant(int j) const;
    /// @brief The constant value of \f$w_j\f$ (1 if unset); needs a scalar constant.
    [[nodiscard]] Real constant_value(int j) const;
    /// @brief Physical name of \f$w_j\f$ (empty if unset).
    [[nodiscard]] const std::string& name(int j) const noexcept;
    /// @brief Factor of \f$w_j\f$ on the basis component @p mask at @p x, with derivatives (1 if unset).
    ///        @throws Error for a full tensor, whose components are coupled (matrix()).
    [[nodiscard]] ScalarJet factor(int j, unsigned mask, const Real* x) const;
    /// @brief True if \f$w_j\f$ is a full symmetric tensor.
    [[nodiscard]] bool full_tensor(int j) const;
    /**
     * @brief The matrix of \f$w_j\f$ on the basis components of the solved form at @p x (row-major), with derivatives.
     *
     * A tensor \f$K\f$ acts on the vector proxy of the straight form, tangent (OneForm) or normal (NMinusOneForm)
     * to it, so the matrix on components is \f$K\f$, or its inverse for a weight that enters through its reciprocal,
     * with the signs of the basis forms under the Hodge star.
     */
    [[nodiscard]] std::vector<ScalarJet> matrix(int j, const Real* x) const;
    /// @brief DecLib++ materials of the weights (empty when inactive). Collective for checkpoint coefficients.
    [[nodiscard]] declib::MaterialSet materials(const DecContext& ctx) const;
    /**
     * @brief The @p count lowest eigenvalues of \f$L_w\f$ on the solved \f$k\f$-forms of @p box, for weights that are
     *        not scalar constants.
     *
     * Known for diagonal weights that are constant or piecewise constant along one axis (layered_spectrum()), and for
     * constant full tensors on a periodic box (plane_wave_spectrum()). Empty otherwise.
     */
    [[nodiscard]] std::vector<Real> exact_spectrum(const BoxDomain& box, int degree, int count) const;

private:
    struct Entry {
        HodgeCoefficient coef;
        int power = 1;          // effective power in the solved frame
        int straight_power = 1; // power in the straight slot table (-1: in series along the twisted member)
        bool complement = false; // twisted solved form: component mask A <-> straight A^c
        declib::FieldKind reading = declib::FieldKind::OneForm;
    };
    // The entries of w_j on the basis components, from the values of the coefficient's fields.
    [[nodiscard]] std::vector<ScalarJet> matrix_of(const Entry& e, int j, const std::vector<ScalarJet>& fields) const;
    // matrix() without derivatives, for every kind of profile.
    [[nodiscard]] std::vector<Real> values(int j, const Real* x) const;

    int n_ = 0;
    bool active_ = false;
    declib::CoefficientAverage average_ = declib::CoefficientAverage::Layered;
    std::array<std::optional<Entry>, 4> entries_{}; // by solved degree
};

/**
 * @brief A manufactured form with the quantities of the weighted problem.
 *
 * Wraps the exact solved form \f$u\f$ and the weights, and evaluates pointwise, with exact derivatives of
 * \f$u\f$ and of smooth coefficients: \f$\delta_w u = w_{k-1}^{-1}\delta(w_k u)\f$, \f$\star(w_k u)\f$,
 * \f$\star(w_{k+1} du)\f$ and \f$L_w u\f$. Without active weights every function is the ManufacturedForm's
 * own.
 */
class WeightedForm {
public:
    /// @brief Wrap @p u with @p weights.
    WeightedForm(ManufacturedForm u, std::shared_ptr<const HodgeWeights> weights);

    /// @brief The form.
    [[nodiscard]] const ManufacturedForm& form() const noexcept { return u_; }
    /// @brief \f$\delta_w u\f$.
    [[nodiscard]] declib::FormFunction codifferential() const;
    /// @brief \f$\star(w_k u)\f$, the natural data \f$\mathrm{tr}\star_w u\f$.
    [[nodiscard]] declib::FormFunction star() const;
    /// @brief \f$\star(w_{k+1} du)\f$, the natural data \f$\mathrm{tr}\star_w du\f$.
    [[nodiscard]] declib::FormFunction star_d() const;
    /// @brief \f$du\f$.
    [[nodiscard]] declib::FormFunction derivative() const;
    /// @brief \f$d\delta_w u\f$ (needs \f$k \ge 1\f$).
    [[nodiscard]] declib::FormFunction d_codifferential() const;
    /// @brief \f$L_w u\f$.
    [[nodiscard]] declib::FormFunction laplacian() const;

private:
    ManufacturedForm u_;
    std::shared_ptr<const HodgeWeights> w_;
};

/**
 * @brief The exact eigenpairs of the box with scalar constant weights \f$w_{k-1}, w_k, w_{k+1}\f$.
 *
 * Each unweighted eigenspace splits into exact forms (eigenvalue scaled by \f$w_k / w_{k-1}\f$) and
 * coexact forms (scaled by \f$w_{k+1} / w_k\f$); zero modes stay. Returns the first @p count, completed to
 * a whole eigenspace.
 */
[[nodiscard]] std::vector<ExactMode> weighted_exact_modes(const BoxDomain& box, int degree, int count, Real w_lower,
                                                          Real w_mass, Real w_upper);

} // namespace gemina
