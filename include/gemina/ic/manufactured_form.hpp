/**
 * @file manufactured_form.hpp
 * @brief Smooth k-forms with exact \f$d\f$, \f$\delta\f$, \f$\star\f$ and \f$\Delta\f$ in a box, and the exact
 *        spectra of the Hodge Laplacian there.
 *
 * A ManufacturedForm is a \f$k\f$-form on \f$\mathbb{R}^n\f$ whose components
 * in the basis \f$dx^A\f$ are sums of separable trigonometric terms
 * \f$a \prod_{j<n} \sin(\omega_j (x_j - o_j) + \varphi_j)\f$, with \f$o\f$
 * the box's origin. The class is closed under partial derivatives, so
 * \f$d\f$, \f$\delta\f$, \f$\star\f$ and \f$\Delta = d\delta + \delta d\f$
 * are exact, term by term.
 *
 * Conventions (flat metric): \f$d(u_A dx^A) = \sum_b \partial_b u_A\, dx^b
 * \wedge dx^A\f$, \f$\delta(u_A dx^A) = -\sum_{b \in A} \partial_b u_A\,
 * i_{e_b} dx^A\f$, \f$\star dx^A = s_A dx^{A^c}\f$; then \f$\Delta =
 * -\nabla^2\f$ componentwise, a positive operator, matching
 * declib::hodge_laplacian(). Twisted forms use the same components through
 * the standard orientation of \f$\mathbb{R}^n\f$.
 *
 * Basis elements are axis sets \f$A\f$ stored as bit masks, in DecLib++'s
 * component order: increasing axes in lexicographic order (in 3D: x, y, z
 * for 1-forms and xy, xz, yz for 2-forms).
 *
 * Ported from HodgeLaplacianDEC (`form_basis`, `trig_term`, `manufactured`,
 * `spectrum`).
 */
#pragma once

#include <array>
#include <string>
#include <utility>
#include <vector>

#include <declib/forms/form_space.hpp>

#include "gemina/core/types.hpp"
#include "gemina/discrete/dec_context.hpp"

namespace gemina {

/// @brief \f$\binom{n}{k}\f$.
[[nodiscard]] int binomial(int n, int k) noexcept;
/// @brief Axis masks of the basis \f$k\f$-forms in component order.
[[nodiscard]] std::vector<unsigned> basis_masks(int n, int k);
/// @brief Component index of the basis form with axis mask @p mask.
[[nodiscard]] int component_index(int n, unsigned mask);
/// @brief Number of axes in @p mask.
[[nodiscard]] int degree_of(unsigned mask) noexcept;
/// @brief True if axis @p a is in @p mask.
[[nodiscard]] constexpr bool has_axis(unsigned mask, int a) noexcept { return (mask >> a) & 1u; }
/// @brief Sign of \f$dx^b \wedge dx^A\f$ relative to \f$dx^{A \cup \{b\}}\f$ (zero if \f$b \in A\f$).
[[nodiscard]] int wedge_sign(int b, unsigned mask) noexcept;
/// @brief Sign \f$s_A\f$ of \f$dx^A \wedge dx^{A^c}\f$ relative to the volume form (\f$\star dx^A = s_A dx^{A^c}\f$).
[[nodiscard]] int star_sign(int n, unsigned mask) noexcept;

/// @brief The conditions of one axis of a box: periodic, or a type per face (essential or natural).
struct AxisBoundary {
    BoundaryType low = BoundaryType::Periodic;  ///< Face at the low end.
    BoundaryType high = BoundaryType::Periodic; ///< Face at the high end.
    [[nodiscard]] bool periodic() const noexcept { return low == BoundaryType::Periodic; }
    bool operator==(const AxisBoundary&) const = default;
};

/// @brief Essential and natural swap under the Hodge star; the other types stay.
[[nodiscard]] BoundaryType hodge_dual(BoundaryType t) noexcept;
/// @brief Every face's type swapped by hodge_dual().
[[nodiscard]] std::vector<AxisBoundary> hodge_dual(const std::vector<AxisBoundary>& b);
/// @brief The per-axis conditions of the mesh (essential or natural per face; periodic axes).
[[nodiscard]] std::vector<AxisBoundary> axis_boundaries(const DecContext& ctx);

/// @brief One separable term \f$a \prod_{j<n} \sin(\omega_j x_j + \varphi_j)\f$ (x from the box's origin).
struct TrigTerm {
    Real amplitude = 1;          ///< \f$a\f$.
    std::array<Real, 3> omega{}; ///< Angular frequency per axis.
    std::array<Real, 3> phase{}; ///< Phase per axis.

    /// @brief Value at @p x (first @p n coordinates, from the origin).
    [[nodiscard]] Real operator()(int n, const Real* x) const noexcept;
    /// @brief \f$\partial_b\f$ of this term.
    [[nodiscard]] TrigTerm derivative(int b) const noexcept;
};

/// @brief A box: its dimension, extent, origin and per-axis conditions.
struct BoxDomain {
    int dim = 1;
    std::vector<Real> lengths, origin;
    std::vector<AxisBoundary> boundary;
    /// @brief The box of @p ctx's mesh. On an annulus the box around its circles, whose sides are not its walls: it
    ///        only sets the lengths of smooth functions.
    [[nodiscard]] static BoxDomain of(const DecContext& ctx);
};

/// @brief A smooth \f$k\f$-form in \f$n\f$ dimensions, as sums of TrigTerm per component.
class ManufacturedForm {
public:
    /// @brief The zero \f$k\f$-form, with coordinates from @p origin (zero when empty).
    ManufacturedForm(int n, int k, std::vector<Real> origin = {});

    /**
     * @brief A form satisfying the homogeneous conditions of @p box.
     *
     * For component \f$dx^A\f$ and axis \f$j\f$ the factor in \f$x_j\f$ is
     * chosen from the axis' face types, swapped (essential and natural) when
     * \f$j \in A\f$: an essential face makes the factor vanish there, a
     * natural face makes its derivative vanish, mixed axes give quarter
     * waves and periodic axes full periods. Then \f$\mathrm{tr}\,u\f$ and
     * \f$\mathrm{tr}\,\delta u\f$ vanish on essential faces and
     * \f$\mathrm{tr}\star u\f$ and \f$\mathrm{tr}\star du\f$ on natural ones.
     *
     * @param modes Number of terms per component (1 gives an eigenform per component).
     */
    [[nodiscard]] static ManufacturedForm for_box(const BoxDomain& box, int degree, int modes = 2);

    /**
     * @brief Like for_box(), except that faces of a type in @p free put no condition on the
     *        factors (generic frequencies and phases, so the traces there are nonzero); @p variant
     *        shifts frequencies and phases.
     */
    [[nodiscard]] static ManufacturedForm separable(const BoxDomain& box, int degree, const std::vector<BoundaryType>& free,
                                                    int modes, int variant);

    /**
     * @brief The exact solution of the source problem of @p box: for_box(), plus, when
     *        @p inhomogeneous, one term for each of the four boundary traces (essential faces
     *        carry \f$\mathrm{tr}\,u\f$ and \f$\mathrm{tr}\,\delta u\f$, natural faces
     *        \f$\mathrm{tr}\star u\f$ and \f$\mathrm{tr}\star du\f$), each nonzero in one trace only:
     *        \f$\delta\chi_1\f$, \f$d\phi\f$, \f$d\psi\f$ and \f$\delta\chi_2\f$ with separable
     *        \f$\chi_1, \psi\f$ free on the essential and natural faces and \f$\phi, \chi_2\f$
     *        homogeneous.
     */
    [[nodiscard]] static ManufacturedForm exact_solution(const BoxDomain& box, int degree, bool inhomogeneous);

    /**
     * @brief The exact solution of the source problem on the mesh of @p ctx, mapped or not.
     *
     * exact_solution() of BoxDomain::of(), whose fields are functions of the physical point and whose traces
     * are taken on the walls as they are. On a mesh sheared by a fraction of the box, whose periodic copies are
     * shifted, plane waves of the sheared lattice.
     * @throws Error for @p inhomogeneous false on a domain with walls that is not the box
     *         (DecContext::keeps_box()): no field with zero traces is known there.
     */
    [[nodiscard]] static ManufacturedForm exact_solution(const DecContext& ctx, int degree, bool inhomogeneous);

    /// @brief Dimension \f$n\f$.
    [[nodiscard]] int dimension() const noexcept { return n_; }
    /// @brief Degree \f$k\f$.
    [[nodiscard]] int degree() const noexcept { return k_; }
    /// @brief The origin of the coordinates of the terms.
    [[nodiscard]] const std::vector<Real>& origin() const noexcept { return origin_; }
    /// @brief Terms of component @p i.
    [[nodiscard]] const std::vector<TrigTerm>& terms(int i) const { return comps_.at(static_cast<std::size_t>(i)); }
    /// @brief Add a term to component @p i.
    void add(int i, const TrigTerm& t) { comps_.at(static_cast<std::size_t>(i)).push_back(t); }
    /// @brief True if no component has a term.
    [[nodiscard]] bool empty() const noexcept;

    /// @brief \f$du\f$.
    [[nodiscard]] ManufacturedForm d() const;
    /// @brief \f$\delta u\f$.
    [[nodiscard]] ManufacturedForm codifferential() const;
    /// @brief \f$\star u\f$.
    [[nodiscard]] ManufacturedForm star() const;
    /// @brief \f$\Delta u = d\delta u + \delta d u\f$.
    [[nodiscard]] ManufacturedForm laplacian() const;
    /// @brief \f$a u + b w\f$ (concatenates terms).
    [[nodiscard]] ManufacturedForm combine(Real a, const ManufacturedForm& w, Real b) const;

    /// @brief Components at the point @p x (absolute coordinates).
    void evaluate(const Real* x, Scalar* out) const;
    /// @brief As a declib::FormFunction (components; see field_kind()).
    [[nodiscard]] declib::FormFunction function() const;
    /// @brief How DecLib++ reads function(): 1-form proxies for 1-forms in 2D, otherwise components.
    [[nodiscard]] declib::FieldKind field_kind() const noexcept;

private:
    int n_;
    int k_;
    std::vector<Real> origin_;
    std::vector<std::vector<TrigTerm>> comps_;
};

/// @brief How DecLib++ reads the components of a \f$j\f$-form in \f$n\f$ dimensions.
[[nodiscard]] declib::FieldKind form_field_kind(int n, int j) noexcept;

/**
 * @brief The degrees' harmonic forms of a box: the masks \f$A\f$ of the constant forms \f$dx^A\f$,
 *        \f$|A| = k\f$, whose axes include every essential-essential axis and no natural-natural
 *        axis (none when an axis has two different types). Each axis contributes a factor to the
 *        Poincaré polynomial: periodic \f$1 + t\f$, natural \f$1\f$, essential \f$t\f$, mixed \f$0\f$.
 */
[[nodiscard]] std::vector<unsigned> harmonic_masks(const std::vector<AxisBoundary>& boundary, int k);

/// @brief One exact eigenform: \f$\Delta u = \lambda u\f$ with the conditions of the box.
struct ExactMode {
    Real lambda = 0;              ///< Eigenvalue.
    ManufacturedForm form{1, 0};  ///< Eigenform (one component, one separable term).
};

/**
 * @brief The lowest exact eigenpairs of \f$k\f$-forms on @p box, sorted by eigenvalue: at least
 *        @p count, followed by the rest of the last eigenspace (no eigenspace is cut).
 *
 * Each component \f$u_A\f$ is a product of 1D eigenfunctions: on a face normal
 * to axis \f$a\f$ an essential condition makes \f$u_A\f$ vanish when
 * \f$a \notin A\f$ and its normal derivative vanish when \f$a \in A\f$; a
 * natural condition does the opposite.
 */
[[nodiscard]] std::vector<ExactMode> exact_modes(const BoxDomain& box, int degree, int count);

/**
 * @brief The @p count lowest exact eigenvalues of \f$k\f$-forms on the mesh of @p ctx, zeros included; none where they
 *        are not known (a `transverse` wavy mesh with walls).
 *
 * - On the box and the maps that keep it, those of exact_modes().
 * - On an annulus or a sector \f$r_0<r<r_1\f$, for functions \f$R(r)\,e^{i\nu\theta}\f$ with
 *   \f$(rR')' + (\lambda r - \nu^2/r)R = 0\f$. The Prüfer angle of \f$R\f$ grows with \f$\lambda\f$ and counts its zeros,
 *   so bisection finds every root. 2-forms are the stars of functions with the dual conditions, and the
 *   nonzero spectrum of 1-forms is the union of the two (\f$d\f$ and \f$\delta\f$ commute with \f$L\f$).
 * - On a sheared mesh, \f$|q|^2\f$ for the plane waves \f$q\f$ of its lattice, once per component.
 *
 * In 3D the third axis adds the spectra of its 0- and 1-forms.
 */
[[nodiscard]] std::vector<Real> exact_spectrum(const DecContext& ctx, int degree, int count);

/// @brief The frequencies \f$\omega \le\f$ @p omega_max, with multiplicity, of the 1D eigenfunctions
///        \f$\sin(\omega x + \varphi)\f$ of an axis of length @p L that vanish on its essential faces, are flat on
///        its natural ones, or are periodic.
[[nodiscard]] std::vector<Real> box_frequencies(const AxisBoundary& b, Real L, Real omega_max);

/// @brief Index ranges [first, last) of the eigenspaces of @p lambdas (equal within a relative 1e-10).
[[nodiscard]] std::vector<std::pair<int, int>> eigenspaces(const std::vector<Real>& lambdas);

/**
 * @brief For each computed eigenvalue the index of the exact one it approximates, or -1.
 *
 * Both are counted outwards from @p target: the j-th computed eigenvalue above it (or equal) goes with the j-th exact one
 * above it, and likewise below. So the pairs are right as long as no eigenvalue has crossed the target or
 * another one.
 * @param values The computed eigenvalues nearest @p target, in any order.
 * @param exact Exact eigenvalues in increasing order, from the lowest one on.
 */
[[nodiscard]] std::vector<int> pair_eigenvalues(const std::vector<Real>& values, const std::vector<Real>& exact, Real target);

} // namespace gemina
