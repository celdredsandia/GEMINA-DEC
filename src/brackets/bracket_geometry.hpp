/**
 * @file bracket_geometry.hpp
 * @brief Building blocks that the metric brackets share (internal): forms computed once from expressions, the
 *        geometry of faces, formulas per entry and the wave speed of a cell.
 */
#pragma once

#include <cmath>
#include <functional>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include "declib/declib.hpp"
#include "gemina/core/dual.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/core/types.hpp"

namespace gemina::detail {

/// @p f of the forms @p x, evaluated once (geometry, when a bracket is bound).
inline std::vector<declib::Form> evaluated(const std::vector<const declib::Form*>& x,
                                           const std::function<std::vector<declib::Expr>(const std::vector<declib::Expr>&)>& f)
{
    std::vector<declib::Expr> leaves;
    for (const auto* v : x) leaves.push_back(declib::Expr::argument(v->space_ptr()));
    const std::vector<declib::Expr> e = f(leaves);
    std::vector<declib::Form> y;
    std::vector<declib::Form*> out;
    for (const auto& v : e) y.push_back(v.space()->zeros());
    for (auto& v : y) out.push_back(&v);
    declib::ComposedOperator::create(e, leaves, "bracket geometry", declib::ComposedOptions{declib::Evaluation::PerNode})
        ->apply(x, out);
    return y;
}

/// evaluated() with one output.
inline declib::Form evaluated_form(const std::vector<const declib::Form*>& x,
                                   const std::function<declib::Expr(const std::vector<declib::Expr>&)>& f)
{
    return std::move(evaluated(x, [&f](const std::vector<declib::Expr>& v) { return std::vector<declib::Expr>{f(v)}; })[0]);
}

/// 1 where the values of @p x are not zero, 0 elsewhere.
inline declib::Expr nonzero(const declib::Expr& x)
{
    namespace vw = declib::valuewise;
    return vw::plus(-1.0 * vw::step(-1.0 * vw::abs(x)), 1);
}

/// The fluxes of the unit vectors e_b through the faces of @p F, for every axis b.
inline std::vector<declib::Form> unit_fluxes(const declib::FormSpace& F, int n)
{
    std::vector<declib::Form> flux;
    for (int b = 0; b < n; ++b)
        flux.push_back(F.from_function(
            [b](std::span<const Real>, std::span<Scalar> v) {
                for (std::size_t k = 0; k < v.size(); ++k) v[k] = (static_cast<int>(k) == b) ? 1 : 0;
            },
            declib::FieldKind::NMinusOneForm));
    return flux;
}

/// The sum of the squares of the forms @p f.
inline declib::Form sum_of_squares(const std::vector<declib::Form>& f)
{
    std::vector<const declib::Form*> x;
    for (const auto& v : f) x.push_back(&v);
    return evaluated_form(x, [](const std::vector<declib::Expr>& v) {
        namespace vw = declib::valuewise;
        declib::Expr s = vw::multiply(v[0], v[0]);
        for (std::size_t k = 1; k < v.size(); ++k) s = s + vw::multiply(v[k], v[k]);
        return s;
    });
}

/**
 * A formula per entry as a graph node: at every entry of @p range (scalar forms, all with the entries of
 * @p range) the value @p f of the inputs' values there, in the arithmetic and the functions of
 * declib::stencil_math (with branches, which valuewise maps do not have).
 */
inline declib::Expr formula(std::string name, const std::vector<declib::Expr>& inputs, const declib::SpacePtr& range,
                            std::function<declib::StencilValue(const std::vector<declib::StencilValue>&)> f)
{
    std::vector<declib::SpacePtr> spaces;
    for (const auto& e : inputs) spaces.push_back(e.space());
    const auto op = declib::StencilOperator::create(
        spaces, range,
        [f = std::move(f)](declib::Stencil& s) {
            for (const unsigned stratum : s.range_strata()) {
                std::vector<declib::StencilValue> v;
                for (int i = 0; i < s.num_inputs(); ++i) v.push_back(s.read(i, stratum));
                s.assign(stratum, f(v));
            }
        },
        std::move(name));
    return (*op)(inputs);
}

/// The wave speed |u| + c of a cell from u (n values) and c^2; throws where the temperature (the last input) is not
/// positive, with a message that starts with the bracket's name.
struct WaveSpeedKernel {
    int n = 1;
    const char* bracket = "";

    template <class S>
    void operator()(const S* in, S* out) const
    {
        using std::sqrt;
        const Real T = value(in[n + 1]);
        if (!(T > 0)) throw Error(std::string(bracket) + ": nonpositive temperature " + std::to_string(T));
        S u2 = 0;
        for (int a = 0; a < n; ++a) u2 += in[a] * in[a];
        out[0] = sqrt(u2) + (value(in[n]) > 0 ? sqrt(in[n]) : S(0));
    }
};

} // namespace gemina::detail
