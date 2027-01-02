/// @file scaled_pair.hpp
/// One configuration run in its own units and with a `scales` block, and checks that both are the same model.
#pragma once

#include <gtest/gtest.h>

#include <algorithm>
#include <memory>
#include <string>

#include <petscvec.h>

#include "declib/declib.hpp"
#include "curl_form_case.hpp"
#include "fingerprints.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/simulation.hpp"

namespace gemina::test {

/// Divide (or multiply, with @p back) the components of @p x by the size of their unit times @p extra.
inline void rescale(declib::MultiForm& x, const System& sys, const Unit& extra, bool back = false)
{
    const auto& vars = sys.variables();
    for (std::size_t i = 0; i < x.size(); ++i) {
        const Real s = vars.context().size(coefficient_unit(vars[i]) * extra);
        x[i].scale(back ? s : 1 / s);
    }
}

/// The values of @p x in the state space of @p sys, which has the same layout.
inline State moved(const State& x, const System& sys)
{
    State y = sys.variables().make_state();
    for (std::size_t i = 0; i < x.size(); ++i) VecCopy(x[i].global_vec(), y[i].global_vec());
    return y;
}

/// The largest over the components of ||a - b|| / ||b||. An entropy density s may vanish by cancellation: where a mass
/// density rho comes with it, its norm counts as at least that of rho times the specific entropy of the scales of @p hat.
inline Real distance(const State& a, const State& b, const System* hat = nullptr)
{
    const VariableSet* vars = hat ? &hat->variables() : nullptr;
    const bool euler = vars && vars->contains("rho") && vars->contains("s");
    Real worst = 0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        declib::Form d = b[i].copy();
        VecAXPY(d.global_vec(), -1.0, a[i].global_vec());
        Real n = b[i].norm2();
        if (euler && i == vars->index("s"))
            n = std::max(n, b[vars->index("rho")].norm2() * vars->context().size(Unit::value("s") / Unit::value("rho")));
        worst = std::max(worst, n > 0 ? d.norm2() / n : d.norm2());
    }
    return worst;
}

/// The two runs of @p c: in its own units, and with @p scales.
struct Pair {
    std::unique_ptr<Simulation> plain, scaled;
    Pair(const Config& c, const std::string& scales)
    {
        plain = std::make_unique<Simulation>(PETSC_COMM_WORLD, c.clone());
        Config s = c.clone();
        s.set("scales", scales);
        scaled = std::make_unique<Simulation>(PETSC_COMM_WORLD, s);
    }
    [[nodiscard]] State result() const // of the scaled run, in the configuration's units
    {
        State y = scaled->state().copy();
        rescale(y, scaled->system(), Unit::one(), true);
        return moved(y, plain->system());
    }
};

/// The tendencies of both runs at one generic state near the initial one and the time @p t, and how much round-off
/// changes them.
inline void expect_same_tendency(const Config& c, const std::string& scales, Real t = 0)
{
    const Pair p(c, scales);
    // DecLib++ differentiates a mapping by differences, whose round-off depends on the size of the coordinates.
    EXPECT_LT(distance(p.result(), p.plain->state(), &p.scaled->system()), c.child("mesh").has("geometry") ? 1e-10 : 1e-13);
    const System &sys = p.plain->system(), &hat = p.scaled->system();
    State x = p.plain->state().copy();
    perturb_generic(x, 3);
    State y = moved(x, hat);
    rescale(y, hat, Unit::one());
    State f = sys.variables().make_state(), g = hat.variables().make_state(), f2 = f.copy();
    const Real that = p.scaled->context().scaled(t, Unit::time());
    sys.rhs(t, x, f);
    hat.rhs(that, y, g);
    rescale(g, hat, Unit::one() / Unit::time(), true);
    State x2 = x.copy();
    perturb_generic(x2, 5, 1e-15);
    sys.rhs(t, x2, f2);
    EXPECT_LT(distance(moved(g, sys), f, &hat), std::max(1e-11, 100 * distance(f2, f, &hat)));
    const Real c0 = sys.max_wavespeed(t, x), c1 = hat.max_wavespeed(that, y) * hat.variables().context().size(Unit::velocity());
    // The speed of a grid with a mass matrix is a power iteration that stops early, from a rough field sin(1e4 x / L):
    // the round-off of that phase, 1e4 times the one of x, stays in it.
    EXPECT_NEAR(c1 / c0, 1, 1e-11);
}

/// The factors are constants of the expression graphs: every derivative keeps its quality, the adjoint is the
/// transpose of the tangent, and tangent, adjoint and second-order adjoint products are the scaled ones.
/// At the initial state, or at a generic state that differs from it by the relative amount @p perturbation.
inline void expect_same_derivatives(const Config& c, const std::string& scales, Real perturbation = 0)
{
    // Between nearly equal cells the second derivatives of a ratio of jumps have more round-off.
    const Real second = perturbation != 0 ? 1e-8 : 1e-9;
    const Pair p(c, scales);
    const auto &sys = metriplectic(*p.plain), &hat = metriplectic(*p.scaled);
    EXPECT_TRUE(hat.hand_written_components(hat.all_terms()).empty());
    EXPECT_EQ(hat.linearization_quality(), sys.linearization_quality());
    const auto &G = sys.tendency_graph(sys.all_terms()), &Ghat = hat.tendency_graph(hat.all_terms());
    for (int order : {1, 2}) EXPECT_EQ(Ghat.derivative_quality(order), G.derivative_quality(order)) << order;
    const auto kind = G.derivative_quality(2) == declib::DerivativeQuality::Exact       ? declib::Linearization::Exact
                      : G.derivative_quality(2) == declib::DerivativeQuality::Piecewise ? declib::Linearization::Piecewise
                                                                                        : declib::Linearization::Approximate;

    const auto& vars = sys.variables();
    State x = p.plain->state().copy(), y = p.scaled->state().copy();
    if (perturbation != 0) {
        perturb_generic(x, 3, perturbation);
        y = moved(x, hat);
        rescale(y, hat, Unit::one());
    }
    // A direction v of the size of the state and a weight w on the tendency, of size one in scaled variables.
    State vhat = hat.variables().make_state(), what = vhat.copy();
    for (std::size_t i = 0; i < y.size(); ++i) {
        declib::Form g = generic_form(y[i].space(), 40 + static_cast<unsigned>(i));
        VecCopy(g.global_vec(), vhat[i].global_vec());
        vhat[i].scale(0.1 * y[i].norm2() / g.norm2());
        VecCopy(generic_form(y[i].space(), 50 + static_cast<unsigned>(i)).global_vec(), what[i].global_vec());
    }
    const State v = [&] {
        State a = vhat.copy();
        rescale(a, hat, Unit::one(), true);
        return moved(a, sys);
    }();
    // <what, dyhat/dt> = <w, dx/dt> up to one factor per component: w = what T / size.
    const State w = [&] {
        State a = what.copy();
        rescale(a, hat, Unit::one() / Unit::time());
        return moved(a, sys);
    }();
    EXPECT_LT(declib::check_adjoint(Ghat, y, vhat, what, kind), 1e-12);

    State jv = vars.make_state(), jvhat = hat.variables().make_state();
    G.apply_jacobian(x, v, jv, kind);
    Ghat.apply_jacobian(y, vhat, jvhat, kind);
    rescale(jvhat, hat, Unit::one() / Unit::time(), true);
    EXPECT_LT(distance(moved(jvhat, sys), jv), 1e-10);
    const State first = jv.copy();

    // Covectors of the state scale with the inverse size.
    const auto same_covector = [&](declib::MultiForm& zhat, const declib::MultiForm& z) {
        for (std::size_t i = 0; i < z.size(); ++i) {
            zhat[i].scale(1 / hat.variables().context().size(coefficient_unit(vars[i])));
            declib::Form d = z[i].copy();
            VecAXPY(d.global_vec(), -1.0, zhat[i].global_vec());
            EXPECT_LE(d.norm2(), second * z[i].norm2()) << vars[i].name;
        }
    };
    State z = vars.make_state(), zhat = hat.variables().make_state();
    G.apply_jacobian_transpose(x, w, z, kind);
    Ghat.apply_jacobian_transpose(y, what, zhat, kind);
    same_covector(zhat, z);
    G.apply_second_derivative(x, v, v, jv, kind);
    Ghat.apply_second_derivative(y, vhat, vhat, jvhat, kind);
    rescale(jvhat, hat, Unit::one() / Unit::time(), true);
    // The second derivative of a linear equation is zero up to round-off: relative to the first one at least.
    const State jvback = moved(jvhat, sys);
    for (std::size_t i = 0; i < jv.size(); ++i) {
        declib::Form d = jv[i].copy();
        VecAXPY(d.global_vec(), -1.0, jvback[i].global_vec());
        EXPECT_LE(d.norm2(), second * std::max(jv[i].norm2(), 1e-3 * first[i].norm2())) << vars[i].name;
    }
    G.apply_second_derivative_transpose(x, v, w, z, kind);
    Ghat.apply_second_derivative_transpose(y, vhat, what, zhat, kind);
    same_covector(zhat, z);
}

} // namespace gemina::test
