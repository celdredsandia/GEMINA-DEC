// Temporal order of every integrator, measured on pointwise ODEs carried by a
// 0-form: y' = lambda y (linear order) and y' = -y^3 (nonlinear order). (y' = -y^2 is
// a poor test: its third-order error terms cancel for some Kinnmark-Gray methods.)
#include <gtest/gtest.h>

#include <cmath>
#include <petscvec.h>

#include "gemina/core/config.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/system.hpp"
#include "gemina/time/integrator.hpp"
#include "gemina/time/tableaux.hpp"

using namespace gemina;

namespace {

/// y' = lambda * y, or y' = -y^3, pointwise on a 0-form. The 0-form holds y0 at every vertex.
class PointwiseODE final : public System {
public:
    PointwiseODE(std::shared_ptr<const DecContext> ctx, bool nonlinear, Real lambda)
        : vars_(ctx), nonlinear_(nonlinear), lambda_(lambda)
    {
        StateVariable v;
        v.name = "y";
        v.type.degree = 0;
        v.type.orientation = declib::Orientation::Straight;
        vars_.add(v);
    }
    const VariableSet& variables() const override { return vars_; }
    void initialize(const InitialCondition&, State& x) const override { x[0].fill(y0); }
    void rhs(Real, const State& x, State& xdot) const override
    {
        xdot[0].fill(0).axpy(1, x[0]);
        if (nonlinear_) {
            Vec out = xdot[0].global_vec();
            PetscCallAbort(PETSC_COMM_WORLD, VecPointwiseMult(out, x[0].global_vec(), x[0].global_vec()));
            PetscCallAbort(PETSC_COMM_WORLD, VecPointwiseMult(out, out, x[0].global_vec()));
            xdot[0].scale(-1);
        } else {
            xdot[0].scale(lambda_);
        }
    }
    Real max_wavespeed(Real, const State&) const override { return 0; }
    void statistics(Real, const State&, StatsRow&) const override {}

    Real exact(Real t) const { return nonlinear_ ? y0 / std::sqrt(1 + 2 * y0 * y0 * t) : y0 * std::exp(lambda_ * t); }

    static constexpr Real y0 = 1.0;

private:
    VariableSet vars_;
    bool nonlinear_;
    Real lambda_;
};

std::shared_ptr<const DecContext> small_context()
{
    return DecContext::create(PETSC_COMM_WORLD, Config::load_string("dim: 1\ncells: [32]\nlengths: [1.0]\nperiodic: true\nstencil_width: 1\n"));
}

Real final_error(const std::string& method, const PointwiseODE& ode, int steps, Real T)
{
    auto integrator = IntegratorRegistry::instance().create(method, "timestepping.method", Config());
    State x = ode.variables().make_state();
    x[0].fill(PointwiseODE::y0);
    const Real dt = T / steps;
    for (int n = 0; n < steps; ++n) integrator->step(ode, x, n * dt, dt);
    State e = ode.variables().make_state();
    e[0].fill(ode.exact(T));
    e[0].axpy(-1, x[0]);
    return e[0].norm_max();
}

Real observed_order(const std::string& method, const PointwiseODE& ode, int coarse)
{
    const Real T = 1.0;
    const Real e1 = final_error(method, ode, coarse, T);
    const Real e2 = final_error(method, ode, 2 * coarse, T);
    return std::log2(e1 / e2);
}

class EveryIntegrator : public ::testing::TestWithParam<std::string> {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

} // namespace

TEST_P(EveryIntegrator, LinearOrder)
{
    const Tableau t = tableau(GetParam());
    PointwiseODE ode(small_context(), false, -1.0);
    // High orders reach round-off quickly, so they start coarser.
    const int coarse = t.linear_order >= 4 ? 8 : 20;
    EXPECT_NEAR(observed_order(GetParam(), ode, coarse), t.linear_order, 0.25);
}

TEST_P(EveryIntegrator, NonlinearOrder)
{
    const Tableau t = tableau(GetParam());
    PointwiseODE ode(small_context(), true, 0.0);
    const int coarse = t.order >= 4 ? 48 : 64;
    EXPECT_NEAR(observed_order(GetParam(), ode, coarse), t.order, 0.25);
}

INSTANTIATE_TEST_SUITE_P(Integrators, EveryIntegrator, ::testing::ValuesIn(tableau_names()), [](const auto& info) {
    std::string s = info.param;
    for (char& ch : s)
        if (ch == '-') ch = '_';
    return s;
});

TEST(Integrators, KinnmarkGrayBlockSelectsTheTableau)
{
    register_builtin_components();
    auto a = IntegratorRegistry::instance().create("kinnmark-gray", "timestepping.method",
                                                   Config::load_string("stages: 5\norder: 3\n"));
    EXPECT_EQ(a->name(), "kinnmark-gray-s5-p3");
    auto& reg = IntegratorRegistry::instance();
    EXPECT_EQ(reg.create("kinnmark-gray", "m", Config::load_string("{stages: 5, nonlinear_order: 3}"))->name(),
              "kinnmark-gray-s5-n3");
    EXPECT_EQ(reg.create("kinnmark-gray", "m", Config::load_string("{stages: 3, nonlinear_order: 3}"))->name(),
              "kinnmark-gray-s3-n3");
    EXPECT_EQ(reg.create("kinnmark-gray", "m", Config::load_string("{stages: 4, nonlinear_order: 3}"))->name(), "rk4");
    EXPECT_THROW((void)reg.create("kinnmark-gray", "m", Config::load_string("{stages: 5, nonlinear_order: 3, order: 2}")),
                 ConfigError);
    EXPECT_THROW((void)reg.create("kinnmark-gray", "m", Config::load_string("{nonlinear_order: 4}")), ConfigError);
    EXPECT_THROW((void)IntegratorRegistry::instance().create("kinnmark-gray", "timestepping.method",
                                                            Config::load_string("stages: 7\n")),
                 ConfigError);
}
