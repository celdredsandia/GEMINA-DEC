#include "gemina/functionals/moist_shallow_water.hpp"

#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/functionals/shallow_water.hpp"

namespace gemina {

namespace {

namespace vw = declib::valuewise;

} // namespace

SaturationCurve SaturationCurve::from(const Config& block, const DecContext& ctx)
{
    const auto positive = [&block](const char* key, Real fallback) {
        const Real v = block.get<Real>(key, fallback);
        if (!(v > 0)) throw ConfigError(block.path() + "." + key, "must be positive");
        return v;
    };
    SaturationCurve c;
    c.q0 = ctx.scaled(positive("q0", c.q0), Unit::value("Qv") / Unit::value("h"));
    // q_sat = q0 H0 / (2 pi): the reference depth is measured in the unit of pi, not in that of h.
    c.H0 = ctx.scaled(positive("H0", c.H0), ThermalShallowWaterHamiltonian::buoyancy_gradient_unit());
    c.g = ctx.scaled(positive("g", c.g), Unit::value("S") / Unit::value("h"));
    c.alpha = positive("alpha", c.alpha);
    return c;
}

Real SaturationCurve::operator()(Real pi, Real s) const { return q0 * H0 / (2 * pi) * std::exp(alpha * (1 - s / g)); }

declib::Expr SaturationCurve::exponential(const declib::Expr& s) const
{
    return vw::exp(alpha * vw::plus(s * (-1 / g), 1.0));
}

declib::Expr SaturationCurve::operator()(const declib::Expr& pi, const declib::Expr& s) const
{
    return vw::multiply(vw::divide(0.5 * q0 * H0, pi), exponential(s));
}

MoistShallowWaterEntropy::MoistShallowWaterEntropy(std::shared_ptr<const DecContext> ctx, const Config& block)
    : ctx_(std::move(ctx)), path_(block.path())
{
    block.expect_keys({"type", "family", "q0", "H0", "g", "alpha"});
    if (block.get<std::string>("family", "zerroukat-allen") != "zerroukat-allen")
        throw ConfigError(block.child("family").path(), "must be zerroukat-allen");
    curve_ = SaturationCurve::from(block, *ctx_);
}

void MoistShallowWaterEntropy::bind_energy(const Hamiltonian& H)
{
    const auto* sw = dynamic_cast<const ThermalShallowWaterHamiltonian*>(&H);
    if (!sw || !sw->moist())
        throw ConfigError(path_, "moist-shallow-water needs the moist-thermal-shallow-water Hamiltonian");
    L_ = sw->latent_energy();
    if (!(L_ > 0))
        throw ConfigError(path_, "moist-shallow-water needs the latent energy of vapour: set model.hamiltonian.latent_energy "
                                 "(positive)");
}

void MoistShallowWaterEntropy::bind(const VariableSet& vars)
{
    ih_ = vars.index("h");
    iS_ = vars.index("S");
    iv_ = vars.index("Qv");
}

std::optional<declib::ScalarExpr> MoistShallowWaterEntropy::expression(const StateExprs& x) const
{
    const declib::Expr &h = x.at(ih_), &Qv = x.at(iv_);
    const declib::Expr y = curve_.exponential(vw::divide(x.at(iS_), h));
    return declib::sum_of((curve_.g / curve_.alpha) * vw::multiply(h, vw::plus(-y, 1.0)) -
                          (L_ / (curve_.q0 * curve_.H0)) * vw::divide(vw::multiply(Qv, Qv), h));
}

declib::Expr MoistShallowWaterEntropy::entropy_conserving_buoyancy(const declib::Expr& mean,
                                                                   const declib::Expr& jump) const
{
    // f(z) = d coth d - 1 is smooth in z = d^2, but its closed form loses the second derivative to cancellation where
    // d is small. So take f at d / 16 from five levels of Lambert's continued fraction z / (3 + z / (5 + ...)) and
    // double d four times, f(4 z) = f(z) + z / (1 + f(z)): exact to round-off for every d, without a branch.
    const auto times_plus = [](const declib::Expr& a, const declib::Expr& b, Real c) { return vw::plus(vw::multiply(a, b), c); };
    const declib::Expr d = jump * (0.5 * curve_.alpha / curve_.g / 16);
    const declib::Expr z = vw::multiply(d, d);
    const declib::Expr p = times_plus(vw::plus(z, 189.0), z, 3465.0), q = times_plus(vw::plus(21.0 * z, 1260.0), z, 10395.0);
    declib::Expr f = vw::divide(vw::multiply(z, p), q);
    for (Real scale : {1.0, 4.0, 16.0, 64.0}) f = f + scale * vw::divide(z, vw::plus(f, 1.0));
    return mean - (curve_.g / curve_.alpha) * f;
}

const MoistShallowWaterEntropy& moist_entropy(const Entropy* S, const std::string& path, const std::string& what)
{
    const auto* m = dynamic_cast<const MoistShallowWaterEntropy*>(S);
    if (!m) throw ConfigError(path, what + " needs the entropy moist-shallow-water (model.entropy.type)");
    return *m;
}

} // namespace gemina
