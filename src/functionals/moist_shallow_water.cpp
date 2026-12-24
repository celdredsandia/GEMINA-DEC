#include "gemina/functionals/moist_shallow_water.hpp"

#include <cmath>

#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/functionals/shallow_water.hpp"

namespace gemina {

namespace {

namespace vw = declib::valuewise;

// Mixing ratios below this one have its logarithm.
constexpr Real dry = 1e-30;

/// |d| with a floor of 1e-8, for quotients that are even in d and regular at 0: it moves d coth d - 1 = d^2 / 3 + ...
/// and tanh(d) / d by less than 1e-16.
declib::Expr away_from_zero(const declib::Expr& d) { return vw::sqrt(vw::plus(vw::multiply(d, d), 1e-16)); }

/// The logarithmic mean (a - b) / ln(a / b) from @p mean = (a + b) / 2 and @p half_log = ln(a / b) / 2.
declib::Expr logarithmic_mean(const declib::Expr& mean, const declib::Expr& half_log)
{
    const declib::Expr d = away_from_zero(half_log);
    return vw::multiply(mean, vw::divide(vw::tanh(d), d));
}

} // namespace

SaturationCurve SaturationCurve::from(const Config& block)
{
    const auto positive = [&block](const char* key, Real fallback) {
        const Real v = block.get<Real>(key, fallback);
        if (!(v > 0)) throw ConfigError(block.path() + "." + key, "must be positive");
        return v;
    };
    SaturationCurve c;
    c.q0 = positive("q0", c.q0);
    c.H0 = positive("H0", c.H0);
    c.g = positive("g", c.g);
    c.alpha = positive("alpha", c.alpha);
    const auto family = block.get<std::string>("family", "zerroukat-allen");
    if (family == "ideal-gas-like") c.family = Family::IdealGasLike;
    else if (family != "zerroukat-allen")
        throw ConfigError(block.path() + ".family", "must be zerroukat-allen or ideal-gas-like");
    return c;
}

Real SaturationCurve::operator()(Real pi, Real s) const
{
    if (family == Family::IdealGasLike) return q0 * std::exp(alpha * (H0 * g / (2 * pi * s) - 1));
    return q0 * H0 / (2 * pi) * std::exp(alpha * (1 - s / g));
}

declib::Expr SaturationCurve::operator()(const declib::Expr& pi, const declib::Expr& s) const
{
    if (family == Family::IdealGasLike)
        return q0 * vw::exp(alpha * vw::plus(vw::divide(0.5 * H0 * g, vw::multiply(pi, s)), -1.0));
    return vw::multiply(vw::divide(0.5 * q0 * H0, pi), entropy_slope(s));
}

declib::Expr SaturationCurve::log_slope(const declib::Expr& pi, const declib::Expr& s) const
{
    if (family == Family::IdealGasLike)
        return vw::divide(0.5 * alpha * H0 * g, vw::multiply(pi, vw::multiply(s, s)));
    return declib::Expr::constant(vw::constant(s.space(), alpha / g), "alpha/g");
}

declib::Expr SaturationCurve::entropy_slope(const declib::Expr& s) const
{
    if (family == Family::IdealGasLike) return vw::divide(g, s);
    return vw::exp(alpha * vw::plus(s * (-1 / g), 1.0));
}

MoistShallowWaterEntropy::MoistShallowWaterEntropy(std::shared_ptr<const DecContext> ctx, const Config& block)
    : ctx_(std::move(ctx)), path_(block.path())
{
    block.expect_keys({"type", "family", "q0", "H0", "g", "alpha"});
    curve_ = SaturationCurve::from(block);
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
    const declib::Expr s = vw::divide(x.at(iS_), h);
    if (curve_.family == SaturationCurve::Family::IdealGasLike) {
        // q (ln(q / q_*) - 1), continued as a tangent below the floor.
        const declib::Expr q = vw::divide(Qv, h), m = vw::max(q, dry);
        const declib::Expr f = vw::multiply(q, vw::plus(vw::log(m), curve_.alpha - std::log(curve_.q0))) - m;
        return declib::sum_of(curve_.g * vw::multiply(h, vw::log(s * (1 / curve_.g))) -
                              (1 / condensate_mobility()) * vw::multiply(h, f));
    }
    const declib::Expr y = curve_.entropy_slope(s);
    return declib::sum_of((curve_.g / curve_.alpha) * vw::multiply(h, vw::plus(-y, 1.0)) -
                          (L_ / (curve_.q0 * curve_.H0)) * vw::divide(vw::multiply(Qv, Qv), h));
}

declib::Expr MoistShallowWaterEntropy::entropy_conserving_buoyancy(const declib::Expr& s, const EdgeMap& mean,
                                                                   const EdgeMap& jump) const
{
    if (curve_.family == SaturationCurve::Family::IdealGasLike) {
        const declib::Expr m = mean(s), half = 0.5 * jump(s);
        return vw::divide(vw::multiply(m, m) - vw::multiply(half, half), logarithmic_mean(m, 0.5 * jump(vw::log(s))));
    }
    const declib::Expr d = jump(s) * (0.5 * curve_.alpha / curve_.g);
    const declib::Expr a = away_from_zero(d);
    return mean(s) - (curve_.g / curve_.alpha) * vw::plus(vw::divide(a, vw::tanh(a)), -1.0);
}

declib::Expr MoistShallowWaterEntropy::vapour_edge_value(const declib::Expr& q, const EdgeMap& mean, const EdgeMap& jump) const
{
    if (curve_.family == SaturationCurve::Family::ZerroukatAllen) return mean(q);
    return logarithmic_mean(mean(q), 0.5 * jump(vw::log(vw::max(q, dry))));
}

declib::Expr MoistShallowWaterEntropy::vapour_mobility(const declib::Expr& q, const EdgeMap& mean, const EdgeMap& jump) const
{
    if (curve_.family == SaturationCurve::Family::ZerroukatAllen) {
        const declib::Expr m = mean(q);
        return declib::Expr::constant(vw::constant(m.space(), curve_.q0 * curve_.H0 / (2 * L_)), "mobility of vapour");
    }
    return condensate_mobility() * vapour_edge_value(q, mean, jump);
}

declib::Expr MoistShallowWaterEntropy::reaction_mobility(const declib::Expr& q_sat, const declib::Expr& q) const
{
    if (curve_.family == SaturationCurve::Family::ZerroukatAllen)
        return declib::Expr::constant(vw::constant(q.space(), curve_.q0 * curve_.H0 / (2 * L_)), "mobility of a reaction");
    const declib::Expr m = vw::max(q, dry);
    return condensate_mobility() * logarithmic_mean(0.5 * (q_sat + m), 0.5 * (vw::log(q_sat) - vw::log(m)));
}

Real MoistShallowWaterEntropy::condensate_mobility() const
{
    return (curve_.family == SaturationCurve::Family::IdealGasLike ? curve_.alpha : 1.0) * curve_.H0 / (2 * L_);
}

const MoistShallowWaterEntropy& moist_entropy(const Entropy* S, const std::string& path, const std::string& what)
{
    const auto* m = dynamic_cast<const MoistShallowWaterEntropy*>(S);
    if (!m) throw ConfigError(path, what + " needs the entropy moist-shallow-water (model.entropy.type)");
    return *m;
}

} // namespace gemina
