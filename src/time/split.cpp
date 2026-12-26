#include "gemina/time/split.hpp"

#include "gemina/core/errors.hpp"

namespace gemina {

SplitIntegrator::SplitIntegrator(const Config& block)
{
    block.expect_keys({"scheme", "groups"});
    const auto scheme = block.get<std::string>("scheme", "lie");
    if (scheme != "lie" && scheme != "strang") throw ConfigError(block.child("scheme").path(), "must be lie or strang");
    strang_ = scheme == "strang";
    const Config groups = block.child("groups");
    if (!groups.is_sequence() || groups.size() == 0) throw ConfigError(groups.path(), "expected a non-empty list of groups");
    for (std::size_t i = 0; i < groups.size(); ++i) {
        const Config g = groups.at(i);
        Group grp;
        const auto method = g.get<std::string>("method");
        if (method == "split") throw ConfigError(g.child("method").path(), "a split group cannot itself be split");
        g.expect_keys({"terms", "method", "subcycles", method});
        const Config terms = g.child("terms");
        if (!terms.is_sequence() || terms.size() == 0) throw ConfigError(terms.path(), "expected a non-empty list of terms");
        for (std::size_t k = 0; k < terms.size(); ++k) grp.terms.push_back(terms.at(k).as<std::string>());
        grp.terms_path = terms.path();
        grp.subcycles = g.get<int>("subcycles", 1);
        if (grp.subcycles < 1) throw ConfigError(g.child("subcycles").path(), "must be at least 1");
        grp.integrator = IntegratorRegistry::instance().create(method, g.child("method").path(), g.child_or_empty(method));
        groups_.push_back(std::move(grp));
    }
}

void SplitIntegrator::build_views(const MetriplecticSystem& sys, const std::string& path) const
{
    if (viewed_ == &sys) return;
    views_.clear();
    // Every name of every group: a metric bracket among them is not part of `model`.
    std::vector<std::string> named;
    for (const auto& g : groups_) named.insert(named.end(), g.terms.begin(), g.terms.end());
    std::vector<int> uses(sys.expand_terms(sys.all_terms()).size(), 0);
    for (const auto& g : groups_) {
        auto terms = sys.select_terms(g.terms, g.terms_path, named);
        for (std::size_t i = 0; i < terms.size(); ++i) uses[i] += terms[i] ? 1 : 0;
        views_.push_back(std::make_unique<TermSubsystem>(sys, std::move(terms)));
    }
    for (std::size_t i = 0; i < uses.size(); ++i)
        if (uses[i] != 1)
            throw ConfigError(path, "term '" + sys.term_name(i) + "' must be in exactly one group (it is in " +
                                        std::to_string(uses[i]) + ")");
    viewed_ = &sys;
}

void SplitIntegrator::check(const System& system, const std::string& path) const
{
    const auto* sys = dynamic_cast<const MetriplecticSystem*>(&system);
    if (!sys) throw ConfigError(path, "split needs a metriplectic model (its terms are the brackets and the forcings)");
    build_views(*sys, path);
    for (std::size_t i = 0; i < groups_.size(); ++i) check_integrator(*groups_[i].integrator, *views_[i], path);
}

void SplitIntegrator::advance(std::size_t g, State& x, Real t, Real dt)
{
    const int n = groups_[g].subcycles;
    const Real h = dt / n;
    for (int k = 0; k < n; ++k) groups_[g].integrator->step(*views_[g], x, t + k * h, h);
}

void SplitIntegrator::step(const System& system, State& x, Real t, Real dt)
{
    const auto* sys = dynamic_cast<const MetriplecticSystem*>(&system);
    if (!sys) throw Error("split needs a metriplectic model");
    build_views(*sys, "timestepping.split");
    const std::size_t m = groups_.size();
    if (!strang_ || m == 1) {
        for (std::size_t g = 0; g < m; ++g) advance(g, x, t, dt);
        return;
    }
    for (std::size_t g = 0; g + 1 < m; ++g) advance(g, x, t, dt / 2);
    advance(m - 1, x, t, dt);
    for (std::size_t g = m - 1; g-- > 0;) advance(g, x, t + dt / 2, dt / 2);
}

void SplitIntegrator::statistics(StatsRow& row) const
{
    for (std::size_t i = 0; i < groups_.size(); ++i) {
        StatsRow sub;
        groups_[i].integrator->statistics(sub);
        for (std::size_t j = 0; j < sub.entries().size(); ++j)
            row.add("group" + std::to_string(i) + "_" + sub.entries()[j].first, sub.entries()[j].second, sub.unit(j));
    }
}

void register_split_integrator()
{
    IntegratorRegistry::instance().add(
        "split",
        [](const Config& block) { return std::make_unique<SplitIntegrator>(block); },
        "Lie or Strang splitting over groups of terms (model, forcings, metric brackets), each with its own method and subcycles");
}

} // namespace gemina
