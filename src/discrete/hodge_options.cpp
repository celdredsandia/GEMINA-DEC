#include "gemina/discrete/hodge_options.hpp"

#include <map>
#include <string>
#include <vector>

#include <declib/operators/pairing.hpp>
#include <petscmat.h>

#include "gemina/core/errors.hpp"

namespace gemina {

namespace {

void check(PetscErrorCode ierr, const char* what)
{
    if (ierr) throw Error(std::string("Hodge star: PETSc error in ") + what);
}

/// The value named by the string at key @p key of @p block, or @p fallback.
template <class T>
T named(const Config& block, const std::string& key, const std::vector<std::pair<std::string, T>>& values,
        const std::string& fallback)
{
    const auto s = block.get<std::string>(key, fallback);
    std::string known;
    for (const auto& [name, value] : values) {
        if (name == s) return value;
        known += (known.empty() ? "" : ", ") + name;
    }
    throw ConfigError(block.child(key).path(), "unknown " + key + " '" + s + "' (known: " + known + ")");
}

} // namespace

declib::HodgeOptions read_hodge_options(const Config& block, const std::vector<std::string>& more)
{
    using declib::HodgeScheme;
    if (block.is_null()) return {};
    if (!block.is_map()) throw ConfigError(block.path(), "expected a map {scheme, order, variant, metric_stencil}");
    std::vector<std::string> keys{"scheme", "order", "variant", "metric_stencil"};
    keys.insert(keys.end(), more.begin(), more.end());
    block.expect_keys(keys);
    (void)block.child("scheme"); // required
    declib::HodgeOptions o(named<HodgeScheme>(block, "scheme",
                                              {{"diagonal", HodgeScheme::Diagonal},
                                               {"metric-averaged", HodgeScheme::MetricAveraged},
                                               {"discrete-geometric", HodgeScheme::DiscreteGeometric},
                                               {"galerkin", HodgeScheme::Galerkin},
                                               {"high-order", HodgeScheme::HighOrder},
                                               {"collocation", HodgeScheme::Collocation}},
                                              "diagonal"));
    const auto scheme = block.get<std::string>("scheme");
    const auto only = [&](const char* key, bool applies) {
        if (block.has(key) && !applies) throw ConfigError(block.child(key).path(), "does not apply to scheme " + scheme);
    };
    const bool galerkin = o.scheme == HodgeScheme::Galerkin, high_order = o.scheme == HodgeScheme::HighOrder,
               collocation = o.scheme == HodgeScheme::Collocation;
    only("order", galerkin || high_order || collocation);
    only("variant", high_order);
    only("metric_stencil", collocation);
    if (galerkin || high_order || collocation) {
        o.order = block.get<int>("order", galerkin ? 2 : 4);
        if (o.order != 4 && o.order != 6 && !(galerkin && o.order == 2))
            throw ConfigError(block.child("order").path(), galerkin ? "must be 2, 4 or 6" : "must be 4 or 6");
    }
    if (high_order)
        o.variant = named<declib::HighOrderVariant>(block, "variant",
                                                    {{"pam", declib::HighOrderVariant::Pam},
                                                     {"full", declib::HighOrderVariant::Full},
                                                     {"sbp", declib::HighOrderVariant::Sbp}},
                                                    "pam");
    if (collocation)
        o.metric_stencil = named<declib::MetricStencil>(block, "metric_stencil",
                                                        {{"averaged", declib::MetricStencil::Averaged},
                                                         {"collocated", declib::MetricStencil::Collocated},
                                                         {"split", declib::MetricStencil::Split}},
                                                        "averaged");
    o.sparse_from.fill(declib::Complex::Primal);
    return o;
}

declib::OpPtr mass_matrix(const declib::SpacePtr& space, const declib::HodgeOptions& options, declib::MaterialPtr material)
{
    const auto star = declib::HodgeStar::create(space, options, std::move(material));
    const auto* hodge = dynamic_cast<const declib::HodgeStar*>(star.get());
    // The star of these schemes is its mass matrix times the pairing signs.
    const bool is_mass = options.scheme == declib::HodgeScheme::Diagonal || options.scheme == declib::HodgeScheme::HighOrder;
    if (!is_mass && !hodge) throw Error("mass_matrix: the star has no mass matrix");
    const declib::OpPtr m = is_mass ? declib::OpPtr(star) : hodge->mass();
    declib::Form signs = space->zeros();
    Vec s = declib::TopologicalPairing::signs(*space);
    check(VecCopy(s, signs.global_vec()), "VecCopy");
    check(VecDestroy(&s), "VecDestroy");
    return declib::diagonal(std::move(signs)) * declib::layout_identity(m->range(), space) * m;
}

declib::OpPtr point_value_star(const declib::SpacePtr& space, bool orthogonal)
{
    if (orthogonal) return declib::HodgeStar::create(space);
    declib::HodgeOptions o(declib::HodgeScheme::DiscreteGeometric);
    o.sparse_from.fill(space->cells().complex);
    return declib::HodgeStar::create(space, o);
}

declib::Form diagonal_of(const declib::OpPtr& A)
{
    Mat m = A->assemble(MATAIJ);
    declib::Form d = A->range()->zeros();
    check(MatGetDiagonal(m, d.global_vec()), "MatGetDiagonal");
    check(MatDestroy(&m), "MatDestroy");
    return d;
}

} // namespace gemina
