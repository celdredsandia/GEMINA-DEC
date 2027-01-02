#include "gemina/forcings/sponge.hpp"

#include <algorithm>
#include <cmath>
#include <functional>

#include <mpi.h>
#include <petscvec.h>

#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/system/functional.hpp"

namespace gemina {

namespace {

void check(PetscErrorCode ierr) { PetscCallAbort(PETSC_COMM_WORLD, ierr); }

/// The mean of a function over the cell of every degree of freedom of @p V, for any orientation and fiber.
declib::Form means(const declib::SpacePtr& V, int dim, const std::function<Real(std::span<const Real>)>& f)
{
    // The edges of a 2D grid: integrals along them or through them, which are the same but for signs.
    const auto integrals = [&V, dim](const declib::FormFunction& g) {
        return V->type().degree == 1 && dim == 2 ? V->from_function(g, declib::FieldKind::OneForm) : V->from_function(g);
    };
    // The number of components, on ranks without a point of a boundary space too.
    int count = 0;
    (void)integrals([&count](std::span<const Real>, std::span<Scalar> out) {
        count = static_cast<int>(out.size());
        std::fill(out.begin(), out.end(), 0.0);
    });
    MPI_Allreduce(MPI_IN_PLACE, &count, 1, MPI_INT, MPI_MAX, PETSC_COMM_WORLD);
    declib::Form part = V->zeros(), whole = V->zeros();
    // One component at a time: on a grid that is not orthogonal the integral of their sum may vanish.
    for (std::size_t k = 0; k < static_cast<std::size_t>(count); ++k)
        for (const bool one : {false, true}) {
            declib::Form g = integrals([&](std::span<const Real> x, std::span<Scalar> out) {
                std::fill(out.begin(), out.end(), 0.0);
                out[k] = one ? 1.0 : f(x);
            });
            check(VecAbs(g.global_vec()));
            (one ? whole : part).axpy(1, g);
        }
    check(VecPointwiseDivide(part.global_vec(), part.global_vec(), whole.global_vec()));
    return part;
}

} // namespace

Sponge::Sponge(std::shared_ptr<const DecContext> ctx, const Config& block) : ctx_(std::move(ctx))
{
    block.expect_keys({"type", "width", "rate", "sides", "state"});
    const auto positive = [&](const std::string& key) {
        if (!block.has(key)) throw ConfigError(block.path() + "." + key, "missing");
        const Real value = block.get<Real>(key);
        if (!(value > 0)) throw ConfigError(block.child(key).path(), "must be positive");
        return value;
    };
    width_ = ctx_->scaled(positive("width"), Unit::length());
    rate_ = ctx_->scaled(positive("rate"), Unit::one() / Unit::time());
    const Config names = block.child_or_empty("sides");
    if (!names.is_null()) {
        if (!names.is_sequence() || names.size() == 0) throw ConfigError(names.path(), "expected a list of sides such as x-low");
        for (std::size_t i = 0; i < names.size(); ++i) {
            const auto name = names.at(i).as<std::string>();
            bool found = false;
            for (int a = 0; a < ctx_->dim(); ++a)
                for (int side = 0; side < 2; ++side)
                    if (!ctx_->periodic()[a] && DecContext::face_name(a, side) == name) {
                        sides_.push_back({a, side});
                        found = true;
                    }
            if (!found) throw ConfigError(names.at(i).path(), "'" + name + "' is not a side of the domain");
        }
    } else {
        for (const auto& s : ctx_->boundary_segments())
            if (s.type != BoundaryType::SlipWall && std::find(sides_.begin(), sides_.end(), std::array{s.axis, s.side}) == sides_.end())
                sides_.push_back({s.axis, s.side});
        if (sides_.empty()) throw ConfigError(block.path(), "the sponge needs a mesh with open boundaries, or sides");
    }
    if (block.has("state")) {
        state_ = block.child("state");
        state_.expect_keys({"name", "params"});
        if (!state_.has("name")) throw ConfigError(state_.path() + ".name", "missing");
    }
}

Sponge::~Sponge() = default;

Real Sponge::strength(std::span<const Real> x) const
{
    Real d = width_;
    for (const auto& [axis, side] : sides_) d = std::min(d, ctx_->distance_to_face(axis, side, x));
    const Real s = 1 - d / width_;
    return s * s;
}

void Sponge::bind(const VariableSet& vars, const Hamiltonian& H)
{
    H_ = &H;
    vars_ = &vars;
    for (std::size_t i = 0; i < vars.size(); ++i) {
        if (vars[i].role == Role::Diagnostic) continue;
        const declib::SpacePtr V = vars.space(vars[i].name);
        relaxed_.push_back(i);
        rates_.push_back(std::make_shared<declib::Form>(means(V, ctx_->dim(), [this](std::span<const Real> x) { return strength(x); })));
        rates_.back()->scale(rate_);
        sources_.push_back(std::make_shared<declib::Form>(V->zeros()));
        pairings_.push_back(vars[i].boundary ? nullptr : declib::TopologicalPairing::create(V));
    }
}

void Sponge::set_reference(const State& x)
{
    for (std::size_t k = 0; k < relaxed_.size(); ++k)
        check(VecPointwiseMult(sources_[k]->global_vec(), rates_[k]->global_vec(), x[relaxed_[k]].global_vec()));
}

std::vector<declib::Expr> Sponge::expression(const StateExprs& x, const GradientExprs& dH) const
{
    (void)dH;
    const auto parameter = [](const std::shared_ptr<declib::Form>& f, const char* name) {
        return declib::Expr::parameter(std::shared_ptr<const declib::Form>(f), name);
    };
    std::vector<declib::Expr> out(x.size());
    for (std::size_t k = 0; k < relaxed_.size(); ++k)
        out[relaxed_[k]] = parameter(sources_[k], "rate x_ref") - declib::valuewise::multiply(parameter(rates_[k], "rate"), x.at(relaxed_[k]));
    return out;
}

void Sponge::statistics(Real t, const State& x, StatsRow& row) const
{
    (void)t;
    Gradient g = vars_->make_gradient();
    H_->gradient(x, g);
    Real power = 0;
    for (std::size_t k = 0; k < relaxed_.size(); ++k) {
        if (!pairings_[k]) continue;
        declib::Form y = sources_[k]->copy();
        check(VecPointwiseMult(y.global_vec(), rates_[k]->global_vec(), x[relaxed_[k]].global_vec()));
        y.scale(-1).axpy(1, *sources_[k]);
        power += PetscRealPart((*pairings_[k])(y, g[relaxed_[k]]));
    }
    row.add("sponge_energy_rate", power, Unit::energy() / Unit::time());
}

} // namespace gemina
