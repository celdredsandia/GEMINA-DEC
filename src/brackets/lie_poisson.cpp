#include "gemina/brackets/lie_poisson.hpp"

#include <petscvec.h>
#include <tuple>

#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/ic/scalar_field.hpp"
#include "gemina/models/prescribed_advection.hpp"

namespace gemina {

namespace {

void check(PetscErrorCode ierr)
{
    if (ierr) throw Error("lie-poisson: PETSc error");
}

/// Read-only local values of a form.
struct ReadArray {
    const declib::Form& f;
    const PetscScalar* a = nullptr;
    explicit ReadArray(const declib::Form& form) : f(form) { check(VecGetArrayRead(f.global_vec(), &a)); }
    ~ReadArray() { VecRestoreArrayRead(f.global_vec(), &a); }
};

/// Writable local values of a form.
struct WriteArray {
    declib::Form& f;
    PetscScalar* a = nullptr;
    explicit WriteArray(declib::Form& form) : f(form) { check(VecGetArray(f.global_vec(), &a)); }
    ~WriteArray() { VecRestoreArray(f.global_vec(), &a); }
};

PetscInt local_size(const declib::Form& f)
{
    PetscInt n;
    check(VecGetLocalSize(f.global_vec(), &n));
    return n;
}

} // namespace

struct LiePoissonBracket::Quantity {
    std::size_t index = 0;
    std::string name;
    bool density = false;                     // twisted scalar n-form
    std::unique_ptr<declib::Form> frozen;     // the form the linearizations hold
    std::shared_ptr<const declib::LieDerivative> L;
    declib::OpPtr T, TT;                      // w -> L_w a (frozen) and its pairing adjoint
    std::unique_ptr<declib::Form> range_tmp;
};

LiePoissonBracket::LiePoissonBracket(std::shared_ptr<const DecContext> ctx, const Config& block)
    : ctx_(std::move(ctx)), path_(block.path())
{
    block.expect_keys({"type", "transport", "per_variable", "momentum_advection", "coriolis", "density"});
    transport_ = block.child_or_empty("transport");
    (void)make_transport_scheme(transport_); // validate now
    per_variable_ = block.child_or_empty("per_variable");
    if (!per_variable_.is_null()) {
        if (!per_variable_.is_map()) throw ConfigError(per_variable_.path(), "expected a map from variable names to schemes");
        for (const auto& k : per_variable_.keys()) (void)make_transport_scheme(per_variable_.child(k));
    }
    const auto adv = block.get<std::string>("momentum_advection", "adjoint-fiber");
    if (adv == "velocity-gradient") velocity_gradient_ = true;
    else if (adv != "adjoint-fiber")
        throw ConfigError(block.child("momentum_advection").path(), "must be adjoint-fiber or velocity-gradient");

    const int n = ctx_->dim();
    if (block.has("coriolis") && !block.child("coriolis").is_null()) {
        const Config c = block.child("coriolis");
        if (n == 1) throw ConfigError(c.path(), "the Coriolis force needs dim 2 or 3");
        if (n == 2) {
            coriolis_kind_ = 2;
            if (c.is_map()) f_profile_ = make_scalar_field(c, *ctx_);
            else f_value_ = c.as<Real>();
        } else {
            if (!c.is_sequence() || c.size() != 3) throw ConfigError(c.path(), "in 3D give the vector 2 Omega as three numbers");
            coriolis_kind_ = 3;
            for (int a = 0; a < 3; ++a) two_omega_[a] = c.at(a).as<Real>();
        }
    }
    density_name_ = block.get<std::string>("density", "");
}

LiePoissonBracket::~LiePoissonBracket() = default;

std::vector<StateVariable> LiePoissonBracket::variables() const
{
    const int n = ctx_->dim();
    StateVariable m;
    m.name = "m";
    m.type = declib::FormType{n, declib::Orientation::Twisted, declib::Bundle::cotangent(n, declib::Orientation::Straight)};
    m.role = Role::Momentum;
    m.dH_name = "u";
    return {m};
}

void LiePoissonBracket::bind(const VariableSet& vars)
{
    im_ = vars.index("m");
    M_ = vars.space("m");
    U_ = vars.dual_space("m");
    u_frozen_ = std::make_unique<declib::Form>(U_->zeros());
    m_frozen_ = std::make_unique<declib::Form>(M_->zeros());
    tmpM_ = std::make_unique<declib::Form>(M_->zeros());
    tmpM2_ = std::make_unique<declib::Form>(M_->zeros());

    auto scheme_for = [this](const std::string& name) {
        if (!per_variable_.is_null() && per_variable_.has(name)) return make_transport_scheme(per_variable_.child(name));
        return make_transport_scheme(transport_);
    };
    // DecLib++'s Lie derivative L_u on a space, and its derivative in the vector field at the frozen form.
    auto lie = [this](const declib::SpacePtr& space, const std::shared_ptr<const declib::ExtrusionScheme>& scheme,
                      declib::LieOptions options, const declib::Form& frozen, const std::string& what) {
        try {
            auto L = declib::LieDerivative::create(*u_frozen_, space, scheme, options);
            auto T = L->vector_field_jacobian(frozen);
            return std::make_pair(L, T);
        } catch (const declib::Error& e) {
            throw ConfigError(path_, what + ": " + e.what());
        }
    };

    // Momentum: A w = L_w m with the chosen fiber term, frozen at (u, m).
    declib::LieOptions mopt;
    mopt.fiber = velocity_gradient_ ? declib::LieFiber::Gradient : declib::LieFiber::Adjoint;
    std::tie(Lm_, A_) = lie(M_, scheme_for("m"), mopt, *m_frozen_,
                            velocity_gradient_ ? "momentum_advection: velocity-gradient" : "momentum advection");
    AT_ = A_->pairing_adjoint();

    // Advected quantities: every scalar form other than m.
    for (std::size_t i = 0; i < vars.size(); ++i) {
        if (i == im_) continue;
        const auto& v = vars[i];
        if (v.role == Role::Field || v.role == Role::Momentum || v.type.bundle.kind() != declib::BundleKind::Scalar)
            throw ConfigError(path_, "lie-poisson cannot advect '" + v.name + "' (only scalar forms)");
        Quantity q;
        q.index = i;
        q.name = v.name;
        q.density = v.type.degree == ctx_->dim() && v.type.orientation == declib::Orientation::Twisted;
        auto space = vars.space(v.name);
        q.frozen = std::make_unique<declib::Form>(space->zeros());
        q.range_tmp = std::make_unique<declib::Form>(space->zeros());
        std::tie(q.L, q.T) = lie(space, scheme_for(v.name), {}, *q.frozen, "transport of '" + v.name + "'");
        q.TT = q.T->pairing_adjoint();
        quantities_.push_back(std::move(q));
    }

    if (coriolis_kind_) {
        const int n = ctx_->dim();
        std::string rho = density_name_;
        if (rho.empty()) rho = vars.contains("h") ? "h" : "rho";
        if (!vars.contains(rho))
            throw ConfigError(path_ + ".density", "the Coriolis force needs the density variable '" + rho + "'");
        irho_ = vars.index(rho);
        const auto& rt = vars[irho_].type;
        if (!(rt.degree == n && rt.orientation == declib::Orientation::Twisted && rt.bundle.kind() == declib::BundleKind::Scalar))
            throw ConfigError(path_ + ".density", "'" + rho + "' is not a twisted scalar density");
        if (local_size(vars.space(rho)->zeros()) * n != static_cast<PetscInt>(M_->local_size()))
            throw ConfigError(path_, "the density and the momentum do not share their cells (use twisted-on-primal)");
        if (coriolis_kind_ == 2) {
            // f at the cell centers: a straight 0-form, the dual of the densities.
            auto centers = vars.space(rho)->dual_space();
            const ScalarField* prof = f_profile_.get();
            const Real value = f_value_;
            f_ = std::make_unique<declib::Form>(centers->from_function(
                [prof, value](std::span<const Real> x, std::span<Scalar> out) { out[0] = prof ? (*prof)(x) : value; }));
        }
    }
}

void LiePoissonBracket::prepare(const State& x, const Gradient& frozen) const
{
    VecCopy(frozen[im_].global_vec(), u_frozen_->global_vec());
    VecCopy(x[im_].global_vec(), m_frozen_->global_vec());
    for (const auto& q : quantities_) VecCopy(x[q.index].global_vec(), q.frozen->global_vec());
}

const LiePoissonBracket::Quantity& LiePoissonBracket::quantity(std::size_t var) const
{
    for (const auto& q : quantities_)
        if (q.index == var) return q;
    throw Error("lie-poisson: variable " + std::to_string(var) + " is not advected");
}

void LiePoissonBracket::transport(std::size_t var, const declib::Form& w, declib::Form& out) const
{
    quantity(var).T->apply(w, out);
}

void LiePoissonBracket::diamond(std::size_t var, const declib::Form& B, declib::Form& out) const
{
    quantity(var).TT->apply(B, out);
}

void LiePoissonBracket::momentum_advection(const declib::Form& w, declib::Form& out) const
{
    A_->apply(w, out);
    if (velocity_gradient_) {
        // 1/2 (A - A^+): the skew part of the Lie derivative with the velocity-gradient fiber term.
        AT_->apply(w, *tmpM2_);
        out.scale(0.5).axpy(-0.5, *tmpM2_);
    }
    // With the adjoint fiber term A = K_m - K_m^+ is skew already.
}

void LiePoissonBracket::coriolis(const State& x, const declib::Form& w, declib::Form& mdot) const
{
    const int n = ctx_->dim();
    ReadArray rho(x[irho_]), ww(w);
    WriteArray md(mdot);
    const PetscInt cells = local_size(x[irho_]);
    if (coriolis_kind_ == 2) {
        ReadArray f(*f_);
        for (PetscInt c = 0; c < cells; ++c) {
            const PetscScalar rf = rho.a[c] * f.a[c];
            md.a[c * n + 0] += rf * ww.a[c * n + 1];
            md.a[c * n + 1] -= rf * ww.a[c * n + 0];
        }
    } else {
        const auto& O = two_omega_;
        for (PetscInt c = 0; c < cells; ++c) {
            const PetscScalar* u = ww.a + c * n;
            const PetscScalar r = rho.a[c];
            md.a[c * n + 0] -= r * (O[1] * u[2] - O[2] * u[1]);
            md.a[c * n + 1] -= r * (O[2] * u[0] - O[0] * u[2]);
            md.a[c * n + 2] -= r * (O[0] * u[1] - O[1] * u[0]);
        }
    }
}

void LiePoissonBracket::apply(const State& x, const Gradient& a, State& xdot) const
{
    const declib::Form& w = a[im_];
    declib::Form& mdot = xdot[im_];
    momentum_advection(w, *tmpM_);
    mdot.axpy(-1, *tmpM_);
    for (const auto& q : quantities_) {
        q.T->apply(w, *q.range_tmp);
        xdot[q.index].axpy(-1, *q.range_tmp);
        q.TT->apply(a[q.index], *tmpM_);
        mdot.axpy(1, *tmpM_);
    }
    if (coriolis_kind_) coriolis(x, w, mdot);
}

void LiePoissonBracket::statistics(const State& x, StatsRow& row) const
{
    for (const auto& q : quantities_) {
        if (!q.density) continue;
        PetscScalar s;
        VecSum(x[q.index].global_vec(), &s);
        row.add("mass_" + q.name, PetscRealPart(s));
    }
}

} // namespace gemina
