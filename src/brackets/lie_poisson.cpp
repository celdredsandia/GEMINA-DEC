#include "gemina/brackets/lie_poisson.hpp"

#include <petscvec.h>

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
    int degree = 0;
    bool density = false; // twisted scalar n-form
    std::unique_ptr<declib::Form> frozen, dfrozen;
    declib::OpPtr J1, d1, J1T, d1T; // k >= 1: w -> d (J1 w)
    declib::OpPtr J2, J2T;          // k < n:  w -> J2 w = i_w da
    declib::OpPtr dk;               // d on the quantity
    std::unique_ptr<declib::Form> lower, lower_dual, range_tmp, dual_tmp;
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
    for (int a = 0; a < n; ++a)
        if (!ctx_->periodic()[a])
            throw ConfigError(path_, "lie-poisson needs a periodic mesh (walls and open boundaries are not supported yet)");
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
    const int n = ctx_->dim();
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
    auto wrap = [this](auto&& build, const std::string& what) {
        try {
            return build();
        } catch (const declib::Error& e) {
            throw ConfigError(path_, what + ": " + e.what());
        }
    };

    // Momentum: K_m w = d i_w m with the weights frozen at (u, m).
    const auto mscheme = scheme_for("m");
    wrap(
        [&] {
            auto ip = declib::InteriorProduct::create(U_, M_, mscheme);
            auto J = ip->approximate_jacobian_left(*u_frozen_, *m_frozen_);
            auto lower = ctx_->space(declib::FormType{n - 1, declib::Orientation::Twisted,
                                                      declib::Bundle::cotangent(n, declib::Orientation::Straight)});
            auto d = declib::CovariantExteriorDerivative::create(lower);
            Km_ = J;
            KmT_ = J->pairing_adjoint();
            Quantity q; // reuse the chain storage for the momentum's d
            q.d1 = d;
            q.d1T = d->pairing_adjoint();
            q.lower = std::make_unique<declib::Form>(lower->zeros());
            q.lower_dual = std::make_unique<declib::Form>(lower->dual_space()->zeros());
            q.index = im_;
            q.name = "m";
            q.degree = n;
            quantities_.insert(quantities_.begin(), std::move(q));
            return 0;
        },
        "momentum advection");
    if (velocity_gradient_) {
        wrap(
            [&] {
                auto G = declib::VelocityGradient::create(U_, M_);
                G_ = G;
                gradw_ = std::make_unique<declib::Form>(G->range()->zeros());
                return 0;
            },
            "momentum_advection: velocity-gradient");
    }

    // Advected quantities: every scalar form other than m.
    for (std::size_t i = 0; i < vars.size(); ++i) {
        if (i == im_) continue;
        const auto& v = vars[i];
        if (v.role == Role::Field || v.role == Role::Momentum || v.type.bundle.kind() != declib::BundleKind::Scalar)
            throw ConfigError(path_, "lie-poisson cannot advect '" + v.name + "' (only scalar forms)");
        Quantity q;
        q.index = i;
        q.name = v.name;
        q.degree = v.type.degree;
        q.density = v.type.degree == n && v.type.orientation == declib::Orientation::Twisted;
        auto space = vars.space(v.name);
        auto scheme = scheme_for(v.name);
        q.frozen = std::make_unique<declib::Form>(space->zeros());
        q.range_tmp = std::make_unique<declib::Form>(space->zeros());
        q.dual_tmp = std::make_unique<declib::Form>(space->dual_space()->zeros());
        wrap(
            [&] {
                if (q.degree >= 1) {
                    auto ip = declib::InteriorProduct::create(U_, space, scheme);
                    q.J1 = ip->approximate_jacobian_left(*u_frozen_, *q.frozen);
                    q.J1T = q.J1->pairing_adjoint();
                    auto lower = ctx_->space(declib::FormType{q.degree - 1, v.type.orientation, declib::Bundle::scalar()});
                    q.d1 = declib::ExteriorDerivative::create(lower);
                    q.d1T = q.d1->pairing_adjoint();
                    q.lower = std::make_unique<declib::Form>(lower->zeros());
                    q.lower_dual = std::make_unique<declib::Form>(lower->dual_space()->zeros());
                }
                if (q.degree < n) {
                    q.dk = declib::ExteriorDerivative::create(space);
                    auto upper = q.dk->range();
                    q.dfrozen = std::make_unique<declib::Form>(upper->zeros());
                    auto ip = declib::InteriorProduct::create(U_, upper, scheme);
                    q.J2 = ip->approximate_jacobian_left(*u_frozen_, *q.dfrozen);
                    q.J2T = q.J2->pairing_adjoint();
                }
                return 0;
            },
            "transport of '" + v.name + "'");
        quantities_.push_back(std::move(q));
    }

    if (coriolis_kind_) {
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
    for (const auto& q : quantities_) {
        if (q.index == im_) continue;
        VecCopy(x[q.index].global_vec(), q.frozen->global_vec());
        if (q.dk) q.dk->apply(*q.frozen, *q.dfrozen);
    }
}

void LiePoissonBracket::transport(std::size_t var, const declib::Form& w, declib::Form& out) const
{
    for (const auto& q : quantities_) {
        if (q.index != var || q.index == im_) continue;
        out.fill(0);
        if (q.J1) {
            q.J1->apply(w, *q.lower);
            q.d1->apply_add(*q.lower, out, 1.0);
        }
        if (q.J2) q.J2->apply_add(w, out, 1.0);
        return;
    }
    throw Error("lie-poisson: '" + std::to_string(var) + "' is not an advected variable");
}

void LiePoissonBracket::diamond(std::size_t var, const declib::Form& B, declib::Form& out) const
{
    for (const auto& q : quantities_) {
        if (q.index != var || q.index == im_) continue;
        out.fill(0);
        if (q.J1) {
            q.d1T->apply(B, *q.lower_dual);
            q.J1T->apply_add(*q.lower_dual, out, 1.0);
        }
        if (q.J2) q.J2T->apply_add(B, out, 1.0);
        return;
    }
    throw Error("lie-poisson: '" + std::to_string(var) + "' is not an advected variable");
}

void LiePoissonBracket::fiber_gradient(const declib::Form& w, declib::Form& out) const
{
    // (F w)_a = sum_b G(w)[b n + a] m_b, cell by cell.
    const int n = ctx_->dim();
    G_->apply(w, *gradw_);
    ReadArray g(*gradw_), m(*m_frozen_);
    WriteArray o(out);
    const PetscInt cells = local_size(out) / n;
    for (PetscInt c = 0; c < cells; ++c)
        for (int a = 0; a < n; ++a) {
            PetscScalar s = 0;
            for (int b = 0; b < n; ++b) s += g.a[c * n * n + b * n + a] * m.a[c * n + b];
            o.a[c * n + a] = s;
        }
}

void LiePoissonBracket::fiber_gradient_adjoint(const declib::Form& v, declib::Form& out) const
{
    // y[b n + a] = m_b v_a, then G^T y; U and M share their layout.
    const int n = ctx_->dim();
    {
        ReadArray vv(v), m(*m_frozen_);
        WriteArray y(*gradw_);
        const PetscInt cells = local_size(v) / n;
        for (PetscInt c = 0; c < cells; ++c)
            for (int a = 0; a < n; ++a)
                for (int b = 0; b < n; ++b) y.a[c * n * n + b * n + a] = m.a[c * n + b] * vv.a[c * n + a];
    }
    declib::Form tmp = U_->zeros();
    G_->apply_transpose(*gradw_, tmp);
    VecCopy(tmp.global_vec(), out.global_vec());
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
    const Quantity& mq = quantities_.front();
    // Momentum self-advection: -(K w - K^+ w), K w = d (J w).
    Km_->apply(w, *mq.lower);
    mq.d1->apply(*mq.lower, *tmpM_);
    mq.d1T->apply(w, *mq.lower_dual);
    KmT_->apply(*mq.lower_dual, *tmpM2_);
    if (velocity_gradient_) {
        // K = K_m + F with the fiber term F w = G(w)^T m, applied as 1/2 (K - K^+).
        declib::Form f = M_->zeros();
        fiber_gradient(w, f);
        tmpM_->axpy(1, f);
        fiber_gradient_adjoint(w, f);
        tmpM2_->axpy(1, f);
        mdot.axpy(-0.5, *tmpM_);
        mdot.axpy(0.5, *tmpM2_);
    } else {
        mdot.axpy(-1, *tmpM_);
        mdot.axpy(1, *tmpM2_);
    }
    // Transport and diamond terms.
    for (std::size_t k = 1; k < quantities_.size(); ++k) {
        const Quantity& q = quantities_[k];
        transport(q.index, w, *q.range_tmp);
        xdot[q.index].axpy(-1, *q.range_tmp);
        diamond(q.index, a[q.index], *tmpM_);
        mdot.axpy(1, *tmpM_);
    }
    if (coriolis_kind_) coriolis(x, w, mdot);
}

void LiePoissonBracket::statistics(const State& x, StatsRow& row) const
{
    for (std::size_t k = 1; k < quantities_.size(); ++k) {
        const Quantity& q = quantities_[k];
        if (!q.density) continue;
        PetscScalar s;
        VecSum(x[q.index].global_vec(), &s);
        row.add("mass_" + q.name, PetscRealPart(s));
    }
}

} // namespace gemina
