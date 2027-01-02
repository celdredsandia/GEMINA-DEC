#include "gemina/functionals/electric_step.hpp"

#include <petscvec.h>

#include "gemina/core/errors.hpp"
#include "gemina/discrete/absorbing_boundary.hpp"
#include "gemina/discrete/constrained_star.hpp"
#include "gemina/discrete/sampled_material.hpp"

namespace gemina {

namespace {

/// The diagonal of a diagonal operator from a space to itself.
declib::Form diagonal_entries(const declib::OpPtr& A)
{
    declib::Form ones = A->domain()->zeros();
    ones.fill(1);
    return (*A)(ones);
}

} // namespace

std::string ElectricStep::obstacle(const MaxwellHamiltonian& H, Conduction how, bool uniform_sigma, bool open, bool magnetization, bool hall)
{
    if (how == Conduction::Midpoint) return "";
    if (hall) return "a Hall current has no exact step: use conduction: midpoint";
    if (magnetization) return "magnetization relaxation has no exact step: use conduction: midpoint";
    if (H.stars().electric.is_diagonal() || (uniform_sigma && H.uniform_permittivity() && !open)) return "";
    return open ? "with another star than the diagonal one and open boundaries there is no exact step: use conduction: midpoint"
                : "with another star than the diagonal one it needs a constant epsilon and conductivity";
}

ElectricStep::ElectricStep(const DecContext& ctx, const MaxwellHamiltonian& H, Conduction how, std::optional<Conductor> conductor,
                           const AbsorbingBoundary* open, Real magnetization, declib::MaterialPtr relaxation, declib::MaterialPtr relaxation_low,
                           declib::OpPtr hall)
    : ctx_(&ctx), H_(&H), how_(how), conductor_(std::move(conductor)), open_(open), magnetization_(magnetization), relaxation_(std::move(relaxation)),
      relaxation_low_(std::move(relaxation_low)), hall_(std::move(hall)), flux_(H.electric_star()->domain()),
      edges_(H.electric_star()->range())
{
    namespace vw = declib::valuewise;
    if (const std::string why = obstacle(H, how, !conductor_ || conductor_->uniform, open != nullptr, magnetization > 0, hall_ != nullptr); !why.empty()) throw Error(why);
    declib::Form signs = flux_->zeros();
    Vec s = declib::TopologicalPairing::signs(*flux_);
    PetscCallAbort(PETSC_COMM_WORLD, VecCopy(s, signs.global_vec()));
    PetscCallAbort(PETSC_COMM_WORLD, VecDestroy(&s));
    const declib::OpPtr sign = declib::diagonal(std::move(signs));
    to_edges_ = declib::layout_identity(flux_, edges_) * sign;
    to_flux_ = sign * declib::layout_identity(edges_, flux_);

    if (magnetization_ > 0) {
        // The pairing of H with a dE, whose signs are those of B.
        const declib::OpPtr star = H.face_star_of(relaxation_, relaxation_low_).star;
        const declib::SpacePtr& faces = star->domain();
        declib::Form sb = faces->zeros();
        Vec b = declib::TopologicalPairing::signs(*faces);
        PetscCallAbort(PETSC_COMM_WORLD, VecCopy(b, sb.global_vec()));
        PetscCallAbort(PETSC_COMM_WORLD, VecDestroy(&b));
        curl_ = declib::ExteriorDerivative::create(edges_);
        face_mass_ = declib::diagonal(std::move(sb)) * declib::layout_identity(star->range(), faces) * star;
    } else if (hall_) {
        // a solve
    } else if (H.stars().electric.is_diagonal()) {
        // E = S D with S diagonal, so that the rate is S (M_sigma + K).
        const declib::Form S = vw::abs(diagonal_entries(H.electric_star() * declib::layout_identity(edges_, flux_)));
        rate_ = std::make_unique<declib::Form>(edges_->zeros());
        if (conductor_) rate_->axpy(1, diagonal_entries(conductor_->mass));
        if (open_) {
            const declib::Form heat = rate_->copy();
            rate_->axpy(1, diagonal_entries(open_->admittance()));
            // No rate, no heat: the quotient is taken with a rate that is never zero.
            declib::Form tiny = edges_->zeros();
            tiny.fill(1e-200);
            heating_ = std::make_unique<declib::Form>(vw::divide(heat, *rate_ + tiny));
        }
        *rate_ = vw::multiply(*rate_, S);
    } else if (!open_ && H.uniform_permittivity() && (!conductor_ || conductor_->uniform)) {
        rate_ = std::make_unique<declib::Form>(edges_->zeros());
        rate_->fill(conductor_ ? *conductor_->uniform / *H.uniform_permittivity() : 0);
    }
}

bool ElectricStep::prepare(Real h)
{
    if (h == h_) return false;
    h_ = h;
    if (rate_) {
        factors_ = std::make_unique<ConductionFactors>(conduction_factors(*rate_, h, how_));
        if (heating_)
            for (declib::Form* f : {&factors_->dd, &factors_->da, &factors_->aa}) *f = declib::valuewise::multiply(*f, *heating_);
        return false;
    }
    if (magnetization_ > 0 || hall_ || (conductor_ && conductor_->tensor) || H_->stars().electric.sparse_from[1] == declib::Complex::Dual) {
        ImplicitField::Part rest;
        const auto add = [&rest](const declib::OpPtr& op, const declib::OpPtr& low) {
            rest = rest.op ? ImplicitField::Part{rest.op + op, rest.low + low} : ImplicitField::Part{op, low};
        };
        if (conductor_) add((h / 2) * conductor_->mass, (h / 2) * conductor_->low);
        if (open_) add((h / 2) * open_->admittance(), (h / 2) * open_->admittance());
        if (magnetization_ > 0) {
            const auto curls = ImplicitField::Maps(*H_).curl_curl(H_->face_star_of(relaxation_, relaxation_low_));
            add((h / 2 * magnetization_) * curls.op, (h / 2 * magnetization_) * curls.low);
        }
        if (hall_) rest.skew = (h / 2) * hall_;
        solve_ = std::make_shared<ImplicitField>(*H_, H_->edge_mass(), rest, "electric_step_");
        return true;
    }
    // E is the field of the flux D + h a / 2 in a medium of permittivity eps + h/2 sigma, with h/2 K added on the open faces.
    const PointFunction eps = [this](std::span<const Real> x) { return H_->permittivity(x); };
    declib::MaterialPtr medium;
    if (CellAverage::applies(*ctx_, H_->stars().electric)) {
        const CellAverage cells(*ctx_);
        medium = cells.material([=, this](std::span<const Real> x, std::span<Real> v) {
            cells.layered(eps, x, v);
            if (!conductor_) return;
            std::array<Real, 3> s{};
            cells.conduction(conductor_->sigma, eps, x, s);
            for (int a = 0; a < 3; ++a) v[a] += h / 2 * s[a];
        }, declib::FieldKind::OneForm);
    } else {
        medium = sampled_material(*ctx_, [this, h, eps](std::span<const Real> x) { return eps(x) + (conductor_ ? h / 2 * conductor_->sigma(x) : 0); },
                                  InterfaceMean::Arithmetic);
    }
    solve_ = constrained_star(flux_, edges_, H_->stars().electric, medium, ctx_->regions(BoundaryType::SlipWall),
                              open_ ? (h / 2) * open_->admittance() : nullptr);
    return true;
}

ElectricStep::Result ElectricStep::expressions(declib::Expr D, declib::Expr impulse, std::vector<declib::Expr>& args) const
{
    namespace vw = declib::valuewise;
    using declib::Expr;
    Result r;
    if (!rate_) {
        const Expr E = (*solve_)(D + 0.5 * impulse);
        r.D = D + impulse;
        Expr lost;
        if (conductor_) {
            lost = h_ * (*conductor_->mass)(E);
            r.heat = vw::multiply(lost, E);
        }
        if (open_) {
            const Expr out = h_ * (*open_->admittance())(E);
            lost = lost ? lost + out : out;
        }
        if (magnetization_ > 0) {
            const Expr dE = (*curl_)(E), flux = (h_ * magnetization_) * (*face_mass_)(dE);
            r.face_heat = vw::multiply(flux, dE);
            const Expr back = (*declib::transpose(curl_))(flux);
            lost = lost ? lost + back : back;
        }
        if (hall_) {
            const Expr across = h_ * (*hall_)(E);
            lost = lost ? lost + across : across;
        }
        const Expr flux = (*to_flux_)(lost);
        r.D = r.D - (H_->flux_mask() ? (*H_->flux_mask())(flux) : flux);
        return r;
    }
    const auto leaf = [&](const char* name) {
        args.push_back(Expr::argument(edges_, name));
        return args.back();
    };
    const Expr decay = leaf("decay"), gain = leaf("gain"), dd = leaf("dd"), da = leaf("da"), aa = leaf("aa");
    const auto like = declib::layout_identity(edges_, flux_);
    r.D = vw::multiply((*like)(decay), D) + vw::multiply((*like)(gain), impulse);
    const auto heat = [&](const Expr& a, const Expr& E) { return vw::multiply((*to_edges_)(a), E); };
    if (!conductor_) return r;
    if (how_ == Conduction::Midpoint) {
        const Expr X = D + 0.5 * impulse; // the mean of the ends over the gain
        r.heat = vw::multiply(dd, heat(X, H_->electric_field(X)));
    } else {
        const Expr E = H_->electric_field(D), Ep = H_->electric_field(impulse);
        r.heat = vw::multiply(dd, heat(D, E)) + vw::multiply(da, heat(D, Ep) + heat(impulse, E)) + vw::multiply(aa, heat(impulse, Ep));
    }
    return r;
}

void ElectricStep::append(std::vector<const declib::Form*>& in) const
{
    if (!rate_) return;
    for (const declib::Form* c : {&factors_->decay, &factors_->gain, &factors_->dd, &factors_->da, &factors_->aa}) in.push_back(c);
}

} // namespace gemina
