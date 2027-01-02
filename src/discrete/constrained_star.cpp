#include "gemina/discrete/constrained_star.hpp"

#include <cmath>
#include <memory>
#include <optional>
#include <string>
#include <utility>

#include <declib/manifold/discrete_manifold.hpp>
#include <declib/operators/essential.hpp>
#include <declib/operators/pairing.hpp>
#include <petscvec.h>

#include "gemina/core/errors.hpp"
#include "gemina/core/types.hpp"
#include "gemina/discrete/hodge_options.hpp"

namespace gemina {

namespace {

void check(PetscErrorCode ierr, const char* what)
{
    if (ierr) throw Error(std::string("constrained star: PETSc error in ") + what);
}

/// The signs of the pairing of @p from with @p to, as a diagonal map between the two.
declib::OpPtr pairing_signs(const declib::SpacePtr& from, const declib::SpacePtr& to)
{
    declib::Form signs = from->zeros();
    Vec s = declib::TopologicalPairing::signs(*from);
    check(VecCopy(s, signs.global_vec()), "VecCopy");
    check(VecDestroy(&s), "VecDestroy");
    return declib::layout_identity(from, to) * declib::diagonal(std::move(signs));
}

/// A symmetric map K of the coefficients of one space that remembers its last result.
class Remembered {
public:
    explicit Remembered(declib::OpPtr K) : K_(std::move(K)) {}

    /// y = K r, by scaling the last result when r is a multiple of the last argument to round-off.
    void apply(const declib::Form& r, declib::Form& y) const
    {
        if (r_ && norm_ > 0) {
            PetscScalar c = 0;
            check(VecDot(r.global_vec(), r_->global_vec(), &c), "VecDot");
            c /= norm_ * norm_;
            check(VecWAXPY(tmp_->global_vec(), -c, r_->global_vec(), r.global_vec()), "VecWAXPY");
            if (tmp_->norm2() <= 1e-15 * std::abs(c) * norm_) {
                check(VecAXPBY(y.global_vec(), c, 0.0, y_->global_vec()), "VecAXPBY");
                return;
            }
        }
        if (!r_) {
            r_.emplace(K_->domain()->zeros());
            y_.emplace(K_->range()->zeros());
            tmp_.emplace(K_->domain()->zeros());
        }
        norm_ = 0; // nothing to reuse if the solve throws
        K_->apply(r, *y_);
        check(VecCopy(r.global_vec(), r_->global_vec()), "VecCopy");
        check(VecCopy(y_->global_vec(), y.global_vec()), "VecCopy");
        norm_ = r_->norm2();
    }
    [[nodiscard]] const declib::OpPtr& op() const { return K_; }

private:
    declib::OpPtr K_;
    mutable std::optional<declib::Form> r_, y_, tmp_;
    mutable Real norm_ = 0;
};

/// S = K T (K on the range) or T K (K on the domain), with K symmetric and T the signs of the pairing.
class ConstrainedStar final : public declib::LinearOperator {
public:
    ConstrainedStar(declib::OpPtr signs, declib::OpPtr K, bool on_range, std::string name)
        : T_(std::move(signs)), K_(std::move(K)), on_range_(on_range), name_(std::move(name))
    {
    }
    [[nodiscard]] const declib::SpacePtr& domain() const override { return T_->domain(); }
    [[nodiscard]] const declib::SpacePtr& range() const override { return T_->range(); }
    void apply(const declib::Form& x, declib::Form& y) const override
    {
        declib::Form t = K_.op()->domain()->zeros();
        if (on_range_) {
            T_->apply(x, t);
            K_.apply(t, y);
        } else {
            K_.apply(x, t);
            T_->apply(t, y);
        }
    }
    void apply_transpose(const declib::Form& y, declib::Form& x) const override
    {
        declib::Form t = K_.op()->domain()->zeros();
        if (on_range_) {
            K_.apply(y, t);
            T_->apply_transpose(t, x);
        } else {
            T_->apply_transpose(y, t);
            K_.apply(t, x);
        }
    }
    [[nodiscard]] Mat assemble(MatType) const override
    {
        throw Error("E of D is a solve with this hodge_star and has no sparse matrix, which the implicit Runge-Kutta "
                    "methods need: use energy-conserving or a staggered method, or a star with sparse_side: dual without walls");
    }
    [[nodiscard]] std::string name() const override { return name_; }

private:
    declib::OpPtr T_;
    Remembered K_;
    bool on_range_;
    std::string name_;
};

/// Whether @p A couples the dofs that @p P keeps to those it drops (by one random form).
bool couples(const declib::OpPtr& A, const declib::OpPtr& P)
{
    declib::Form x = A->domain()->zeros();
    PetscRandom r;
    check(PetscRandomCreate(PetscObjectComm(reinterpret_cast<PetscObject>(x.global_vec())), &r), "PetscRandomCreate");
    check(VecSetRandom(x.global_vec(), r), "VecSetRandom");
    check(PetscRandomDestroy(&r), "PetscRandomDestroy");
    const declib::Form y = (*A)((*P)(x));
    declib::Form dropped = y.copy();
    dropped.axpy(-1, (*P)(y));
    return dropped.norm2() > 1e-13 * y.norm2();
}

} // namespace

declib::OpPtr constrained_star(const declib::SpacePtr& from, const declib::SpacePtr& to, const declib::HodgeOptions& options,
                               declib::MaterialPtr material, const std::vector<declib::BoundaryRegion>& walls, declib::OpPtr extra)
{
    declib::HodgeOptions o = options;
    o.collocation_variant = declib::CollocationVariant::Mass;
    o.galerkin_variant = declib::GalerkinVariant::Mass;
    const int k = to->type().degree;
    const bool dual = o.sparse_source(k, to->manifold().dimension()) == declib::Complex::Dual;
    const declib::OpPtr T = pairing_signs(from, to);
    const std::string name = "Hodge star with walls";

    if (dual) {
        if (extra) throw Error("constrained_star: an operator added to the mass matrix needs the star whose primal side is sparse");
        // M~ on D. The projection acts on D through the layout it shares with E.
        const declib::OpPtr M = mass_matrix(from, o, material ? material->reciprocal() : nullptr);
        if (walls.empty()) return T * M;
        const declib::OpPtr L = declib::layout_identity(from, to), P = declib::layout_identity(to, from) * declib::boundary_projection(to, walls) * L;
        if (!couples(M, P)) return T * (P * M * P);
        const declib::OpPtr Q = declib::identity(from) - P;
        declib::KSPOptions ko = o.inverse_solver;
        ko.ksp_type = KSPCG;
        ko.pc_type = PCJACOBI;
        const declib::OpPtr wall_solve = declib::inverse(Q * M * Q + P, ko);
        const declib::OpPtr K = P * M * (declib::identity(from) - Q * wall_solve * Q * M) * P;
        return std::make_shared<ConstrainedStar>(T, K, false, name);
    }
    declib::OpPtr K;
    if (walls.empty() && !extra) {
        // DecLib++'s inverse star, which knows the exact solves of tensor-product matrices: K = S T^-1, and T^-1 = T^T.
        const declib::OpPtr back = declib::layout_identity(to, from);
        declib::Form signs = to->zeros();
        Vec s = declib::TopologicalPairing::signs(*from);
        check(VecCopy(s, signs.global_vec()), "VecCopy");
        check(VecDestroy(&s), "VecDestroy");
        K = declib::OpPtr(declib::HodgeStar::create(from, o, material ? material->reciprocal() : nullptr)) * back *
            declib::diagonal(std::move(signs));
    } else {
        const auto star = declib::HodgeStar::create(to, o, std::move(material));
        const declib::OpPtr mass = mass_matrix_of(*star), M = extra ? mass + extra : mass;
        const declib::OpPtr P = walls.empty() ? declib::identity(to) : declib::OpPtr(declib::boundary_projection(to, walls));
        declib::KSPOptions ko = o.inverse_solver;
        ko.ksp_type = KSPCG;
        // Galerkin mass matrices: the tensor product of the reference grid, scaled, without the values in the walls.
        if (const declib::OpPtr near = star->mass_approximate_inverse(walls))
            ko.approximate_inverse = near * declib::layout_identity(to, near->domain());
        else
            ko.pc_type = PCJACOBI;
        K = P * declib::inverse(P * M * P + (declib::identity(to) - P), ko) * P;
    }
    return std::make_shared<ConstrainedStar>(T, K, true, name);
}

} // namespace gemina
