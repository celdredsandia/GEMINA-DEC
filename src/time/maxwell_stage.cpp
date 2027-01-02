#include "gemina/time/maxwell_stage.hpp"

#include <petscvec.h>

#include "gemina/brackets/born_infeld.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/discrete/absorbing_boundary.hpp"

namespace gemina {

std::unique_ptr<MaxwellStage> MaxwellStage::create(const System& system)
{
    const auto of = metriplectic_target(system);
    if (!of.system || !of.terms.at(0) || !of.system->metric_brackets(of.terms).empty() || !of.system->forcings_staggered(of.terms)) return nullptr;
    const auto& brackets = of.system->poisson_brackets();
    const auto* H = dynamic_cast<const MaxwellHamiltonian*>(&of.system->hamiltonian());
    const auto* fields = brackets.size() == 1 ? dynamic_cast<const BornInfeldBracket*>(brackets.front().get()) : nullptr;
    if (!H || !fields) return nullptr;
    return std::unique_ptr<MaxwellStage>(new MaxwellStage(system, *of.system, *H, fields->open_faces()));
}

MaxwellStage::MaxwellStage(const System& system, const MetriplecticSystem& model, const MaxwellHamiltonian& H, const AbsorbingBoundary* open)
    : system_(&system), H_(&H), open_(open), iD_(model.variables().index("D")), iB_(model.variables().index("B")), maps_(H),
      back_(declib::OpPtr(declib::ExteriorDerivative::create(H.magnetic_star()->range())) * H.magnetic_star()),
      E_(std::make_unique<declib::Form>(maps_.edges->zeros()))
{
    if (H.flux_mask()) back_ = H.flux_mask() * back_;
}

void MaxwellStage::prepare(Real h)
{
    if (h == h_) return;
    h_ = h;
    assemblies_ += 1;
    const auto waves = maps_.curl_curl(H_->face_star());
    ImplicitField::Part rest{(h * h) * waves.op, (h * h) * waves.low};
    if (open_) rest = {rest.op + h * open_->admittance(), rest.low + h * open_->admittance()};
    field_ = std::make_unique<ImplicitField>(*H_, H_->edge_mass(), rest, "time_");
}

declib::SolveResult MaxwellStage::solve(Real t, Real h, const State& R, State& Y)
{
    prepare(h);
    if (!f_) {
        f_ = std::make_unique<State>(R.space_ptr()->zeros());
        zero_ = std::make_unique<State>(R.space_ptr()->zeros());
    }
    // r = R + h F(t, 0), the part that does not depend on the fields.
    system_->rhs(t, *zero_, *f_);
    PetscCallAbort(PETSC_COMM_WORLD, VecCopy(R.global_vec(), Y.global_vec()));
    Y.axpy(h, *f_);
    declib::Form &D = Y[iD_], &B = Y[iB_];

    declib::Form rhs = D.copy();
    rhs.axpy(h, (*back_)(B));
    const declib::SolveResult r = field_->solve(rhs, *E_);
    B.axpy(-h, (*maps_.curl)(*E_));
    D.axpy(h, (*back_)(B));
    if (open_) {
        declib::Form out = (*maps_.to_flux)((*open_->admittance())(*E_));
        if (H_->flux_mask()) out = (*H_->flux_mask())(out);
        D.axpy(-h, out);
    }
    // The other variables, such as the work of a forcing, follow the fields.
    if (Y.size() > 2) {
        system_->rhs(t, Y, *f_);
        for (std::size_t i = 0; i < Y.size(); ++i) {
            if (i == iD_ || i == iB_) continue;
            Y[i].fill(0).axpy(1, R[i]).axpy(h, (*f_)[i]);
        }
    }
    return r;
}

} // namespace gemina
