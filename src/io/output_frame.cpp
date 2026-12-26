#include "gemina/io/output_frame.hpp"

#include <petscvec.h>

#include "gemina/core/errors.hpp"

namespace gemina {

namespace {

/// @p to = @p size @p from, value by value (two spaces of the same type on meshes of the same topology).
void copy_scaled(const declib::Form& from, Real size, declib::Form& to)
{
    PetscInt a = 0, b = 0;
    PetscErrorCode e = VecGetLocalSize(from.global_vec(), &a);
    if (!e) e = VecGetLocalSize(to.global_vec(), &b);
    if (e || a != b) throw Error("output: the scaled and the written field are laid out differently");
    if (!e) e = VecCopy(from.global_vec(), to.global_vec());
    if (!e) e = VecScale(to.global_vec(), size);
    if (e) throw Error("output: PETSc error");
}

} // namespace

OutputFrame::OutputFrame(const VariableSet& vars, bool scaled) : vars_(vars)
{
    if (!vars.context().scales() || scaled) return;
    converted_ = std::make_unique<VariableSet>(vars.context().configured());
    for (const auto& v : vars.all()) converted_->add(v);
}

const State& OutputFrame::state(const State& x)
{
    if (!converted_) return x;
    if (!buffer_) buffer_ = std::make_unique<State>(converted_->make_state());
    for (std::size_t i = 0; i < vars_.size(); ++i)
        copy_scaled(x[i], vars_.context().size(coefficient_unit(vars_[i])), (*buffer_)[i]);
    return *buffer_;
}

declib::Form OutputFrame::field(const declib::Form& f, const Unit& unit) const
{
    if (!converted_) return f.copy();
    declib::Form out = converted_->context().space(f.type())->zeros();
    copy_scaled(f, vars_.context().size(unit), out);
    return out;
}

StatsRow OutputFrame::row(const StatsRow& row) const
{
    if (!converted_) return row;
    StatsRow out;
    for (std::size_t i = 0; i < row.entries().size(); ++i) {
        const auto& [name, v] = row.entries()[i];
        const Unit& unit = row.unit(i);
        if (!unit.known())
            throw Error("statistic '" + name + "' has no unit, so a run with scales cannot write it in physical units "
                        "(output.units: scaled writes it as the solver holds it)");
        out.add(name, v * vars_.context().size(unit), Unit::one());
    }
    return out;
}

} // namespace gemina
