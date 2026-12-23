#include "gemina/variables/variable_set.hpp"

namespace gemina {

std::string to_string(Role role)
{
    switch (role) {
    case Role::Momentum: return "momentum";
    case Role::Active: return "active";
    case Role::Inactive: return "inactive";
    case Role::Field: return "field";
    case Role::Diagnostic: return "diagnostic";
    }
    return "unknown";
}

Unit coefficient_unit(const StateVariable& v) { return Unit::value(v.name) * Unit::length(v.type.degree); }

VariableSet::VariableSet(std::shared_ptr<const DecContext> ctx) : ctx_(std::move(ctx)) {}

void VariableSet::add(StateVariable v, const std::string& config_path)
{
    if (state_space_) throw Error("VariableSet::add after the state space was built");
    if (v.name.empty()) throw ConfigError(config_path, "a variable needs a name");
    if (contains(v.name)) throw ConfigError(config_path, "variable name '" + v.name + "' is used twice");
    if (v.type.degree < 0 || v.type.degree > ctx_->dim())
        throw ConfigError(config_path, "degree " + std::to_string(v.type.degree) + " is outside 0.." +
                                           std::to_string(ctx_->dim()));
    if (v.boundary && v.type.degree == ctx_->dim())
        throw ConfigError(config_path, "the boundary variable '" + v.name + "' needs a degree below the dimension");
    vars_.push_back(std::move(v));
}

std::size_t VariableSet::index(const std::string& name) const
{
    for (std::size_t i = 0; i < vars_.size(); ++i)
        if (vars_[i].name == name) return i;
    throw Error("no variable named '" + name + "'");
}

bool VariableSet::contains(const std::string& name) const
{
    for (const auto& v : vars_)
        if (v.name == name) return true;
    return false;
}

declib::SpacePtr VariableSet::space(std::size_t i) const
{
    const StateVariable& v = vars_.at(i);
    const declib::SpacePtr s = ctx_->space(v.type);
    return v.boundary ? s->boundary_space() : s;
}

declib::SpacePtr VariableSet::space(const std::string& name) const { return space(index(name)); }

declib::SpacePtr VariableSet::dual_space(const std::string& name) const { return space(name)->dual_space(); }

const declib::MultiSpacePtr& VariableSet::state_space() const
{
    if (!state_space_) {
        if (vars_.empty()) throw Error("the model has no variables");
        std::vector<declib::SpacePtr> spaces;
        std::vector<std::string> names;
        for (std::size_t i = 0; i < vars_.size(); ++i) {
            spaces.push_back(space(i));
            names.push_back(vars_[i].name);
        }
        state_space_ = declib::MultiFormSpace::create(std::move(spaces), std::move(names));
    }
    return state_space_;
}

const declib::MultiSpacePtr& VariableSet::gradient_space() const
{
    if (!gradient_space_) gradient_space_ = state_space()->dual_space();
    return gradient_space_;
}

State VariableSet::make_state() const { return state_space()->zeros(); }

Gradient VariableSet::make_gradient() const { return gradient_space()->zeros(); }

} // namespace gemina
