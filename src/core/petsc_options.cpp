#include "gemina/core/petsc_options.hpp"

#include <cctype>
#include <sstream>
#include <utility>
#include <vector>

#include <petscsys.h>

namespace gemina {

namespace {

bool is_option_name(const std::string& tok)
{
    return tok.size() > 1 && tok[0] == '-' && std::isalpha(static_cast<unsigned char>(tok[1]));
}

} // namespace

void insert_petsc_options(const Config& petsc)
{
    if (petsc.is_null()) return;
    petsc.expect_keys({"options"});
    if (!petsc.has("options")) return;
    const Config opts = petsc.child("options");
    std::vector<std::pair<std::string, std::string>> pairs;
    if (opts.is_map()) {
        for (const auto& key : opts.keys()) {
            const Config v = opts.child(key);
            pairs.emplace_back(key.rfind('-', 0) == 0 ? key : "-" + key, v.is_null() ? "" : v.as<std::string>());
        }
    } else if (!opts.is_null()) {
        std::istringstream ss(opts.as<std::string>());
        for (std::string tok; ss >> tok;) {
            if (is_option_name(tok)) pairs.emplace_back(tok, "");
            else if (!pairs.empty() && pairs.back().second.empty()) pairs.back().second = tok;
            else throw ConfigError(opts.path(), "cannot parse '" + tok + "' as a PETSc option or value");
        }
    }
    for (const auto& [name, value] : pairs) {
        PetscBool set = PETSC_FALSE;
        PetscOptionsHasName(nullptr, nullptr, name.c_str(), &set);
        if (set) continue; // the command line wins
        if (PetscOptionsSetValue(nullptr, name.c_str(), value.empty() ? nullptr : value.c_str()) != PETSC_SUCCESS)
            throw ConfigError(opts.path(), "PETSc rejected the option '" + name + "'");
    }
}

} // namespace gemina
