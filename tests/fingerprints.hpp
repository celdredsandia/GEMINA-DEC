// Recorded numbers of the models ("fingerprints"): energies, gradients and tendencies at generic states,
// reduced to a few numbers that do not depend on the decomposition. They were recorded while the graphs
// still had the hand-written components to agree with (to round-off); the hand-written code is gone
// (plan section M, G7), and the fingerprints keep the numbers. GEMINA_WRITE_FINGERPRINTS=1 records them
// again, for a change that is meant to change the numbers.
#pragma once

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <span>
#include <string>
#include <vector>

#include <mpi.h>
#include <petscsys.h>
#include <petscvec.h>
#include <yaml-cpp/yaml.h>

#include <declib/declib.hpp>

#include "gemina/core/types.hpp"
#include "gemina/variables/variable_set.hpp"

namespace gemina::test {

/// A smooth generic function of the position, the same on any number of ranks.
inline Real generic_value(std::span<const Real> x, unsigned seed)
{
    const Real s = 0.37 * seed;
    Real a = std::sin(7.3 * x[0] + 1.1 + s), b = 0.5 * std::sin(13.1 * x[0] + 0.3 - s);
    if (x.size() > 1) {
        a *= std::sin(5.9 * x[1] + 2.3 + s);
        b *= std::cos(11.7 * x[1] + 0.9 + 2 * s);
    }
    if (x.size() > 2) {
        a *= std::sin(4.7 * x[2] + 0.7 - s);
        b *= std::cos(9.1 * x[2] + 1.9 + s);
    }
    return a + b;
}

/// Per component the de Rham map of generic_value() divided by that of 1: a generic value per element of
/// order one, independent of the decomposition.
inline declib::Form generic_form(const declib::FormSpace& V, unsigned seed)
{
    // The components of a degree-1 form in 2D are those of the 1-form (declib asks which reading is meant).
    const bool one_form = V.type().degree == 1 && V.manifold().dimension() == 2;
    const auto kind = one_form ? declib::FieldKind::OneForm : declib::FieldKind::Components;
    declib::Form f = V.from_function(
        [seed](std::span<const Real> x, std::span<Scalar> o) {
            for (std::size_t c = 0; c < o.size(); ++c) o[c] = generic_value(x, seed + 101 * static_cast<unsigned>(c));
        },
        kind);
    const declib::Form one = V.from_function(
        [](std::span<const Real>, std::span<Scalar> o) {
            for (auto& c : o) c = 1;
        },
        kind);
    VecPointwiseDivide(f.global_vec(), f.global_vec(), one.global_vec());
    return f;
}

/// Multiply every entry of @p x by 1 + e g with g = generic_form(): a generic state of the same signs,
/// independent of the decomposition.
inline void perturb_generic(declib::MultiForm& x, unsigned seed, Real e = 1e-3)
{
    for (std::size_t i = 0; i < x.size(); ++i) {
        declib::Form g = generic_form(x[i].space(), seed + 7 * static_cast<unsigned>(i));
        VecScale(g.global_vec(), e);
        VecShift(g.global_vec(), 1);
        VecPointwiseMult(x[i].global_vec(), x[i].global_vec(), g.global_vec());
    }
}

/// While it lives, new graphs are evaluated node by node on the host (`-declib_kernels pernode`): for tests of the
/// numbers of many configurations, whose generated kernels would take minutes each to compile. Other tests run the
/// same graphs compiled.
class NodeByNode {
public:
    NodeByNode()
    {
        char value[32] = "";
        PetscBool set = PETSC_FALSE;
        PetscOptionsGetString(nullptr, nullptr, "-declib_kernels", value, sizeof value, &set);
        if (set) before_ = value;
        PetscOptionsSetValue(nullptr, "-declib_kernels", "pernode");
    }
    ~NodeByNode()
    {
        if (before_.empty()) PetscOptionsClearValue(nullptr, "-declib_kernels");
        else PetscOptionsSetValue(nullptr, "-declib_kernels", before_.c_str());
    }
    NodeByNode(const NodeByNode&) = delete;
    NodeByNode& operator=(const NodeByNode&) = delete;

private:
    std::string before_;
};

/// One file of fingerprints (tests/data/<name>.yaml): checked, or recorded with GEMINA_WRITE_FINGERPRINTS=1.
class Fingerprints {
public:
    explicit Fingerprints(const std::string& name)
        : file_(std::filesystem::path(GEMINA_SOURCE_DIR) / "tests" / "data" / (name + ".yaml")),
          write_(std::getenv("GEMINA_WRITE_FINGERPRINTS") != nullptr)
    {
        if (!write_ && std::filesystem::exists(file_)) recorded_ = YAML::LoadFile(file_.string());
    }
    Fingerprints(const Fingerprints&) = delete;
    Fingerprints& operator=(const Fingerprints&) = delete;
    ~Fingerprints()
    {
        int rank = 0;
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        if (!write_ || rank != 0) return;
        std::filesystem::create_directories(file_.parent_path());
        YAML::Node out;
        for (const auto& [k, v] : values_) out[k] = v;
        YAML::Emitter e;
        e.SetDoublePrecision(17);
        e << out;
        std::ofstream(file_) << "# Fingerprints recorded with GEMINA_WRITE_FINGERPRINTS=1 (tests/fingerprints.hpp).\n"
                             << e.c_str() << "\n";
    }

    [[nodiscard]] bool writing() const noexcept { return write_; }

    /// Check (or record) the numbers @p v under @p key, each to @p tol[i] (absolute).
    void numbers(const std::string& key, const std::vector<Real>& v, const std::vector<Real>& tol)
    {
        values_[key] = v;
        if (write_) return;
        const YAML::Node want = recorded_[key];
        if (!want || want.size() != v.size()) {
            ADD_FAILURE() << "no fingerprint recorded under '" << key << "' (GEMINA_WRITE_FINGERPRINTS=1)";
            return;
        }
        for (std::size_t i = 0; i < v.size(); ++i)
            EXPECT_NEAR(v[i], want[i].as<Real>(), tol[i]) << key << " [" << i << "]";
    }

    /// A scalar, to a relative tolerance @p rel.
    void scalar(const std::string& key, Real v, Real rel = 1e-12)
    {
        numbers(key, {v}, {rel * std::max<Real>(std::abs(v), 1e-300)});
    }

    /// A form: its norm and its product with generic_form(seed), to @p rel relative and @p slack absolute
    /// (in the norm).
    void form(const std::string& key, const declib::Form& y, unsigned seed, Real slack = 0, Real rel = 1e-11)
    {
        const declib::Form r = generic_form(y.space(), seed);
        PetscScalar dot = 0;
        VecDot(y.global_vec(), r.global_vec(), &dot);
        const Real n = y.norm2();
        const Real tol = std::max<Real>(rel * std::max(n, Real(1e-300)), slack);
        numbers(key, {n, PetscRealPart(dot)}, {tol, tol * r.norm2()});
    }

    /// Every component of @p y under key/<variable>; @p slack, when given, is the round-off of each component
    /// (its change under a tiny perturbation of the state), and the tolerance is 100 times its norm.
    void state(const std::string& key, const declib::MultiForm& y, const VariableSet& vars,
               const declib::MultiForm* slack = nullptr, Real rel = 1e-11)
    {
        for (std::size_t i = 0; i < vars.size(); ++i)
            form(key + "/" + vars[i].name, y[i], 31 + static_cast<unsigned>(i), slack ? 100 * (*slack)[i].norm2() : 0, rel);
    }

private:
    std::filesystem::path file_;
    bool write_;
    YAML::Node recorded_;
    std::map<std::string, std::vector<Real>> values_;
};

} // namespace gemina::test
