// Stage 1 of the Maxwell study: the properties of GEMINA-DEC's `maxwell` model with a pair of Hodge stars, without
// time stepping.
//
//     star_spectrum config.yaml...        one JSON object per line and configuration on standard output
//
// For each configuration (one that gemina-run takes):
// - energy_rate: |dH/dt| / (|H'| |x'|) at a random state; symmetry: |<a, A b> - <A a, b>| over sqrt(<a, A a> <b, A b>)
//   for A = curl curl of the model on B in the inner product of its magnetic energy;
// - frequency: the largest frequency, so that the largest stable step of leapfrog is 2 / frequency;
// - eigenvalues: the lowest eigenvalues w^2 of A on the fields B = dE, which leave out its kernel, from a block
//   Lanczos iteration with full orthogonalization; residual: how much they still moved in the last five blocks;
// - seconds per application of A.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

#include <declib/declib.hpp>
#include <petscblaslapack.h>
#include <petscvec.h>

#include "gemina/core/config.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/metriplectic.hpp"
#include "gemina/system/simulation.hpp"

using namespace gemina;

namespace {

constexpr int block = 12, max_blocks = 90, wanted = 12;

void check(PetscErrorCode e) { PetscCallAbort(PETSC_COMM_WORLD, e); }

/// The model's equations for B alone, and the inner product <a, b> of the magnetic energy.
class CurlCurl {
public:
    explicit CurlCurl(const MetriplecticSystem& sys)
        : sys_(sys), D_(sys.variables().index("D")), B_(sys.variables().index("B")), x_(sys.variables().make_state()),
          y_(sys.variables().make_state()), g_(sys.variables().make_gradient()), pairing_(x_[B_].copy())
    {
        Vec s = declib::TopologicalPairing::signs(x_[B_].space());
        check(VecCopy(s, pairing_.global_vec()));
        check(VecDestroy(&s));
    }
    [[nodiscard]] const State& zero() const { return x_; }
    /// -(d/dt)^2 of @p b with D = 0.
    void apply(Vec b, Vec out)
    {
        x_.fill(0);
        check(VecCopy(b, x_[B_].global_vec()));
        sys_.rhs(0, x_, y_);
        curl(y_[D_].global_vec(), out);
        ++count;
    }
    /// -dB/dt of the field @p d.
    void curl(Vec d, Vec out)
    {
        x_.fill(0);
        check(VecCopy(d, x_[D_].global_vec()));
        sys_.hamiltonian().constrain(x_, {D_, B_});
        sys_.rhs(0, x_, y_);
        check(VecCopy(y_[B_].global_vec(), out));
        check(VecScale(out, -1));
    }
    /// The vector w with <a, b> = a . w for every a.
    void covector(Vec b, Vec w)
    {
        x_.fill(0);
        check(VecCopy(b, x_[B_].global_vec()));
        sys_.energy_gradient(x_, g_);
        check(VecPointwiseMult(w, pairing_.global_vec(), g_[B_].global_vec()));
    }
    [[nodiscard]] Vec like_D() const { return x_[D_].global_vec(); }
    [[nodiscard]] Vec like_B() const { return x_[B_].global_vec(); }
    int count = 0;

private:
    const MetriplecticSystem& sys_;
    std::size_t D_, B_;
    State x_, y_;
    Gradient g_;
    declib::Form pairing_;
};

/// The eigenvalues of the symmetric matrix @p T (n x n, by columns), in increasing order.
std::vector<double> eigenvalues(std::vector<PetscScalar> T, int n)
{
    std::vector<PetscReal> w(n);
    PetscBLASInt N = n, info = 0, lwork = 64 * n;
    std::vector<PetscScalar> work(lwork);
    LAPACKsyev_("N", "U", &N, T.data(), &N, w.data(), work.data(), &lwork, &info);
    if (info) throw std::runtime_error("syev failed");
    return {w.begin(), w.end()};
}

struct Spectrum {
    std::vector<double> low;
    double top = 0, moved = 0;
    int blocks = 0;
};

Spectrum lanczos(CurlCurl& A, const MetriplecticSystem& sys, PetscRandom random)
{
    std::vector<Vec> Q, W; // the basis and its covectors
    Vec v, d;
    check(VecDuplicate(A.like_B(), &v));
    check(VecDuplicate(A.like_D(), &d));
    // Orthogonalize v twice against the basis and append it; false if nothing is left of it.
    const auto append = [&]() {
        Vec w;
        check(VecDuplicate(v, &w));
        A.covector(v, w);
        PetscScalar n0 = 0, n1 = 0;
        check(VecDot(v, w, &n0));
        for (int pass = 0; pass < 2 && !Q.empty(); ++pass) {
            std::vector<PetscScalar> c(Q.size());
            check(VecMDot(v, static_cast<PetscInt>(W.size()), W.data(), c.data()));
            for (auto& x : c) x = -x;
            check(VecMAXPY(v, static_cast<PetscInt>(Q.size()), c.data(), Q.data()));
            check(VecMAXPY(w, static_cast<PetscInt>(W.size()), c.data(), W.data()));
        }
        check(VecDot(v, w, &n1));
        if (!(n1 > 1e-14 * n0)) { // the basis spans the whole space: only round-off is left
            check(VecDestroy(&w));
            return false;
        }
        Vec q;
        check(VecDuplicate(v, &q));
        check(VecCopy(v, q));
        check(VecScale(q, 1 / std::sqrt(n1)));
        check(VecScale(w, 1 / std::sqrt(n1)));
        Q.push_back(q);
        W.push_back(w);
        return true;
    };
    // The start: the curls of smooth fields with random waves, close to the span of the lowest modes, and some noise.
    for (int j = 0; j < block; ++j) {
        PetscReal c[18];
        for (auto& x : c) {
            PetscScalar r;
            check(PetscRandomGetValue(random, &r));
            x = PetscRealPart(r);
        }
        declib::Form f = sys.variables().space("D")->from_vector_field(
            [&c](std::span<const Real> x, std::span<Scalar> v) {
                for (int a = 0; a < 3; ++a)
                    v[a] = std::sin(3 * (c[6 * a] * x[0] + c[6 * a + 1] * x[1] + c[6 * a + 2] * x[2]) + 3 * c[6 * a + 3]) + c[6 * a + 4];
            },
            declib::FieldKind::NMinusOneForm);
        check(VecSetRandom(d, random));
        PetscReal nf = 0, nd = 0;
        check(VecNorm(f.global_vec(), NORM_2, &nf));
        check(VecNorm(d, NORM_2, &nd));
        check(VecAXPBY(d, 1, 1e-3 * nf / nd, f.global_vec()));
        A.curl(d, v);
        append();
    }
    Spectrum s;
    std::vector<PetscScalar> T; // <q_i, A q_j> for the columns done so far, by columns of varying length
    std::vector<std::vector<PetscScalar>> columns;
    std::vector<double> last;
    for (std::size_t j = 0; j < Q.size(); ++j) {
        A.apply(Q[j], v);
        const std::size_t known = Q.size();
        columns.emplace_back(known);
        check(VecMDot(v, static_cast<PetscInt>(known), W.data(), columns.back().data()));
        const bool full = static_cast<int>(Q.size()) >= block * max_blocks;
        if (!full) append();
        const std::size_t n = j + 1;
        if (n % (5 * block) == 0 || n == Q.size()) {
            T.assign(n * n, 0);
            for (std::size_t c = 0; c < n; ++c)
                for (std::size_t r = 0; r <= c; ++r) T[c * n + r] = columns[c][r];
            const auto w = eigenvalues(T, static_cast<int>(n));
            s.top = w.back();
            s.low.clear();
            for (double x : w)
                if (x > 1e-8 * s.top && static_cast<int>(s.low.size()) < wanted) s.low.push_back(x);
            s.moved = 1;
            if (last.size() == s.low.size()) {
                s.moved = 0;
                for (std::size_t i = 0; i < last.size(); ++i) s.moved = std::max(s.moved, std::abs(s.low[i] / last[i] - 1));
            }
            last = s.low;
            s.blocks = static_cast<int>(n) / block;
            if (s.moved < 1e-7 || full) break;
        }
    }
    for (auto* set : {&Q, &W})
        for (Vec& q : *set) check(VecDestroy(&q));
    check(VecDestroy(&v));
    check(VecDestroy(&d));
    return s;
}

void run(const std::string& path)
{
    Simulation sim(PETSC_COMM_WORLD, Config::load_file(path), path);
    const auto& sys = dynamic_cast<const MetriplecticSystem&>(sim.system());
    PetscRandom random;
    check(PetscRandomCreate(PETSC_COMM_WORLD, &random));
    check(PetscRandomSetInterval(random, -1, 1));
    check(PetscRandomSeed(random));

    State x = sys.variables().make_state(), rate = sys.variables().make_state();
    Gradient g = sys.variables().make_gradient();
    check(VecSetRandom(x.global_vec(), random));
    sys.hamiltonian().constrain(x, {sys.variables().index("D"), sys.variables().index("B")});
    sys.rhs(0, x, rate);
    sys.energy_gradient(x, g);
    const double energy_rate = std::abs(sys.pair(rate, g)) / (rate.norm2() * g.norm2());

    CurlCurl A(sys);
    Vec d, a, b, Aa, Ab, w;
    check(VecDuplicate(A.like_D(), &d));
    for (Vec* v : {&a, &b, &Aa, &Ab, &w}) check(VecDuplicate(A.like_B(), v));
    for (Vec v : {a, b}) {
        check(VecSetRandom(d, random));
        A.curl(d, v);
    }
    A.apply(a, Aa);
    A.apply(b, Ab);
    const auto inner = [&](Vec p, Vec q) {
        PetscScalar r = 0;
        A.covector(q, w);
        check(VecDot(p, w, &r));
        return PetscRealPart(r);
    };
    const double symmetry = std::abs(inner(a, Ab) - inner(b, Aa)) / std::sqrt(inner(a, Aa) * inner(b, Ab));

    // The dot product with the covector is the model's own pairing: <b, b> = 2 H(0, b).
    State only_B = sys.variables().make_state();
    only_B.fill(0);
    check(VecCopy(b, only_B[sys.variables().index("B")].global_vec()));
    if (std::abs(inner(b, b) / (2 * sys.energy(only_B)) - 1) > 1e-10) throw std::runtime_error("the inner product is not the energy");

    A.count = 0;
    const auto start = std::chrono::steady_clock::now();
    const Spectrum s = lanczos(A, sys, random);
    const double lanczos_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    const auto again = std::chrono::steady_clock::now();
    for (int i = 0; i < 10; ++i) A.apply(b, Ab);
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - again).count() / 10;

    std::string low;
    for (double x : s.low) {
        char buffer[40];
        std::snprintf(buffer, sizeof buffer, "%s%.14g", low.empty() ? "" : ", ", x);
        low += buffer;
    }
    check(PetscPrintf(PETSC_COMM_WORLD,
                      "{\"config\": \"%s\", \"energy_rate\": %.3e, \"symmetry\": %.3e, \"frequency\": %.10g, \"residual\": %.2e, "
                      "\"blocks\": %d, \"apply_seconds\": %.4g, \"total_seconds\": %.3g, \"eigenvalues\": [%s]}\n",
                      path.c_str(), energy_rate, symmetry, std::sqrt(s.top), s.moved, s.blocks, seconds, lanczos_seconds, low.c_str()));
    for (Vec* v : {&d, &a, &b, &Aa, &Ab, &w}) check(VecDestroy(v));
    check(PetscRandomDestroy(&random));
}

} // namespace

int main(int argc, char** argv)
{
    int files = 1; // the options of PETSC come after the files
    while (files < argc && argv[files][0] != '-') ++files;
    if (PetscInitialize(&argc, &argv, nullptr, nullptr)) return 1;
    register_builtin_components();
    for (int i = 1; i < files; ++i) {
        try {
            run(argv[i]);
        } catch (const std::exception& e) {
            std::string what = e.what();
            for (char& c : what)
                if (c == '"' || c == '\n' || c == '\\') c = ' ';
            check(PetscPrintf(PETSC_COMM_WORLD, "{\"config\": \"%s\", \"error\": \"%s\"}\n", argv[i], what.c_str()));
        }
    }
    return PetscFinalize();
}
