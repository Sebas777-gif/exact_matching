/* interleave_decide: does an epsilon-interleaving between two presented
 * 2-parameter modules exist? Over F2, with the Hom spaces from grlina
 * (Persistence-Algebra).
 *
 *   interleave_decide A.scc B.scc [options] eps [eps ...]
 *
 * Options:
 *   --search          eps are sorted candidates; binary search for the smallest
 *                     feasible one (feasibility is monotone in eps)
 *   --cert FILE       write the certificate (f, g) of the last positive decision
 *                     (in search mode: of the smallest feasible eps)
 *   --max-enum K      enumerate at most 2^K morphisms exhaustively (default 20)
 *   --samples N       otherwise test N random morphisms (default 20000), not exact
 *   --threads T       threads for the Hom computations (default 1)
 *   --alg optimised|full_restriction|hom_exactness   Hom algorithm (default optimised)
 *
 *   interleave_decide --batch JOBS [options]
 * runs many decisions in one process. Each line of JOBS is
 *   A.scc B.scc CERT SEARCH eps [eps ...]
 * with SEARCH 0 or 1, or
 *   A.scc B.scc CERT 2 LO HI NUDGE
 * to binary-search the candidates in [LO, HI) computed here (as pair_candidates in
 * interleave.py: max(dx, dy) between grades of A and B in both directions, and
 * halves of those within A and within B; LO is always included, values within
 * 1e-12 of HI are not), each decided at eps + NUDGE and reported without it.
 * Output lines are prefixed with the 0-based job number,
 * and a line "JOB done" ends each job. Modules are loaded once per path.
 *
 * For each decision prints one line
 *   eps found exact h_f h_g seconds
 * where h_f = dim Hom(A, B(eps)) and h_g = dim Hom(B, A(eps)), both modulo null
 * morphisms. In search mode a last line "best eps" follows (or "best none").
 *
 * The decision. f = sum x_i F_i and g = sum y_k G_k over bases F of Hom(A,B(eps))
 * and G of Hom(B,A(eps)). The interleaving equations
 *     g(eps) o f = eta_A^{2 eps},    f(eps) o g = eta_B^{2 eps}
 * are bilinear in (x, y). Two maps agree iff their generator lifts have the same
 * normal form modulo the target relations, and the normal form is linear. So we
 * precompute the normal forms of G_k(eps) o F_i and F_i(eps) o G_k once, enumerate
 * the smaller side in Gray-code order, and solve a linear system for the other.
 *
 * Certificate format: lines "f COL ROW" (domain generator COL of A maps with
 * coefficient 1 to generator ROW of B) and "g COL ROW", generators numbered in
 * the order of the input files.
 */
#include <grlina/graded_linalg.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <iostream>
#include <memory>
#include <random>
#include <string>
#include <vector>

using namespace graded_linalg;
using Matrix = R2GradedSparseMatrix<int>;
using Mod = Module<Matrix>;
using Hom = Homomorphism<Matrix>;
using ModPtr = std::shared_ptr<const Mod>;
using Bits = std::vector<std::uint64_t>;

static void xor_into(Bits& a, const Bits& b) {
    for (std::size_t w = 0; w < a.size(); ++w) a[w] ^= b[w];
}
static bool is_zero(const Bits& a) {
    for (auto w : a) if (w) return false;
    return true;
}
static long top_bit(const Bits& a) {
    for (std::size_t w = a.size(); w-- > 0;)
        if (a[w]) return long(w) * 64 + 63 - __builtin_clzll(a[w]);
    return -1;
}

/* Solve sum_k y_k cols[k] = rhs over F2. Returns true and sets y if solvable. */
static bool solve(const std::vector<Bits>& cols, const Bits& rhs, std::vector<char>& y) {
    const std::size_t n = cols.size(), words = (n + 63) / 64;
    std::vector<Bits> red, comb;           // reduced columns with distinct pivots
    std::vector<long> piv;
    for (std::size_t k = 0; k < n; ++k) {
        Bits v = cols[k], c(words, 0);
        c[k / 64] |= std::uint64_t(1) << (k % 64);
        for (long p; (p = top_bit(v)) >= 0;) {
            auto it = std::find(piv.begin(), piv.end(), p);
            if (it == piv.end()) break;
            const std::size_t j = it - piv.begin();
            xor_into(v, red[j]); xor_into(c, comb[j]);
        }
        const long p = top_bit(v);
        if (p >= 0) { red.push_back(std::move(v)); comb.push_back(std::move(c)); piv.push_back(p); }
    }
    Bits v = rhs, c(words, 0);
    for (long p; (p = top_bit(v)) >= 0;) {
        auto it = std::find(piv.begin(), piv.end(), p);
        if (it == piv.end()) return false;
        const std::size_t j = it - piv.begin();
        xor_into(v, red[j]); xor_into(c, comb[j]);
    }
    y.assign(n, 0);
    for (std::size_t k = 0; k < n; ++k) y[k] = (c[k / 64] >> (k % 64)) & 1;
    return true;
}

/* Normal forms of a family of maps with common domain and target, as bit vectors
 * of length `bits` placed at bit offset `offset`. */
static std::vector<Bits> normal_forms(const std::vector<Hom>& maps, std::size_t offset,
                                      std::size_t words) {
    std::vector<Bits> out(maps.size(), Bits(words, 0));
    if (maps.empty()) return out;
    using Storage = vec<vec<std::ptrdiff_t>>;
    auto coeff = homomorphism_coefficients<Storage>(maps);
    for (std::size_t j = 0; j < maps.size(); ++j)
        for (std::ptrdiff_t e : coeff.column(j)) {
            const std::size_t b = offset + std::size_t(e);
            out[j][b / 64] ^= std::uint64_t(1) << (b % 64);
        }
    return out;
}

static std::size_t coeff_rows(const ModPtr& d, const ModPtr& t) {
    return std::size_t(d->num_of_gens()) * std::size_t(t->num_of_gens());
}

struct Options {
    int max_enum = 20, threads = 1;
    long samples = 20000;
    double nudge = 0;           // decide at eps + nudge, report eps
    HomAlgorithm alg = HomAlgorithm::optimised;
};

struct Decision {
    bool found = false, exact = true;
    std::size_t hf = 0, hg = 0;
    Matrix f, g;                              // certificate lifts when found
};

static ModPtr shifted(const ModPtr& m, double eps) {
    auto s = std::make_shared<Mod>(*m);
    s->shift(epsilon_diagonal(m->presentation(), eps));
    return s;
}

static Matrix sum_lifts(const std::vector<Hom>& basis, const std::vector<char>& coef,
                        const ModPtr& domain, const ModPtr& target) {
    Hom acc = Hom::zero(domain, target);
    for (std::size_t i = 0; i < basis.size(); ++i)
        if (coef[i]) acc = acc + basis[i];
    return acc.generator_lift();
}

static Decision decide(const ModPtr& A, const ModPtr& B, double eps, const Options& o) {
    Decision d;
    auto Ae = shifted(A, eps), Be = shifted(B, eps);
    auto A2 = shifted(A, 2 * eps), B2 = shifted(B, 2 * eps);
    std::vector<Hom> F = module_hom_space_basis<Matrix>(A, Be, o.alg, false, o.threads);
    std::vector<Hom> G = module_hom_space_basis<Matrix>(B, Ae, o.alg, false, o.threads);
    d.hf = F.size(); d.hg = G.size();
    const auto amount = epsilon_diagonal(A->presentation(), eps);

    // Compositions: P[i][k] = G_k(eps) o F_i : A -> A(2eps), Q[i][k] = F_i(eps) o G_k : B -> B(2eps)
    std::vector<Hom> Gs, Fs;                  // shifted copies G_k(eps): B(eps)->A(2eps), F_i(eps): A(eps)->B(2eps)
    for (const Hom& g : G) { Matrix l = g.generator_lift(); l.shift(amount); Gs.emplace_back(Be, A2, std::move(l)); }
    for (const Hom& f : F) { Matrix l = f.generator_lift(); l.shift(amount); Fs.emplace_back(Ae, B2, std::move(l)); }
    std::vector<Hom> PA, QB;                  // index i * hg + k, then the canonical shift last
    for (std::size_t i = 0; i < F.size(); ++i)
        for (std::size_t k = 0; k < G.size(); ++k) {
            PA.push_back(F[i].compose(Gs[k]));
            QB.push_back(G[k].compose(Fs[i]));
        }
    const auto amount2 = epsilon_diagonal(A->presentation(), 2 * eps);
    PA.emplace_back(A, A2, canonical_shift_lift(A->presentation(), amount2));
    QB.emplace_back(B, B2, canonical_shift_lift(B->presentation(), amount2));
    const std::size_t ra = coeff_rows(A, A2), rb = coeff_rows(B, B2);
    const std::size_t words = (ra + rb + 63) / 64 + 1;
    auto NA = normal_forms(PA, 0, words), NB = normal_forms(QB, ra, words);
    Bits rhs = NA.back(); xor_into(rhs, NB.back());
    auto T = [&](std::size_t i, std::size_t k) {   // combined normal form of the (i, k) products
        Bits v = NA[i * G.size() + k]; xor_into(v, NB[i * G.size() + k]); return v;
    };

    // Enumerate the smaller side.
    const bool enum_f = F.size() <= G.size();
    const std::size_t he = enum_f ? F.size() : G.size(), hs = enum_f ? G.size() : F.size();
    std::vector<std::vector<Bits>> Tt(he, std::vector<Bits>(hs));   // Tt[e][s]
    for (std::size_t e = 0; e < he; ++e)
        for (std::size_t s = 0; s < hs; ++s) Tt[e][s] = enum_f ? T(e, s) : T(s, e);

    std::vector<Bits> cols(hs, Bits(words, 0));
    std::vector<char> x(he, 0), y;
    auto found_at = [&]() {
        if (!solve(cols, rhs, y)) return false;
        const auto& xf = enum_f ? x : y;
        const auto& yg = enum_f ? y : x;
        d.found = true;
        d.f = sum_lifts(F, xf, A, Be);
        d.g = sum_lifts(G, yg, B, Ae);
        return true;
    };
    if (he <= std::size_t(o.max_enum)) {
        if (found_at()) return d;
        const std::uint64_t total = std::uint64_t(1) << he;
        for (std::uint64_t n = 1; n < total; ++n) {
            const std::size_t e = __builtin_ctzll(n);          // Gray code: flip bit e
            x[e] ^= 1;
            for (std::size_t s = 0; s < hs; ++s) xor_into(cols[s], Tt[e][s]);
            if (found_at()) return d;
        }
        return d;
    }
    d.exact = false;
    std::mt19937_64 rng(12345);
    for (long t = 0; t < o.samples; ++t) {
        for (auto& c : cols) std::fill(c.begin(), c.end(), 0);
        for (std::size_t e = 0; e < he; ++e) {
            x[e] = rng() & 1;
            if (x[e]) for (std::size_t s = 0; s < hs; ++s) xor_into(cols[s], Tt[e][s]);
        }
        if (found_at()) return d;
    }
    return d;
}

static ModPtr load(const std::string& path) {
    auto m = std::make_shared<Mod>(path, false);
    // The caller writes generators and relations sorted lexicographically by grade.
    m->presentation().compatibly_sorted = true;
    return m;
}

static void write_cert(const std::string& path, const Decision& d) {
    std::ofstream out(path);
    for (const auto* p : {&d.f, &d.g}) {
        const char* name = p == &d.f ? "f" : "g";
        for (int c = 0; c < p->get_num_cols(); ++c)
            for (auto r : p->column(c)) out << name << ' ' << c << ' ' << r << '\n';
    }
}

static void run_job(const ModPtr& A, const ModPtr& B, const std::vector<double>& eps, bool search,
                    const std::string& cert, const Options& o, const std::string& prefix) {
    auto run = [&](double e) {
        const auto t = std::chrono::steady_clock::now();
        Decision d = decide(A, B, e + o.nudge, o);
        const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count();
        std::cout << prefix << e << ' ' << d.found << ' ' << d.exact << ' ' << d.hf << ' ' << d.hg
                  << ' ' << s << '\n';
        return d;
    };
    if (!search) {
        Decision last;
        for (double e : eps) { Decision d = run(e); if (d.found) last = std::move(d); }
        if (!cert.empty() && last.found) write_cert(cert, last);
        return;
    }
    std::size_t l = 0, r = eps.size();
    Decision best;
    double best_eps = 0;
    while (l < r) {
        const std::size_t m = (l + r) / 2;
        Decision d = run(eps[m]);
        if (d.found) { best = std::move(d); best_eps = eps[m]; r = m; }
        else l = m + 1;
    }
    if (best.found) {
        std::cout << prefix << "best " << best_eps << '\n';
        if (!cert.empty()) write_cert(cert, best);
    } else std::cout << prefix << "best none\n";
}

static ModPtr load(const std::string& path);

/* Grades of generators and relations, in the input coordinates. */
static std::vector<std::array<double, 2>> grades(const ModPtr& m) {
    std::vector<std::array<double, 2>> g;
    const auto& P = m->presentation();
    for (const auto& d : P.row_degrees) g.push_back({d[0], d[1]});
    for (const auto& d : P.col_degrees) g.push_back({d[0], d[1]});
    return g;
}

static std::vector<double> candidates(const ModPtr& A, const ModPtr& B, double lo, double hi) {
    const auto GA = grades(A), GB = grades(B);
    std::vector<double> c{lo};
    auto add = [&](double e) { if (e >= 0 && lo < e && e < hi - 1e-12) c.push_back(e); };
    auto gap = [](const std::array<double, 2>& p, const std::array<double, 2>& q) {
        return std::max(p[0] - q[0], p[1] - q[1]);
    };
    for (const auto& p : GA)
        for (const auto& q : GB) { add(gap(p, q)); add(gap(q, p)); }
    for (const auto* G : {&GA, &GB})
        for (const auto& p : *G)
            for (const auto& q : *G) add(gap(p, q) / 2);
    std::sort(c.begin(), c.end());
    c.erase(std::unique(c.begin(), c.end()), c.end());
    return c;
}

static int batch(const std::string& jobs, const Options& o) {
    std::ifstream in(jobs);
    std::map<std::string, ModPtr> cache;
    auto get = [&](const std::string& p) {
        auto it = cache.find(p);
        if (it != cache.end()) return it->second;
        return cache[p] = load(p);
    };
    std::cout.precision(17);
    std::string line;
    for (long job = 0; std::getline(in, line); ++job) {
        std::istringstream ls(line);
        std::string a, b, cert;
        int search;
        ls >> a >> b >> cert >> search;
        std::vector<double> eps;
        // std::stod, not ls >> e: streams do not parse "inf" (hi = inf for
        // free summands), and stopped there silently.
        for (std::string w; ls >> w;) eps.push_back(std::stod(w));
        const std::string prefix = std::to_string(job) + ' ';
        if (search == 2) {        // eps = {lo, hi, nudge}: candidates computed here
            if (eps.size() != 3)
                throw std::runtime_error("batch job " + std::to_string(job)
                                         + ": mode 2 needs lo hi nudge");
            const double nudge = eps[2];
            Options on = o;
            on.nudge = nudge;
            run_job(get(a), get(b), candidates(get(a), get(b), eps[0], eps[1]), true,
                    cert == "-" ? "" : cert, on, prefix);
        } else
            run_job(get(a), get(b), eps, search, cert == "-" ? "" : cert, o, prefix);
        // Flushed per job: a caller with a deadline kills the tool and keeps the jobs
        // that printed "done" (their certificates are written by then).
        std::cout << job << " done" << std::endl;
    }
    std::cout.flush();
    return 0;
}

int main(int argc, char** argv) {
    if (argc >= 3 && std::string(argv[1]) == "--batch") {
        Options o;
        for (int i = 3; i < argc; ++i) {
            std::string a = argv[i];
            if (a == "--max-enum") o.max_enum = std::stoi(argv[++i]);
            else if (a == "--samples") o.samples = std::stol(argv[++i]);
            else if (a == "--threads") o.threads = std::stoi(argv[++i]);
        }
        return batch(argv[2], o);
    }
    if (argc < 4) {
        std::cerr << "usage: " << argv[0] << " A.scc B.scc [--search] [--cert FILE] [--max-enum K]"
                     " [--samples N] [--threads T] [--alg NAME] eps...\n";
        return 2;
    }
    Options o;
    bool search = false;
    std::string cert;
    std::vector<double> eps;
    for (int i = 3; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--search") search = true;
        else if (a == "--cert") cert = argv[++i];
        else if (a == "--max-enum") o.max_enum = std::stoi(argv[++i]);
        else if (a == "--samples") o.samples = std::stol(argv[++i]);
        else if (a == "--threads") o.threads = std::stoi(argv[++i]);
        else if (a == "--alg") {
            std::string n = argv[++i];
            o.alg = n == "full_restriction" ? HomAlgorithm::full_restriction
                  : n == "hom_exactness" ? HomAlgorithm::hom_exactness : HomAlgorithm::optimised;
        } else eps.push_back(std::stod(a));
    }
    auto A = load(argv[1]), B = load(argv[2]);
    std::cout.precision(17);
    auto run = [&](double e) {
        const auto t = std::chrono::steady_clock::now();
        Decision d = decide(A, B, e, o);
        const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count();
        std::cout << e << ' ' << d.found << ' ' << d.exact << ' ' << d.hf << ' ' << d.hg << ' ' << s
                  << std::endl;
        return d;
    };
    if (!search) {
        Decision last;
        for (double e : eps) { Decision d = run(e); if (d.found) last = std::move(d); }
        if (!cert.empty() && last.found) write_cert(cert, last);
        return 0;
    }
    std::size_t l = 0, r = eps.size();
    Decision best;
    double best_eps = 0;
    while (l < r) {
        const std::size_t m = (l + r) / 2;
        Decision d = run(eps[m]);
        if (d.found) { best = std::move(d); best_eps = eps[m]; r = m; }
        else l = m + 1;
    }
    if (best.found) {
        std::cout << "best " << best_eps << std::endl;
        if (!cert.empty()) write_cert(cert, best);
    } else std::cout << "best none" << std::endl;
    return 0;
}
