#pragma once

// Coarse arrangement A0 in the strip 0 <= s <= 1 of the (s, t) plane of
// slices y = s x + t: one dual segment per distinct input grade, plus the
// walls s = 0 and s = 1. Slopes s > 1 are covered by the same strip for the
// modules with x and y swapped (see swapped_module).

#include <CGAL/Arrangement_2.h>
#include <CGAL/Arr_segment_traits_2.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Interval_nt.h>

#include <algorithm>
#include <cassert>
#include <deque>
#include <unordered_map>
#include <functional>
#include <numeric>
#include <optional>
#include <set>
#include <utility>
#include <vector>

#include <phat/boundary_matrix.h>
#include <phat/persistence_pairs.h>
#include <phat/compute_persistence_pairs.h>

namespace matching {

typedef CGAL::Exact_predicates_exact_constructions_kernel Kernel;
typedef Kernel::FT FT;
typedef Kernel::Segment_2 Segment_2;
typedef CGAL::Arr_segment_traits_2<Kernel> Traits_2;
typedef Traits_2::Point_2 Point_2;  // (s, t)
typedef Traits_2::X_monotone_curve_2 X_monotone_curve_2;
typedef CGAL::Arrangement_2<Traits_2> Arrangement_2;

using Index = phat::index;
using IndexVec = std::vector<Index>;

struct Grade2 {
  FT x, y;
};

struct Bar {
  FT birth, death;
  bool infinite;
};

inline bool operator<(const Grade2& a, const Grade2& b) {
  if (a.x != b.x) return a.x < b.x;
  return a.y < b.y;
}

inline bool operator==(const Grade2& a, const Grade2& b) {
  return a.x == b.x && a.y == b.y;
}

// Finite presentation. columns is the boundary matrix; A0 uses only the grades.
struct Presentation {
  std::vector<Grade2> generators;
  std::vector<Grade2> relations;
  std::vector<std::vector<int> > columns;
};

// Reduce a list of generator indices mod 2: a generator listed twice
// cancels (g + g = 0), so equal indices are removed in pairs.
// The result is sorted.
inline void reduce_mod2(std::vector<int>& col) {
  std::sort(col.begin(), col.end());
  std::vector<int> out;
  out.reserve(col.size());
  for (int idx : col) {
    if (!out.empty() && out.back() == idx)
      out.pop_back();
    else
      out.push_back(idx);
  }
  col = std::move(out);
}

struct Module {
  std::vector<Presentation> summands;
};

inline Module as_module(Presentation P) {
  Module M;
  M.summands.push_back(std::move(P));
  return M;
}

// Dual of a grade v = (v_x, v_y): the slices through v, namely t = v_y - s v_x,
// clipped to the strip 0 <= s <= 1.
inline Segment_2 dual_segment_of_grade(const Grade2& v) {
  return Segment_2(Point_2(FT(0), v.y), Point_2(FT(1), v.y - v.x));
}

inline void collect_grades(const Module& M, const Module& N, std::set<Grade2>& grades) {
  grades.clear();
  auto add = [&](const Module& Mod) {
    for (const Presentation& P : Mod.summands) {
      for (const Grade2& g : P.generators) grades.insert(g);
      for (const Grade2& g : P.relations) grades.insert(g);
    }
  };
  add(M);
  add(N);
}

inline Module swapped_module(const Module& M) {
  Module swap_M;
  std::vector<Presentation> swap_summands;
  for (const Presentation& P : M.summands) {
    Presentation swap_P;
    std::vector<Grade2> gens;
    std::vector<Grade2> rels;
    for (const Grade2& g : P.generators) {
      Grade2 swap_g;
      swap_g.y = g.x;
      swap_g.x = g.y;
      gens.push_back(swap_g);
    }
    for (const Grade2& g : P.relations) {
      Grade2 swap_g;
      swap_g.y = g.x;
      swap_g.x = g.y;
      rels.push_back(swap_g);
    }
    swap_P.generators = gens;
    swap_P.relations = rels;
    swap_P.columns = P.columns;
    swap_summands.push_back(swap_P);
  }
  swap_M.summands = swap_summands;
  return swap_M;
}

// Inserts A0 restricted to the strip 0 <= s <= 1 and returns how many
// segments were inserted: one per distinct grade, plus the walls.
// Each wall s = 0 and s = 1 runs from the lowest to the highest endpoint of
// a dual segment on it. A wall whose endpoints all coincide is a single
// point, which is already a vertex, so it is left out.
inline std::size_t build_arrangement_A(Arrangement_2& arr, const Module& M, const Module& N) {
  std::set<Grade2> grades;
  collect_grades(M, N, grades);
  if (grades.empty()) return 0;

  std::vector<X_monotone_curve_2> curves;
  curves.reserve(grades.size() + 2);
  FT t0_min = grades.begin()->y, t0_max = t0_min;
  FT t1_min = grades.begin()->y - grades.begin()->x, t1_max = t1_min;
  for (const Grade2& g : grades) {
    Segment_2 seg = dual_segment_of_grade(g);
    curves.push_back(X_monotone_curve_2(seg));
    t0_min = std::min(t0_min, seg.source().y());
    t0_max = std::max(t0_max, seg.source().y());
    t1_min = std::min(t1_min, seg.target().y());
    t1_max = std::max(t1_max, seg.target().y());
  }
  if (t0_min < t0_max)
    curves.push_back(X_monotone_curve_2(Point_2(FT(0), t0_min), Point_2(FT(0), t0_max)));
  if (t1_min < t1_max)
    curves.push_back(X_monotone_curve_2(Point_2(FT(1), t1_min), Point_2(FT(1), t1_max)));
  CGAL::insert(arr, curves.begin(), curves.end());
  return curves.size();
}

inline FT weighted_push(const Grade2& p, const FT& s, const FT& t) {
  assert(s >= 0 && s <= 1);
  return std::max(p.y, s * p.x + t);
}

// adapted from Hera (persistence_module.hpp)

template<class T>
IndexVec get_sorted_indices(const std::vector<T>& values) { 
  IndexVec result(values.size());
  std::iota(result.begin(), result.end(), 0);
  std::sort(result.begin(), result.end(),
          [&values](Index a, Index b) { return values[a] < values[b]; });
  return result;
}

inline std::vector<FT> project_generators(const FT& s, const FT& t, const Presentation& P) {
  std::vector<FT> gen_values;
  gen_values.reserve(P.generators.size());
  for (const Grade2& g : P.generators) gen_values.push_back(weighted_push(g, s, t));
  return gen_values;
}

inline std::vector<FT> project_relations(const FT& s, const FT& t, const Presentation& P) {
  std::vector<FT> rel_values;
  rel_values.reserve(P.relations.size());
  for (const Grade2& r : P.relations) rel_values.push_back(weighted_push(r, s, t));
  return rel_values;
}

inline phat::boundary_matrix<> build_slice_matrix(const Presentation& P,
    const IndexVec& gen_order, const IndexVec& rel_order) {
  const Index n_gens = P.generators.size();
  const Index n_rels = P.relations.size();
  phat::boundary_matrix<> phat_matrix;

  IndexVec gen_rank(n_gens);
  for (Index k = 0; k < n_gens; k++) gen_rank[gen_order[k]] = k;

  phat_matrix.set_num_cols(n_gens + n_rels);
  for (Index k = 0; k < n_gens; k++) phat_matrix.set_dim(k, 0);
  for (Index i = 0; i < n_rels; i++) {
    const auto& col = P.columns[rel_order[i]];
    IndexVec current_rel(col.begin(), col.end());
    for (Index& j : current_rel) j = gen_rank[j];
    std::sort(current_rel.begin(), current_rel.end());
    phat_matrix.set_dim(n_gens + i, 1);
    phat_matrix.set_col(n_gens + i, current_rel);
  }
  return phat_matrix;
}

inline std::vector<Bar> slice_barcode(const Presentation& P, const FT& s, const FT& t) {
  if (P.generators.size() == 1) {
    // Cyclic: one bar from the generator to the first relation that kills it
    // (a relation whose reduced column is {0}; an empty column kills nothing).
    Bar b;
    b.birth = weighted_push(P.generators[0], s, t);
    b.infinite = true;
    for (std::size_t i = 0; i < P.relations.size(); i++) {
      if (P.columns[i].empty()) continue;
      const FT d = weighted_push(P.relations[i], s, t);
      if (b.infinite || d < b.death) {
        b.death = d;
        b.infinite = false;
      }
    }
    if (!b.infinite && b.birth == b.death) return {};
    return {b};
  }
  std::vector<FT> proj_gen = project_generators(s, t, P);
  std::vector<FT> proj_rel = project_relations(s, t, P);
  IndexVec gen_order = get_sorted_indices(proj_gen);
  IndexVec rel_order = get_sorted_indices(proj_rel);
  phat::boundary_matrix<> phat_matrix = build_slice_matrix(P, gen_order, rel_order);
  phat::persistence_pairs pairs;
  phat::compute_persistence_pairs<phat::twist_reduction>(pairs, phat_matrix);

  Index n_gens = P.generators.size();
  std::vector<Bar> bars;
  // each unmarked i < n_gens will be an infinite bar starting at gen_values[gen_order[i]]
  std::vector<bool> is_finite(n_gens, false); 
  for (Index i = 0; i < pairs.get_num_pairs(); i++) {
    auto p = pairs.get_pair(i);
    Index k = p.first;
    Index j = p.second;
    is_finite[k] = true;
    Bar b;
    b.birth = proj_gen[gen_order[k]];
    b.death = proj_rel[rel_order[j - n_gens]];
    b.infinite = false;
    if (b.birth != b.death) bars.push_back(b);
  }
  for (Index i = 0; i < n_gens; i++)
    if (!is_finite[i]) {
      Bar b;
      b.birth = proj_gen[gen_order[i]];
      b.infinite = true;
      bars.push_back(b);
  }
  return bars;
}

namespace detail {

// Is there a matching of cost at most c between the finite barcodes A and B,
// where a bar may also be matched to the diagonal? Costs are given as ranks
// into the sorted list of candidate values, so c is a rank too:
//   pair_rank[i][j]  rank of the cost of matching A[i] with B[j]
//   diag_rank_A[i]   rank of the cost of matching A[i] to the diagonal
//   diag_rank_B[j]   rank of the cost of matching B[j] to the diagonal
//
// This is a perfect matching problem on a bipartite graph with n + m
// vertices per side:
//   left:  A[0], ..., A[n-1], then a diagonal copy of each B[j] at n + j
//   right: B[0], ..., B[m-1], then a diagonal copy of each A[i] at m + i
// A[i] can go to B[j] or to its own diagonal copy, B[j] can go to A[i] or to
// its own diagonal copy, and diagonal copies can always be matched to each
// other (cost 0). It is solved with augmenting paths (Kuhn's algorithm).
inline bool bottleneck_feasible(std::size_t c,
    const std::vector<std::vector<std::size_t> >& pair_rank,
    const std::vector<std::size_t>& diag_rank_A,
    const std::vector<std::size_t>& diag_rank_B) {
  const std::size_t n = diag_rank_A.size();
  const std::size_t m = diag_rank_B.size();
  const std::size_t N = n + m;

  auto edge = [&](std::size_t l, std::size_t r) {
    if (l < n && r < m) return pair_rank[l][r] <= c;   // A[l] with B[r]
    if (l < n) return r - m == l && diag_rank_A[l] <= c; // A[l] to diagonal
    if (r < m) return l - n == r && diag_rank_B[r] <= c; // B[r] to diagonal
    return true;                                         // diagonal with diagonal
  };

  const std::size_t none = N;
  std::vector<std::size_t> match_of_right(N, none);
  std::vector<char> visited(N);

  std::function<bool(std::size_t)> augment = [&](std::size_t l) {
    for (std::size_t r = 0; r < N; r++) {
      if (visited[r] || !edge(l, r)) continue;
      visited[r] = 1;
      if (match_of_right[r] == none || augment(match_of_right[r])) {
        match_of_right[r] = l;
        return true;
      }
    }
    return false;
  };

  for (std::size_t l = 0; l < N; l++) {
    std::fill(visited.begin(), visited.end(), 0);
    if (!augment(l)) return false;
  }
  return true;
}

}  // namespace detail

// Exact bottleneck distance between two barcodes (L-infinity cost, a bar may
// be matched to the diagonal at cost (death - birth) / 2).
// Returns std::nullopt, meaning infinity, if the numbers of infinite bars differ.
//
// Infinite bars are matched to each other in order of birth. For the finite
// bars the distance is one of the candidate values (a pair cost or a diagonal
// cost); a binary search over the sorted candidates finds the smallest one
// for which a matching exists.
inline std::optional<FT> bottleneck_dist(const std::vector<Bar>& b1, const std::vector<Bar>& b2) {
  std::vector<Bar> A, B;
  std::vector<FT> inf_A, inf_B;
  for (const Bar& b : b1) {
    if (b.infinite) inf_A.push_back(b.birth);
    else A.push_back(b);
  }
  for (const Bar& b : b2) {
    if (b.infinite) inf_B.push_back(b.birth);
    else B.push_back(b);
  }

  if (inf_A.size() != inf_B.size()) return std::nullopt;
  std::sort(inf_A.begin(), inf_A.end());
  std::sort(inf_B.begin(), inf_B.end());
  FT result(0);
  for (std::size_t k = 0; k < inf_A.size(); k++)
    result = std::max(result, CGAL::abs(inf_A[k] - inf_B[k]));

  const std::size_t n = A.size();
  const std::size_t m = B.size();
  if (n + m == 0) return result;

  auto diag_cost = [](const Bar& b) { return (b.death - b.birth) / 2; };
  auto pair_cost = [](const Bar& a, const Bar& b) {
    return std::max(CGAL::abs(a.birth - b.birth), CGAL::abs(a.death - b.death));
  };

  std::vector<FT> candidates;
  candidates.reserve(n * m + n + m);
  for (const Bar& a : A) candidates.push_back(diag_cost(a));
  for (const Bar& b : B) candidates.push_back(diag_cost(b));
  for (const Bar& a : A)
    for (const Bar& b : B) candidates.push_back(pair_cost(a, b));
  std::sort(candidates.begin(), candidates.end());
  candidates.erase(std::unique(candidates.begin(), candidates.end()), candidates.end());

  // Replace every cost by its rank, so the matching only compares integers.
  auto rank = [&](const FT& x) -> std::size_t {
    return std::lower_bound(candidates.begin(), candidates.end(), x) - candidates.begin();
  };
  std::vector<std::size_t> diag_rank_A(n), diag_rank_B(m);
  std::vector<std::vector<std::size_t> > pair_rank(n, std::vector<std::size_t>(m));
  for (std::size_t i = 0; i < n; i++) diag_rank_A[i] = rank(diag_cost(A[i]));
  for (std::size_t j = 0; j < m; j++) diag_rank_B[j] = rank(diag_cost(B[j]));
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < m; j++) pair_rank[i][j] = rank(pair_cost(A[i], B[j]));

  // The largest candidate always works: match every bar to the diagonal.
  std::size_t lo = 0, hi = candidates.size() - 1;
  while (lo < hi) {
    std::size_t mid = (lo + hi) / 2;
    if (detail::bottleneck_feasible(mid, pair_rank, diag_rank_A, diag_rank_B)) hi = mid;
    else lo = mid + 1;
  }
  return std::max(result, candidates[lo]);
}

inline std::vector<Bar> module_barcode(const Module& M, const FT& s, const FT& t) {
  std::vector<Bar> bars;
  for (const Presentation& P : M.summands) {
    std::vector<Bar> b = slice_barcode(P, s, t);
    bars.insert(bars.end(), b.begin(), b.end());
  }
  return bars;
}

// F in exact arithmetic throughout (the reference for the filtered F below).
inline std::optional<FT> F_exact(const Module& M, const Module& N, const FT& s, const FT& t) {
  return bottleneck_dist(module_barcode(M, s, t), module_barcode(N, s, t));
}

// --- Thresholded evaluation -------------------------------------------------
//
// Where only values above the current maximum delta matter: F itself if
// F > delta, otherwise delta (an upper bound on F that never exceeds a value of
// F already found). std::nullopt means infinity.
//
// Only bars of half-length > c must be matched to a bar of the other barcode
// for a matching of cost <= c; all others may go to the diagonal. By the
// Mendelsohn-Dulmage theorem a matching covering both sets of such bars exists
// iff one covering those of A and one covering those of B exist, so each side
// is checked separately, with edges only at its long bars. If the bottleneck
// distance exceeds delta, it is one of the candidates involving a bar longer
// than 2 delta: its half-length or a pair cost with it; a pair of two short
// bars is never needed above delta.

namespace detail {

// Is there a matching of the long bars of X (half-length > c) into Y, with
// pair costs <= c?
inline bool long_bars_coverable(const std::vector<Bar>& X, const std::vector<Bar>& Y,
                                const FT& c) {
  auto pair_cost = [](const Bar& a, const Bar& b) {
    return std::max(CGAL::abs(a.birth - b.birth), CGAL::abs(a.death - b.death));
  };
  std::vector<std::vector<std::size_t> > adj;
  for (const Bar& x : X) {
    if ((x.death - x.birth) / 2 <= c) continue;
    std::vector<std::size_t> nb;
    for (std::size_t j = 0; j < Y.size(); j++)
      if (pair_cost(x, Y[j]) <= c) nb.push_back(j);
    if (nb.empty()) return false;
    adj.push_back(std::move(nb));
  }
  const std::size_t none = adj.size();
  std::vector<std::size_t> match_of(Y.size(), none);
  std::vector<char> visited(Y.size());
  std::function<bool(std::size_t)> augment = [&](std::size_t l) {
    for (std::size_t r : adj[l]) {
      if (visited[r]) continue;
      visited[r] = 1;
      if (match_of[r] == none || augment(match_of[r])) {
        match_of[r] = l;
        return true;
      }
    }
    return false;
  };
  for (std::size_t l = 0; l < adj.size(); l++) {
    std::fill(visited.begin(), visited.end(), 0);
    if (!augment(l)) return false;
  }
  return true;
}

}  // namespace detail

inline std::optional<FT> bottleneck_dist_above(const std::vector<Bar>& b1,
                                               const std::vector<Bar>& b2, const FT& delta) {
  std::vector<Bar> A, B;
  std::vector<FT> inf_A, inf_B;
  for (const Bar& b : b1) (b.infinite ? inf_A.push_back(b.birth) : A.push_back(b));
  for (const Bar& b : b2) (b.infinite ? inf_B.push_back(b.birth) : B.push_back(b));
  if (inf_A.size() != inf_B.size()) return std::nullopt;
  std::sort(inf_A.begin(), inf_A.end());
  std::sort(inf_B.begin(), inf_B.end());
  FT result(0);
  for (std::size_t k = 0; k < inf_A.size(); k++)
    result = std::max(result, CGAL::abs(inf_A[k] - inf_B[k]));

  auto feasible = [&](const FT& c) {
    return detail::long_bars_coverable(A, B, c) && detail::long_bars_coverable(B, A, c);
  };
  if (feasible(delta)) return std::max(result, delta);   // finite part <= delta

  auto pair_cost = [](const Bar& a, const Bar& b) {
    return std::max(CGAL::abs(a.birth - b.birth), CGAL::abs(a.death - b.death));
  };
  std::vector<FT> candidates;
  for (const auto* XY : {&A, &B}) {
    const auto& X = *XY;
    const auto& Y = XY == &A ? B : A;
    for (const Bar& x : X) {
      const FT h = (x.death - x.birth) / 2;
      if (h <= delta) continue;
      candidates.push_back(h);
      for (const Bar& y : Y) {
        const FT c = pair_cost(x, y);
        if (c > delta) candidates.push_back(c);
      }
    }
  }
  std::sort(candidates.begin(), candidates.end());
  candidates.erase(std::unique(candidates.begin(), candidates.end()), candidates.end());
  // The largest candidate is feasible: every long bar is then within its own
  // half-length of the diagonal.
  std::size_t lo = 0, hi = candidates.size() - 1;
  while (lo < hi) {
    const std::size_t mid = (lo + hi) / 2;
    if (feasible(candidates[mid])) hi = mid;
    else lo = mid + 1;
  }
  return std::max(result, candidates[lo]);
}

// F if F > delta, else delta; std::nullopt means infinity. Exact arithmetic.
inline std::optional<FT> F_above_exact(const Module& M, const Module& N, const FT& s,
                                       const FT& t, const FT& delta) {
  return bottleneck_dist_above(module_barcode(M, s, t), module_barcode(N, s, t), delta);
}

// --- Filtered evaluation -------------------------------------------------------
//
// The same F, with the arithmetic in intervals (CGAL::Interval_nt<true>, which
// rounds outward by itself). Every push max(v_y, s v_x + t) is an interval
// that remembers its grade; every comparison (sorting the pushes of a
// summand, zero-length bars, costs against thresholds and against each
// other) is decided on the intervals when they are disjoint, and otherwise
// in exact arithmetic, from the grades, for that comparison only. The phat
// reduction only sees the resulting orders, so the barcode is the exact one;
// the bottleneck search makes the same decisions as in exact arithmetic, and
// the final value is computed exactly from the bars that realize it. So the
// result equals F_exact / F_above_exact, exactly.

namespace filtered {

using I = CGAL::Interval_nt<true>;

inline I to_iv(const FT& x) {
  const std::pair<double, double> p = CGAL::to_interval(x);
  return I(p.first, p.second);
}

// The slice y = s x + t, s >= 0.
struct Slice {
  FT s, t;
  I si, ti;
  bool s_zero;
  Slice(const FT& s_, const FT& t_)
      : s(s_), t(t_), si(to_iv(s_)), ti(to_iv(t_)), s_zero(CGAL::is_zero(s_)) {}
};

// A grade with its coordinates as intervals (computed once per summand).
struct IGrade {
  const Grade2* g;
  I x, y;
};

// The push max(y, s x + t) of one grade onto the slice: an interval, the
// branch if it is certain, and the exact value on demand.
struct Push {
  enum Branch : char { horizontal, line, unknown };  // = y, = s x + t, either
  const IGrade* g = nullptr;
  I v;
  Branch branch = unknown;
  mutable std::optional<FT> ex;
  Push() = default;
  Push(const IGrade& grade, const Slice& sl) : g(&grade) {
    const I l = sl.si * grade.x + sl.ti;
    if (grade.y.inf() > l.sup()) { v = grade.y; branch = horizontal; }
    else if (l.inf() > grade.y.sup()) { v = l; branch = line; }
    else v = I((std::max)(grade.y.inf(), l.inf()), (std::max)(grade.y.sup(), l.sup()));
  }
  const FT& exact(const Slice& sl) const {
    if (!ex) ex = weighted_push(*g->g, sl.s, sl.t);
    return *ex;
  }
};

// The sign of a - b: on the intervals, on the coordinates when both pushes
// are certainly on the same branch (s >= 0, so the line branch is monotone
// in x), else exactly.
inline int compare(const Push& a, const Push& b, const Slice& sl) {
  if (a.v.sup() < b.v.inf()) return -1;
  if (b.v.sup() < a.v.inf()) return 1;
  if (a.g == b.g) return 0;
  if (a.branch != Push::unknown && a.branch == b.branch) {
    if (a.branch == Push::line && sl.s_zero) return 0;
    const FT& p = a.branch == Push::horizontal ? a.g->g->y : a.g->g->x;
    const FT& q = a.branch == Push::horizontal ? b.g->g->y : b.g->g->x;
    return p < q ? -1 : (q < p ? 1 : 0);
  }
  const FT &p = a.exact(sl), &q = b.exact(sl);
  return p < q ? -1 : (q < p ? 1 : 0);
}

inline bool less(const Push& a, const Push& b, const Slice& sl) { return compare(a, b, sl) < 0; }
inline bool equal(const Push& a, const Push& b, const Slice& sl) {
  return compare(a, b, sl) == 0;
}

// The interval grades of a summand, cached.
struct IPresentation {
  std::vector<IGrade> generators, relations;
};
inline const IPresentation& interval_grades(const Presentation& P) {
  static std::unordered_map<const Presentation*, IPresentation> cache;
  auto [it, inserted] = cache.try_emplace(&P);
  if (inserted) {
    for (const Grade2& g : P.generators) it->second.generators.push_back({&g, to_iv(g.x), to_iv(g.y)});
    for (const Grade2& g : P.relations) it->second.relations.push_back({&g, to_iv(g.x), to_iv(g.y)});
  }
  return it->second;
}

// A bar of the slice barcode: indices into the evaluation's push store.
struct FBar {
  std::size_t b, d;    // birth and death pushes; d unused if infinite
  bool infinite;
};

// All pushes of one evaluation (stable addresses).
struct Store {
  std::deque<Push> pushes;
  std::size_t add(const IGrade& g, const Slice& sl) {
    pushes.emplace_back(g, sl);
    return pushes.size() - 1;
  }
};

// The persistence pairs of a summand depend only on the orders of its
// generator and relation pushes. They are cached per summand, keyed by these
// orders: a hit returns exactly what the reduction would compute. At most
// max_entries orders are kept per summand.
struct ReductionCache {
  using Pairs = std::vector<std::pair<Index, Index> >;  // positions in gen_order, rel_order
  struct KeyHash {
    std::size_t operator()(const std::vector<Index>& k) const {
      std::size_t h = k.size();
      for (Index x : k) h ^= std::size_t(x) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
      return h;
    }
  };
  std::unordered_map<std::vector<Index>, Pairs, KeyHash> map;
  static constexpr std::size_t max_entries = 4096;
};

inline const ReductionCache::Pairs& reduction_pairs(const Presentation& P,
                                                   const IndexVec& gen_order,
                                                   const IndexVec& rel_order) {
  static std::unordered_map<const Presentation*, ReductionCache> caches;
  static ReductionCache::Pairs scratch;
  ReductionCache& cache = caches[&P];
  std::vector<Index> key(gen_order.begin(), gen_order.end());
  key.insert(key.end(), rel_order.begin(), rel_order.end());
  if (const auto it = cache.map.find(key); it != cache.map.end()) return it->second;
  const Index n_gens = Index(gen_order.size());
  phat::boundary_matrix<> phat_matrix = build_slice_matrix(P, gen_order, rel_order);
  phat::persistence_pairs pp;
  phat::compute_persistence_pairs<phat::twist_reduction>(pp, phat_matrix);
  ReductionCache::Pairs pairs;
  for (Index i = 0; i < pp.get_num_pairs(); i++) {
    const auto p = pp.get_pair(i);
    pairs.emplace_back(p.first, p.second - n_gens);
  }
  if (cache.map.size() < ReductionCache::max_entries)
    return cache.map.emplace(std::move(key), std::move(pairs)).first->second;
  scratch = std::move(pairs);
  return scratch;
}

inline void slice_barcode(const Presentation& P, const Slice& sl, Store& st,
                          std::vector<FBar>& bars) {
  const std::size_t n_gens = P.generators.size(), n_rels = P.relations.size();
  const IPresentation& IP = interval_grades(P);
  if (n_gens == 1) {
    // Cyclic: one bar from the generator to the first relation that kills it.
    const std::size_t b = st.add(IP.generators[0], sl);
    std::optional<std::size_t> d;
    for (std::size_t i = 0; i < n_rels; i++) {
      if (P.columns[i].empty()) continue;
      const std::size_t r = st.add(IP.relations[i], sl);
      if (!d || less(st.pushes[r], st.pushes[*d], sl)) d = r;
    }
    if (!d) bars.push_back(FBar{b, 0, true});
    else if (!equal(st.pushes[b], st.pushes[*d], sl)) bars.push_back(FBar{b, *d, false});
    return;
  }
  const std::size_t g0 = st.pushes.size();
  for (const IGrade& g : IP.generators) st.add(g, sl);
  const std::size_t r0 = st.pushes.size();
  for (const IGrade& r : IP.relations) st.add(r, sl);
  auto order = [&](std::size_t first, std::size_t n) {
    IndexVec idx(n);
    std::iota(idx.begin(), idx.end(), 0);
    std::sort(idx.begin(), idx.end(), [&](Index a, Index b) {
      return less(st.pushes[first + a], st.pushes[first + b], sl);
    });
    return idx;
  };
  const IndexVec gen_order = order(g0, n_gens), rel_order = order(r0, n_rels);
  const ReductionCache::Pairs& pairs = reduction_pairs(P, gen_order, rel_order);
  std::vector<bool> is_finite(n_gens, false);
  for (const auto& [g, r] : pairs) {   // positions in gen_order, rel_order
    is_finite[g] = true;
    const std::size_t b = g0 + gen_order[g];
    const std::size_t d = r0 + rel_order[r];
    if (!equal(st.pushes[b], st.pushes[d], sl)) bars.push_back(FBar{b, d, false});
  }
  for (Index i = 0; i < Index(n_gens); i++)
    if (!is_finite[i]) bars.push_back(FBar{g0 + gen_order[i], 0, true});
}

// A cost: half the length of bar a, the cost of matching finite bars a and b,
// the birth difference of infinite bars a and b, or a given constant.
struct Cost {
  enum Kind { half, pair, births, constant } kind;
  const FBar* a = nullptr;
  const FBar* b = nullptr;
  I v;
  const FT* c = nullptr;  // the constant
  mutable std::optional<FT> ex;   // the exact value, once computed
};

struct Eval {
  const Slice& sl;
  Store& st;
  const Push& P(std::size_t i) const { return st.pushes[i]; }

  I value(Cost::Kind k, const FBar* a, const FBar* b) const {
    switch (k) {
      case Cost::half: return (P(a->d).v - P(a->b).v) / 2;
      case Cost::pair: {
        const I db = CGAL::abs(P(a->b).v - P(b->b).v), dd = CGAL::abs(P(a->d).v - P(b->d).v);
        return I((std::max)(db.inf(), dd.inf()), (std::max)(db.sup(), dd.sup()));
      }
      case Cost::births: return CGAL::abs(P(a->b).v - P(b->b).v);
      default: return I(0);
    }
  }
  Cost make(Cost::Kind k, const FBar* a, const FBar* b = nullptr) const {
    return Cost{k, a, b, value(k, a, b), nullptr};
  }
  // x must outlive the cost.
  Cost constant(const FT& x) const { return Cost{Cost::constant, nullptr, nullptr, to_iv(x), &x}; }

  const FT& exact(const Cost& c) const {
    if (c.ex) return *c.ex;
    switch (c.kind) {
      case Cost::half: c.ex = (P(c.a->d).exact(sl) - P(c.a->b).exact(sl)) / 2; break;
      case Cost::pair:
        c.ex = (std::max)(CGAL::abs(P(c.a->b).exact(sl) - P(c.b->b).exact(sl)),
                          CGAL::abs(P(c.a->d).exact(sl) - P(c.b->d).exact(sl)));
        break;
      case Cost::births: c.ex = CGAL::abs(P(c.a->b).exact(sl) - P(c.b->b).exact(sl)); break;
      default: return *c.c;
    }
    return *c.ex;
  }
  // x < y, x <= y
  bool lt(const Cost& x, const Cost& y) const {
    if (x.v.sup() < y.v.inf()) return true;
    if (x.v.inf() >= y.v.sup()) return false;
    return exact(x) < exact(y);
  }
};

// Is there a matching of the rows with need[k] > r into the columns, using
// entries with rank[k][j] <= r (rank -1: cost <= delta)? The matrix is
// row-major, rows x cols.
inline bool coverable(const std::vector<int>& need, const std::vector<int>& rank,
                      std::size_t cols, int r) {
  std::vector<std::vector<std::size_t> > adj;
  for (std::size_t k = 0; k < need.size(); k++) {
    if (need[k] <= r) continue;
    std::vector<std::size_t> nb;
    for (std::size_t j = 0; j < cols; j++)
      if (rank[k * cols + j] <= r) nb.push_back(j);
    if (nb.empty()) return false;
    adj.push_back(std::move(nb));
  }
  const std::size_t none = adj.size();
  std::vector<std::size_t> match_of(cols, none);
  std::vector<char> visited(cols);
  std::function<bool(std::size_t)> augment = [&](std::size_t l) {
    for (std::size_t c : adj[l]) {
      if (visited[c]) continue;
      visited[c] = 1;
      if (match_of[c] == none || augment(match_of[c])) {
        match_of[c] = l;
        return true;
      }
    }
    return false;
  };
  for (std::size_t l = 0; l < adj.size(); l++) {
    std::fill(visited.begin(), visited.end(), 0);
    if (!augment(l)) return false;
  }
  return true;
}

// As bottleneck_dist_above (delta = 0 gives the exact bottleneck distance).
// Like bottleneck_dist, the costs above delta are sorted once (on intervals,
// exactly on ties) and replaced by their ranks; the binary search then only
// compares integers.
inline std::optional<FT> bottleneck_above(const std::vector<FBar>& bars1,
                                          const std::vector<FBar>& bars2, const FT& delta,
                                          const Slice& sl, Store& st) {
  const Eval E{sl, st};
  std::vector<FBar> A, B;
  std::vector<std::size_t> inf_A, inf_B;    // birth pushes
  for (const FBar& b : bars1) (b.infinite ? inf_A.push_back(b.b) : A.push_back(b));
  for (const FBar& b : bars2) (b.infinite ? inf_B.push_back(b.b) : B.push_back(b));
  if (inf_A.size() != inf_B.size()) return std::nullopt;
  auto by_push = [&](std::size_t a, std::size_t b) { return less(st.pushes[a], st.pushes[b], sl); };
  std::sort(inf_A.begin(), inf_A.end(), by_push);
  std::sort(inf_B.begin(), inf_B.end(), by_push);
  std::vector<FBar> IA, IB;
  for (std::size_t k = 0; k < inf_A.size(); k++) {
    IA.push_back(FBar{inf_A[k], 0, true});
    IB.push_back(FBar{inf_B[k], 0, true});
  }
  static const FT zero_ft(0);
  Cost result = E.constant(zero_ft);   // the largest birth difference of the infinite bars
  for (std::size_t k = 0; k < IA.size(); k++) {
    Cost c = E.make(Cost::births, &IA[k], &IB[k]);
    if (E.lt(result, c)) result = std::move(c);
  }
  const Cost thr = E.constant(delta);
  auto finish = [&](const Cost& finite) {     // max(result, finite), exactly
    return E.exact(E.lt(result, finite) ? finite : result);
  };

  // Long bars (half-length > delta) and the costs above delta that involve
  // them: each candidate writes its rank into a slot.
  const std::size_t n = A.size(), m = B.size();
  struct Cand {
    Cost c;
    int* slot;
  };
  std::vector<Cost> halfA, halfB;
  std::vector<std::size_t> longA, longB;
  for (std::size_t i = 0; i < n; i++) {
    Cost h = E.make(Cost::half, &A[i]);
    if (E.lt(thr, h)) { longA.push_back(i); halfA.push_back(std::move(h)); }
  }
  for (std::size_t j = 0; j < m; j++) {
    Cost h = E.make(Cost::half, &B[j]);
    if (E.lt(thr, h)) { longB.push_back(j); halfB.push_back(std::move(h)); }
  }
  if (longA.empty() && longB.empty()) return finish(thr);
  std::vector<int> need_A(longA.size()), need_B(longB.size());
  std::vector<int> rank_AB(longA.size() * m, -1), rank_BA(longB.size() * n, -1);
  std::vector<Cand> cands;
  for (std::size_t k = 0; k < longA.size(); k++) {
    cands.push_back(Cand{std::move(halfA[k]), &need_A[k]});
    for (std::size_t j = 0; j < m; j++) {
      Cost c = E.make(Cost::pair, &A[longA[k]], &B[j]);
      if (E.lt(thr, c)) cands.push_back(Cand{std::move(c), &rank_AB[k * m + j]});
    }
  }
  for (std::size_t k = 0; k < longB.size(); k++) {
    cands.push_back(Cand{std::move(halfB[k]), &need_B[k]});
    for (std::size_t i = 0; i < n; i++) {
      Cost c = E.make(Cost::pair, &A[i], &B[longB[k]]);
      if (E.lt(thr, c)) cands.push_back(Cand{std::move(c), &rank_BA[k * n + i]});
    }
  }
  std::sort(cands.begin(), cands.end(),
            [&](const Cand& x, const Cand& y) { return E.lt(x.c, y.c); });
  std::vector<std::size_t> first;   // first candidate of each rank
  for (std::size_t k = 0; k < cands.size(); k++) {
    if (k == 0 || E.lt(cands[k - 1].c, cands[k].c)) first.push_back(k);
    *cands[k].slot = int(first.size()) - 1;
  }
  auto feasible = [&](int r) {
    return coverable(need_A, rank_AB, m, r) && coverable(need_B, rank_BA, n, r);
  };
  if (feasible(-1)) return finish(thr);
  // The largest rank always works: every long bar's half-length is at most it.
  int lo = 0, hi = int(first.size()) - 1;
  while (lo < hi) {
    const int mid = (lo + hi) / 2;
    if (feasible(mid)) hi = mid;
    else lo = mid + 1;
  }
  return finish(cands[first[lo]].c);
}

inline std::optional<FT> F_above(const Module& M, const Module& N, const FT& s, const FT& t,
                                 const FT& delta) {
  const Slice sl(s, t);
  Store st;
  std::vector<FBar> a, b;
  for (const Presentation& P : M.summands) slice_barcode(P, sl, st, a);
  for (const Presentation& P : N.summands) slice_barcode(P, sl, st, b);
  return bottleneck_above(a, b, delta, sl, st);
}

}  // namespace filtered

// Use the filtered evaluation (default) or exact arithmetic throughout.
inline bool use_filter = true;

// F at the slice y = s x + t; std::nullopt means infinity.
inline std::optional<FT> F(const Module& M, const Module& N, const FT& s, const FT& t) {
  return use_filter ? filtered::F_above(M, N, s, t, FT(0)) : F_exact(M, N, s, t);
}

// F if F > delta, else delta; std::nullopt means infinity.
inline std::optional<FT> F_above(const Module& M, const Module& N, const FT& s, const FT& t,
                                 const FT& delta) {
  return use_filter ? filtered::F_above(M, N, s, t, delta) : F_above_exact(M, N, s, t, delta);
}

// Largest F over the vertices of one strip. std::nullopt means infinity.
inline std::optional<FT> max_F_on_vertices(const Arrangement_2& arr,
    const Module& M, const Module& N) {
  FT best(0);
  for (auto v = arr.vertices_begin(); v != arr.vertices_end(); ++v) {
    std::optional<FT> f = F(M, N, v->point().x(), v->point().y());
    if (!f) return std::nullopt;
    best = std::max(best, *f);
  }
  return best;
}

}  // namespace matching
