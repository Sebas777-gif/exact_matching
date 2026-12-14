#!/usr/bin/env python3
"""Benchmarks for the interleaving bracket d_match <= d_I <= U, the analogue of
bench.py for notes/interleaving_upper_bound/.

  ./interleave_bench.py finite    the 18 random pairs with a finite matching distance
  ./interleave_bench.py random    every pair of tests/random_bifiltrations/*.bif
  ./interleave_bench.py pairs F   the pairs listed in F (.bif files or .scc minimal
                                  presentations; results in tests/interleaving_<F>.txt)

Per pair:
  1. mpfree + AIDA decomposition of each .bif (cached in data_benchmarks/sccsum_cache/).
  2. If the ranks at infinity differ, d_match = d_I = inf and the pair is done.
  3. L: max F over the lines of the two largest summands per side (play --a0-grades),
     a lower bound on d_match.
  4. U: bottleneck over the summands with certified pair costs (grlina backend).
     If U = inf because the summands differ in rank at infinity (e.g. a summand of
     rank 3 against three of rank 1; common in H1), the summands that cannot be
     matched 1:1 are grouped, each group replaced by its direct sum, and the groups
     improved by local search (notes/interleaving_upper_bound/rank_groups.py; at
     most --group-evals evaluations).
  5. If L < U: look for a line with F >= U (play --target) among the lines of the
     summands that bind U; if found, d_I = U.
  6. L2, if still L < U: the same over the lines of all summands of size > L. Not
     reaching U, play reports max F over these lines, which raises L (L_lines keeps
     the L of step 3). Later certificates would use subsets of these lines and are
     skipped.
  7. Block stage, if still L < U: merge all summands of size > L on each side and
     binary-search an interleaving of the two sums (sampled; --block-samples). If it
     lowers U, compare it with L again. U_summands keeps the U of step 4.
  8. Whole stage, if still L < U: binary search over the candidates in [L, U) for
     the whole modules. If all decisions are exhaustive (h <= --whole-enum), the
     result is d_I exactly (status exact, exact_by enumeration), possibly > d_match.
The summand, grouping, block and whole stage stop after --stage-timeout seconds each. The
summand stage then leaves out the pair costs not computed yet (their number is in
'unfinished'; U stays valid, possibly larger); block and whole stage are skipped
(block_h or whole_h 'timeout', as 'failed' at the memory cap).
exact_by says why a pair is exact: L=U, line (certificate), enumeration, or zero
(one module is zero: d_I = the largest summand size of the other).
Status: exact (d_I known: see exact_by), bracket (L < U), infinite, timeout,
error, or ??? (skipped with Ctrl+N).

Each pair runs in its own process, killed after --timeout seconds. Pairs whose
ranks at infinity differ are decided in the main process (no child, seconds ~0).
Results go to tests/interleaving_{finite,random}.txt, with _dim1 etc. for --dim 1. One row per
pair is appended to the results file right away; a second run resumes after the
last completed pair (timed-out and failed pairs are not retried unless --retry-timeouts;
--recompute-finite reruns every pair whose status is not infinite).
Ctrl+N skips the running pair. Ctrl+C stops and keeps all completed rows.
"""

import argparse
import json
import os
import shutil
import signal
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
NOTES = ROOT / "notes" / "interleaving_upper_bound"
CACHE = ROOT / "data_benchmarks" / "sccsum_cache"
sys.path.insert(0, str(NOTES))
import bench  # noqa: E402  (Results, run, Ctrl+N handling, the pair lists)
from bench import BIF_DIR, FINITE, Results  # noqa: E402

COLUMNS = ["file_a", "file_b", "status", "L", "U", "U_over_L", "certified",
           "summands_a", "summands_b", "rank_inf_a", "rank_inf_b", "pair_costs", "decisions",
           "max_h", "all_exact", "aida_s", "lower_s", "U_s", "certify_s", "seconds",
           "U_summands", "block_gens", "block_h", "block_s", "whole_h", "whole_exact",
           "whole_s", "exact_by", "L_lines", "L2_s", "unfinished", "groups",
           "group_evals", "group_s"]
REL = 1e-9   # relative tolerance for L = U and for the line certificate


# --- one pair (runs in a child process) ---------------------------------------------

def find_binary(env, candidates, name):
    if os.environ.get(env):
        return os.environ[env]
    for c in candidates:
        p = Path.home() / c
        if os.access(p, os.X_OK):
            return str(p)
    found = shutil.which(name)
    if not found:
        sys.exit(f"error: {name} not found; set ${env}")
    return found


def write_chain(bif, path, dim):
    """C_{d+1} -> C_d -> C_{d-1} as scc2020, as include/bif_io.hpp writes it
    (write_chain_complex_scc), so that mpfree presents H_d."""
    lines = [l.split("#", 1)[0].strip() for l in bif.read_text().splitlines()]
    lines = [l for l in lines if l]
    if lines[0] == "bifiltration_phat_like":
        lines = lines[1:]
    n = int(lines[0])
    simplices = []
    for l in lines[1:n + 1]:
        w = l.split()
        simplices.append((int(w[0]), float(w[1]), float(w[2]), [int(b) for b in w[3:]]))
    rank, by_dim = [], {}
    for d, *_ in simplices:
        rank.append(by_dim.get(d, 0))
        by_dim[d] = rank[-1] + 1
    high, mid, low = dim + 1, dim, dim - 1
    out = ["scc2020", "2", f"{by_dim.get(high, 0)} {by_dim.get(mid, 0)} "
                           f"{by_dim.get(low, 0) if low >= 0 else 0}"]

    def rows(d, face):
        for sd, x, y, bd in simplices:
            if sd == d:
                faces = [str(rank[b]) for b in bd if face >= 0 and simplices[b][0] == face]
                out.append(f"{x:.8f} {y:.8f} ;" + "".join(" " + f for f in faces))

    rows(high, mid)
    rows(mid, low)
    if low >= 0:
        rows(low, -1)
    path.write_text("\n".join(out) + "\n")


def decompose(bif, dim):
    """The AIDA decomposition of H_dim of bif, cached; and the seconds it took
    (when it was computed). A .scc file is taken as a minimal presentation of the
    module itself (dim is ignored) and only decomposed."""
    CACHE.mkdir(parents=True, exist_ok=True)
    if bif.suffix == ".scc":
        out = CACHE / f"{bif.stem}.pres.sccsum"
        secs = out.with_suffix(".seconds")
        if not out.exists():
            aida = os.environ.get("AIDA_WITHOUT_STATS") or find_binary(
                "AIDA", ["AIDA/build/aida"], "aida")
            t = time.time()
            subprocess.run([str(aida), "-l", "-o", f"{out}.part", str(bif)], check=True,
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            Path(f"{out}.part").rename(out)
            secs.write_text(f"{time.time() - t}\n")
        return out, float(secs.read_text())
    out = CACHE / f"{bif.stem}.dim{dim}.sccsum"
    secs = out.with_suffix(".seconds")
    if not out.exists():
        mpfree = find_binary("MPFREE", ["hera_aida_matching/extern/mpfree/build/mpfree",
                                        "mpfree/build/mpfree"], "mpfree")
        aida = os.environ.get("AIDA_WITHOUT_STATS") or find_binary(
            "AIDA", ["AIDA/build/aida"], "aida")
        with tempfile.TemporaryDirectory(prefix="ibench_") as tmp:
            chain, pres = Path(tmp) / "chain.scc", Path(tmp) / "pres.scc"
            t = time.time()
            write_chain(bif, chain, dim)
            for cmd in ([mpfree, chain, pres], [aida, "-l", "-o", f"{out}.part", pres]):
                subprocess.run([str(c) for c in cmd], check=True,
                               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            Path(f"{out}.part").rename(out)
            secs.write_text(f"{time.time() - t}\n")
    return out, float(secs.read_text())


def rank_at_infinity(S):
    """dim M at (inf, inf): generators minus the rank of all relations, summed."""
    from interleave import reduce_basis
    return sum(len(A.gens) - len(reduce_basis(A.bd)) for A in S)


def merge(S):
    """The direct sum of the summands S, as one module."""
    from interleave import direct_sum
    return direct_sum(S)


def one_pair(args):
    """The bracket for one pair; prints one JSON line (the row values)."""
    import interleave
    import play_lines
    from certify_test import binding_grades
    from interleave import TOL, read_sccsum, summand_bound, triviality
    interleave.set_backend("grlina")
    os.environ["INTERLEAVE_PROCS"] = str(args.procs)
    if args.memory_gb > 0:
        # Per process, inherited by interleave_decide and play. A decision on whole
        # modules of ~100 generators needs several GB; without a cap, parallel runs
        # have exhausted the RAM.
        import resource
        cap = int(args.memory_gb * 2**30)
        resource.setrlimit(resource.RLIMIT_AS, (cap, cap))

    class StageTimeout(Exception):
        pass

    def stage_timeout(signum, frame):
        raise StageTimeout

    def capped(f, *a, **kw):
        """(f(*a, **kw), ""), or (None, "failed") if interleave_decide ran out of memory,
        or (None, "timeout") after --stage-timeout seconds. The interleave_decide child
        is killed when interrupted, so none is left running."""
        signal.signal(signal.SIGALRM, stage_timeout)
        signal.setitimer(signal.ITIMER_REAL, args.stage_timeout)   # 0: no limit
        try:
            return f(*a, **kw), ""
        except (subprocess.CalledProcessError, MemoryError):
            return None, "failed"
        except StageTimeout:
            return None, "timeout"
        finally:
            signal.setitimer(signal.ITIMER_REAL, 0)
    play_lines.PLAY = Path(args.play)

    (pa, ta), (pb, tb) = decompose(Path(args.a), args.dim), decompose(Path(args.b), args.dim)
    SM, SN = read_sccsum(pa), read_sccsum(pb)
    row = dict(summands_a=len(SM), summands_b=len(SN), aida_s=f"{ta + tb:.2f}",
               rank_inf_a=rank_at_infinity(SM), rank_inf_b=rank_at_infinity(SN))
    if row["rank_inf_a"] != row["rank_inf_b"]:
        print(json.dumps({**row, "status": "infinite", "L": "inf", "U": "inf"}))
        return
    for A in SM + SN:
        A.size = triviality(A)
    if not SM or not SN:
        # d_I(M, 0) = max size(A) over the summands A of M, exactly: M ~ 0 at eps
        # means M -> M(2 eps) is zero, i.e. it is zero on every summand. (play
        # cannot read an empty .sccsum.)
        d = max((A.size for A in SM + SN), default=0.0)
        print(json.dumps({**row, "lower_s": "0.00", "U_s": "0.00", "U_summands": f"{d:.12g}",
                          "L_lines": f"{d:.12g}", "status": "exact", "exact_by": "zero",
                          "L": f"{d:.12g}", "U": f"{d:.12g}", "U_over_L": "1.0000"}))
        return

    t = time.time()
    big = sorted(SM, key=lambda A: -A.size)[:2] + sorted(SN, key=lambda A: -A.size)[:2]
    L = play_lines.play_lower(pa, pb, [q for A in big for q in A.gens + A.rels])
    L = float(L) if L is not None else float("inf")
    row["lower_s"] = f"{time.time() - t:.2f}"

    t = time.time()
    # Pair costs not computed by --stage-timeout are left out ("unfinished"): U
    # stays valid, possibly larger. Keys and cache let the grouping reuse the costs.
    from rank_groups import grouped_bound
    for side, S in enumerate((SM, SN)):
        for i, A in enumerate(S):
            A.key = (side, (i,))
    cache = {}
    r = summand_bound(SM, SN, L, cache=cache, deadline=time.time() + args.stage_timeout
                      if args.stage_timeout > 0 else None)
    U = r["U"]
    row["U_s"] = f"{time.time() - t:.2f}"
    GM, GN = SM, SN   # the decompositions r refers to
    if U == float("inf") and args.group_evals > 0:
        t = time.time()
        rg, groups, evals = grouped_bound(
            SM, SN, L, cache=cache, max_evals=args.group_evals,
            deadline=time.time() + args.stage_timeout if args.stage_timeout > 0 else None)
        if groups:
            row.update(groups=len(groups), group_evals=evals,
                       group_s=f"{time.time() - t:.2f}")
        if rg is not None and rg["U"] < U:
            r, U, GM, GN = rg, rg["U"], rg["GM"], rg["GN"]
    pairs = r["pairs"]
    row.update(pair_costs=len(pairs), decisions=sum(p[5] for p in pairs),
               max_h=max((p[4] for p in pairs), default=0),
               all_exact=int(all(p[3] for p in pairs) and not r["unfinished"]),
               unfinished=r["unfinished"])

    row["U_summands"] = f"{U:.12g}"
    row["L_lines"] = f"{L:.12g}"
    closed = U <= L * (1 + REL)
    certified = ""
    certify_s = 0.0

    def certify(grades):
        nonlocal certify_s
        if U == float("inf"):   # play cannot target inf
            return 0
        t = time.time()
        ok = int(play_lines.play_certify(pa, pb, grades, U, rel=REL)[0])
        certify_s += time.time() - t
        return ok

    if not closed:
        certified = certify(binding_grades(GM, GN, r)[0])
    l2 = False   # L is max F over the lines of all summands of size > L
    if not closed and not certified and U < float("inf"):
        # L2: play prunes faces against its running max, not against the target, so
        # without reaching U it returns the max over this restricted A0. As L only
        # grows, later certificates (summands of size > L) would use subsets of these
        # grades and cannot reach U: they are skipped once l2 is set.
        t = time.time()
        try:
            reached, v = play_lines.play_certify(
                pa, pb, [q for A in SM + SN if A.size > L + TOL for q in A.gens + A.rels],
                U, rel=REL)
            l2 = True
            if v is not None:
                L = max(L, float(v))
            certified = int(reached)
            closed = U <= L * (1 + REL)
            row["L2_s"] = f"{time.time() - t:.2f}"
        except (subprocess.CalledProcessError, MemoryError):
            row["L2_s"] = "failed"
    if not closed and not certified and args.block_samples > 0:
        # Block stage: one decision problem for the sums of all summands of size > L
        # (the others are L-trivial), sampled. Smaller summands are needed as
        # intermediaries, so the block is not restricted to summands of size > eps.
        from hom_grlina import pair_cost_grlina
        t = time.time()
        bM = [A for A in SM if A.size > L + TOL]
        bN = [B for B in SN if B.size > L + TOL]
        M, N = merge(bM), merge(bN)
        res, fail = capped(pair_cost_grlina, M, N, L, U, samples=args.block_samples)
        cost, _, h, _ = res or (U, 0, fail, 0)
        row.update(block_gens=f"{len(M.gens)}+{len(N.gens)}", block_h=h,
                   block_s=f"{time.time() - t:.2f}")
        if cost < U:
            U = cost
            closed = U <= L * (1 + REL)
            if not closed and not l2:
                certified = certify([q for A in bM + bN for q in A.gens + A.rels])
    exact_by = "L=U" if closed else "line" if certified else ""
    if not exact_by and args.whole_enum > 0:
        # Whole stage: binary search over the candidates in [L, U) for the whole
        # modules. If every decision is exhaustive (h <= --whole-enum), the result
        # is d_I of the AIDA modules exactly, also when it is U itself.
        from hom_grlina import pair_cost_grlina
        t = time.time()
        M, N = merge(SM), merge(SN)
        res, fail = capped(pair_cost_grlina, M, N, L, U, max_enum=args.whole_enum,
                           samples=200, threads=args.procs)
        cost, exact, h, _ = res or (U, False, fail, 0)
        row.update(whole_h=h, whole_exact=int(exact), whole_s=f"{time.time() - t:.2f}")
        lowered, U = cost < U, min(U, cost)
        if exact:
            exact_by = "enumeration"
        elif U <= L * (1 + REL):
            exact_by = "L=U"
        elif lowered and not l2 and certify([q for A in SM + SN if A.size > L + TOL
                                  for q in A.gens + A.rels]):
            certified, exact_by = 1, "line"
    if certify_s:
        row["certify_s"] = f"{certify_s:.2f}"
    row.update(status="exact" if exact_by else "bracket", exact_by=exact_by, L=f"{L:.12g}",
               U=f"{U:.12g}", U_over_L=f"{U / L:.4f}" if 0 < L < float("inf") else "",
               certified=certified)
    print(json.dumps(row))


# --- the benchmark ------------------------------------------------------------------

def child_cmd(args, a, b):
    return [sys.executable, __file__, "_pair", a, b, "--dim", args.dim, "--procs",
            args.procs, "--play", args.play, "--block-samples", args.block_samples,
            "--whole-enum", args.whole_enum, "--memory-gb", args.memory_gb,
            "--stage-timeout", args.stage_timeout, "--group-evals", args.group_evals]


def benchmark(args, pairs, results):
    def redo(row):
        status = row[2] if len(row) > 2 else ""
        return (args.retry_timeouts and status in ("timeout", "error")
                or args.recompute_finite and status != "infinite"
                or args.recompute_brackets and status == "bracket")
    kept = [r for r in results.rows if not redo(r)]
    # A file from an earlier version of this script (columns are only ever appended):
    # add the new columns, empty.
    old = len(results.columns) < len(COLUMNS) and results.columns == COLUMNS[:len(results.columns)]
    if old:
        results.columns = list(COLUMNS)
        kept = [r + [""] * (len(COLUMNS) - len(r)) for r in kept]
    if len(kept) < len(results.rows) or old:   # rewrite; dropped rows are run again below
        if len(kept) < len(results.rows):
            print(f"recomputing: {len(results.rows) - len(kept)} row(s) removed")
        lines = results.path.read_text().splitlines()
        results.path.write_text("\n".join([l for l in lines if l.startswith("#")]
                                          + ["\t".join(results.columns)]
                                          + ["\t".join(r) for r in kept]) + "\n")
        results.rows = kept
    done = {(r[0], r[1]) for r in results.rows if len(r) > 2 and r[2]}
    print(f"play: {args.play}{build_note(args.play)}")
    print(f"timeout: {args.timeout:g}s per pair, {args.procs} grlina process(es), "
          f"block stage: " + (f"{args.block_samples} samples per decision"
                              if args.block_samples > 0 else "off")
          + ", whole stage: " + (f"exhaustive up to h = {args.whole_enum}"
                                 if args.whole_enum > 0 else "off")
          + (f", {args.stage_timeout:g}s per stage" if args.stage_timeout > 0 else "")
          + (f", memory cap {args.memory_gb:g} GB per process" if args.memory_gb > 0 else ""))
    print(f"results: {results.path}")
    if done:
        print(f"resuming: {len(done)} pair(s) already done")
    counts = {}
    info = {}   # file -> (summands, rank at infinity, AIDA seconds), or None

    def file_info(f):
        if f not in info:
            try:
                from interleave import read_sccsum
                p, secs = decompose(f, int(args.dim))
                S = read_sccsum(p)
                info[f] = (len(S), rank_at_infinity(S), secs)
            except Exception:   # let the child report it
                info[f] = None
        return info[f]
    quiet = 0   # infinite pairs decided here since the last printed line
    for i, (a, b, note) in enumerate(pairs, 1):
        if (a.name, b.name) in done:
            continue
        ia, ib = file_info(a), file_info(b)
        if ia and ib and ia[1] != ib[1]:   # ranks at infinity differ: d_I = inf
            row = dict.fromkeys(COLUMNS, "")
            row.update(file_a=a.name, file_b=b.name, status="infinite", L="inf", U="inf",
                       summands_a=ia[0], summands_b=ib[0], rank_inf_a=ia[1],
                       rank_inf_b=ib[1], aida_s=f"{ia[2] + ib[2]:.2f}", seconds="0")
            results.append([str(row[c]) for c in COLUMNS])
            counts["infinite"] = counts.get("infinite", 0) + 1
            quiet += 1
            if quiet % 1000 == 0:
                print(f"[{i}/{len(pairs)}] {quiet} infinite pairs (ranks at infinity differ)")
            continue
        if quiet:
            print(f"  ... {quiet} infinite pair(s) (ranks at infinity differ)")
            quiet = 0
        print(f"[{i}/{len(pairs)}] {a.name}  vs  {b.name}{note}")
        r = bench.run(child_cmd(args, a, b), args.timeout)
        row = dict.fromkeys(COLUMNS, "")
        last = (r.stdout.strip().splitlines() or [""])[-1]
        if r.status == "ok" and last.startswith("{"):
            row.update(json.loads(last))
        else:
            row["status"] = {"timeout": "timeout", "skip": "???"}.get(r.status, "error")
        row.update(file_a=a.name, file_b=b.name, seconds=r.seconds)
        counts[row["status"]] = counts.get(row["status"], 0) + 1
        text = f"  {row['status']}"
        if row["L"]:
            text += f"  L {row['L']}  U {row['U']}"
        print(f"{text}  ({r.seconds}s)")
        if row["status"] == "error":
            print("\n".join("    " + l for l in (r.stderr + r.stdout).rstrip().splitlines()[-8:]))
        results.append([row[c] for c in COLUMNS])
    if quiet:
        print(f"  ... {quiet} infinite pair(s) (ranks at infinity differ)")
    results.align()
    if counts:
        print("this run: " + ", ".join(f"{n} {s}" for s, n in sorted(counts.items())))
    print(f"Done. Results: {results.path}")
    return 0


def build_note(play):
    """Warn if play comes from a Debug build (5-10x slower)."""
    cache = Path(play).parent / "CMakeCache.txt"
    if cache.exists() and "CMAKE_BUILD_TYPE:STRING=Debug" in cache.read_text():
        return "  (WARNING: Debug build; timings are 5-10x too slow)"
    return ""


def settings(args):
    return {"dim": args.dim, "backend": "grlina", "lower": "play --a0-grades, top 2 summands",
            "certificate": "play --target"}


def default_results(name, dim):
    """tests/interleaving_NAME.txt for H0, tests/interleaving_NAME_dimD.txt else."""
    return ROOT / "tests" / (f"interleaving_{name}.txt" if str(dim) == "0"
                             else f"interleaving_{name}_dim{dim}.txt")


def cmd_finite(args):
    pairs = [(BIF_DIR / a, BIF_DIR / b, f"  (Hera: {h})") for a, b, h in FINITE]
    results = Results(args.results or default_results("finite", args.dim),
                      "Interleaving bracket: the 18 finite pairs of tests/results.txt",
                      settings(args), {"play": args.play}, COLUMNS, args.fresh)
    return benchmark(args, pairs, results)


def cmd_pairs(args):
    """The pairs listed in a file, one "A B" per line (paths relative to the
    repository root or absolute; .bif files or .scc minimal presentations)."""
    pairs = []
    for line in args.pairs_file.read_text().splitlines():
        if line.strip() and not line.startswith("#"):
            a, b = line.split()[:2]
            pairs.append(tuple(Path(x) if Path(x).is_absolute() else ROOT / x
                               for x in (a, b)) + ("",))
    results = Results(args.results or ROOT / "tests" / f"interleaving_{args.pairs_file.stem}.txt",
                      f"Interleaving bracket: the pairs of {args.pairs_file.name}",
                      settings(args), {"play": args.play, "pairs": len(pairs)}, COLUMNS, args.fresh)
    return benchmark(args, pairs, results)


def cmd_random(args):
    files = sorted(BIF_DIR.glob("*.bif"))
    pairs = [(a, b, "") for i, a in enumerate(files) for b in files[i + 1:]]
    results = Results(args.results or default_results("random", args.dim),
                      "Interleaving bracket: all pairs of tests/random_bifiltrations",
                      settings(args), {"play": args.play, "files": len(files),
                                       "pairs": len(pairs)}, COLUMNS, args.fresh)
    return benchmark(args, pairs, results)


# --- command line -------------------------------------------------------------------

def parse_args():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    sets = parser.add_subparsers(dest="set", required=True, metavar="SET")

    def common(s):
        s.add_argument("--dim", default="0", help="homology dimension (default: 0)")
        s.add_argument("--procs", default="1", metavar="P",
                       help="parallel interleave_decide processes per pair (default: 1)")
        s.add_argument("--play", default=os.environ.get("PLAY_BIN"),
                       help="play binary (default: $PLAY_BIN or build/play)")
        s.add_argument("--memory-gb", default="8", metavar="G",
                       help="address-space cap per process of a pair; a stage that "
                            "exceeds it is skipped (block_h or whole_h 'failed'); "
                            "default: 8, 0 for none")
        s.add_argument("--whole-enum", default="22", metavar="H",
                       help="whole stage for brackets: decide interleavings of the whole "
                            "modules, exhaustively if h <= H (default: 22; 0 turns the stage "
                            "off)")
        s.add_argument("--stage-timeout", default="120", metavar="S",
                       help="seconds for each of the summand, block and whole stage "
                            "(see above); default: 120, 0 for none")
        s.add_argument("--group-evals", default="30", metavar="K",
                       help="grouping of summands when U = inf (see above): at most K "
                            "evaluations of U in the local search (default: 30; 0 turns "
                            "it off)")
        s.add_argument("--block-samples", default="2000", metavar="K",
                       help="block stage for brackets: sampled maps per decision "
                            "(default: 2000; 0 turns the stage off)")

    for name, func, help in [("finite", cmd_finite, "the 18 random pairs with a finite distance"),
                             ("random", cmd_random, "every pair of tests/random_bifiltrations"),
                             ("pairs", cmd_pairs, "the pairs listed in a file (see cmd_pairs)")]:
        s = sets.add_parser(name, help=help, description=help)
        s.set_defaults(func=func)
        if name == "pairs":
            s.add_argument("pairs_file", type=Path, metavar="FILE",
                           help='one pair "A B" per line; .bif files or .scc presentations')
        common(s)
        s.add_argument("--timeout", type=float, default=float(os.environ.get("TIMEOUT", 300)),
                       metavar="S", help="seconds per pair (default: $TIMEOUT or 300)")
        s.add_argument("--results", type=Path, metavar="PATH", help="results file")
        s.add_argument("--fresh", action="store_true",
                       help="overwrite the results file instead of resuming")
        s.add_argument("--retry-timeouts", action="store_true",
                       help="run the pairs that timed out or failed before again (e.g. with a larger "
                            "--timeout)")
        s.add_argument("--recompute-brackets", action="store_true",
                       help="run the pairs with status bracket again (e.g. after enabling "
                            "the block stage)")
        s.add_argument("--recompute-finite", action="store_true",
                       help="run every pair again except those with status infinite "
                            "(which depends only on the decompositions)")
    s = sets.add_parser("_pair", help=argparse.SUPPRESS)   # one pair, in the child process
    s.set_defaults(func=one_pair)
    s.add_argument("a")
    s.add_argument("b")
    common(s)
    s.set_defaults(dim="0")

    args = parser.parse_args()
    args.dim = int(args.dim) if args.set == "_pair" else args.dim
    args.procs = int(args.procs) if args.set == "_pair" else args.procs
    args.block_samples = int(args.block_samples)
    args.whole_enum = int(args.whole_enum)
    args.memory_gb = float(args.memory_gb)
    args.stage_timeout = float(args.stage_timeout)
    args.group_evals = int(args.group_evals)
    args.play = str(Path(args.play).resolve()) if args.play else str(ROOT / "build/play")
    if getattr(args, "results", None):
        args.results = args.results.resolve()
    return args


def main():
    sys.stdout.reconfigure(line_buffering=True)
    args = parse_args()
    if args.set == "_pair":
        return args.func(args)
    for tool in (args.play, ROOT / "interleaving/build/interleave_decide"):
        if not os.access(tool, os.X_OK):
            sys.exit(f"error: not executable: {tool} (see AGENTS.md, Build)")
    os.chdir(ROOT)
    def stop(signum, frame):
        raise KeyboardInterrupt
    bench.signal.signal(bench.signal.SIGTERM, stop)
    bench.listen_for_ctrl_n()
    try:
        return args.func(args)
    except KeyboardInterrupt:
        print("\nInterrupted. Completed rows are kept.", file=sys.stderr)
        return 130


if __name__ == "__main__":
    sys.exit(main())
