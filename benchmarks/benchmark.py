"""Benchmark tables for qaoa3-lab.  Run: python3 benchmarks/benchmark.py

Deterministic (fixed seeds).  Full statevector, no sampling.  Values
labelled F2*/F3* are the best found by multi-start Nelder-Mead from the
warm angles in qaoa3.core plus seeded random starts; they are lower
bounds on the true optima, tight at the printed precision for the small
graphs (cross-checked with more starts during development).
"""

import math
import random
import statistics
import sys
import time
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from qaoa3.core import (  # noqa: E402
    WARM_ANGLES,
    append_layer,
    cut_values,
    delete_layer_subset_values,
    expected_cut_fraction,
    girth,
    maxcut,
    named_graphs,
    nelder_mead_max,
    optimize_qaoa,
    p1_edge_formula,
    probabilities,
    random_cubic,
    split_angles,
    triangle_counts,
)


# Bipartite cubic graphs optimise in a different angle basin than the
# Petersen warm start (Heawood F3 0.7854 from Petersen angles alone vs
# 0.8495 with this start), so p=3 always also tries these angles.
BIPARTITE_P3 = [0.458, 0.737, 0.848, 0.657, 0.582, 0.383]


def starts_for(n):
    return 3 if n <= 10 else (2 if n == 12 else 1)


def main():
    t0 = time.time()
    graphs = named_graphs()
    cache = {}

    print("== 1. Named cubic graphs: optimal expected cut fraction ==")
    print(f"{'graph':<12}{'n':>3}{'girth':>6}{'maxcut':>8}"
          f"{'F1*':>8}{'F2*':>8}{'F3*':>8}{'gain32':>8}{'gain21':>8}")
    for name, (n, edges) in graphs.items():
        vals = cut_values(n, edges)
        row = {}
        for p in (1, 2, 3):
            row[p] = optimize_qaoa(
                n, edges, p, starts=starts_for(n), seed=7, iters=150,
                vals=vals,
                extra_starts=[BIPARTITE_P3] if p == 3 else ())
        cache[name] = (n, edges, vals, row)
        print(f"{name:<12}{n:>3}{girth(n, edges):>6}"
              f"{maxcut(n, edges, vals):>5}/{len(edges):<2}"
              f"{row[1][0]:>8.4f}{row[2][0]:>8.4f}{row[3][0]:>8.4f}"
              f"{row[3][0] - row[2][0]:>8.4f}{row[2][0] - row[1][0]:>8.4f}",
              flush=True)

    print("\n== 2. p=1 closed form: triangle penalty per edge ==")
    gamma, beta = math.asin(1 / math.sqrt(3)), math.pi / 8
    print(f"triangle-free optimum angles gamma={gamma:.4f} beta={beta:.4f}")
    for t in (0, 1, 2):
        print(f"  triangles/edge t={t}: F1 edge = "
              f"{p1_edge_formula(gamma, beta, t):.4f}")
    for name in ("prism6", "gp6,2"):
        n, edges, vals, row = cache[name]
        mean_t = statistics.mean(triangle_counts(n, edges))
        print(f"  {name}: mean t={mean_t:.3f}, F1*={row[1][0]:.4f}")

    print("\n== 3. Append-only third layer vs full re-optimisation ==")
    print(f"{'graph':<12}{'F2*':>8}{'append':>8}{'append gain':>12}"
          f"{'F3*':>8}{'full gain':>10}{'share':>7}")
    for name in ("K3,3", "prism6", "cube8", "wagner8", "petersen10",
                 "heawood14", "gp7,2"):
        n, edges, vals, row = cache[name]
        fa, _ = append_layer(n, edges, row[2][1], vals=vals,
                             starts=2 if n > 10 else 6,
                             iters=90 if n > 10 else 180)
        share = (fa - row[2][0]) / (row[3][0] - row[2][0])
        print(f"{name:<12}{row[2][0]:>8.4f}{fa:>8.4f}{fa - row[2][0]:>12.4f}"
              f"{row[3][0]:>8.4f}{row[3][0] - row[2][0]:>10.4f}{share:>7.2f}",
              flush=True)

    print("\n== 4. Delete third layer: re-optimise k of the remaining "
          "4 angles ==")
    for name in ("cube8", "petersen10", "K3,3"):
        n, edges, vals, row = cache[name]
        ladder = delete_layer_subset_values(n, edges, row[3][1], vals=vals, iters=180)
        cells = "  ".join(f"k={k}: {ladder[k][0]:.4f}{ladder[k][1]}"
                           for k in range(5))
        print(f"  {name:<12} F2*={row[2][0]:.4f}  {cells}", flush=True)

    print("\n== 5. Fixed Petersen angles transferred unchanged ==")
    for p in (2, 3):
        g, b = split_angles(WARM_ANGLES[p], p)
        vals_f = []
        for name, (n, edges) in graphs.items():
            f = expected_cut_fraction(n, edges, g, b)
            vals_f.append((f, name))
        worst = min(vals_f)
        print(f"  p={p}: min {worst[0]:.4f} ({worst[1]}), "
              f"max {max(vals_f)[0]:.4f} ({max(vals_f)[1]}), "
              + ", ".join(f"{name} {f:.4f}" for f, name in vals_f))

    print("\n== 6. Random cubic census n=10 (6 graphs, seeds 1000..1005) ==")
    gains = []
    for s in range(6):
        edges = random_cubic(10, seed=1000 + s)
        vals = cut_values(10, edges)
        f2, _ = optimize_qaoa(10, edges, 2, starts=2, seed=s, iters=150,
                              vals=vals)
        f3, _ = optimize_qaoa(10, edges, 3, starts=2, seed=s, iters=150,
                              vals=vals)
        gains.append(f3 - f2)
        print(f"  seed {1000 + s}: girth {girth(10, edges)}, "
              f"maxcut {maxcut(10, edges, vals)}/15, "
              f"F2* {f2:.4f}, F3* {f3:.4f}, gain {f3 - f2:.4f}",
              flush=True)
    print(f"  gain min {min(gains):.4f}, median "
          f"{statistics.median(gains):.4f}, max {max(gains):.4f}")

    print("\n== 7. Random cubic n=14: fixed-angle gain scan (40 graphs) ==")
    g2, b2 = split_angles(WARM_ANGLES[2], 2)
    g3, b3 = split_angles(WARM_ANGLES[3], 3)
    rows = []
    for s in range(40):
        edges = random_cubic(14, seed=2000 + s)
        vals = cut_values(14, edges)
        f2 = expected_cut_fraction(14, edges, g2, b2, vals)
        f3 = expected_cut_fraction(14, edges, g3, b3, vals)
        rows.append((f3 - f2, f2, f3, girth(14, edges),
                     maxcut(14, edges, vals), 2000 + s))
    rows.sort()
    print(f"  fixed-angle gain: min {rows[0][0]:.4f} (seed {rows[0][5]}), "
          f"median {statistics.median(r[0] for r in rows):.4f}, "
          f"max {rows[-1][0]:.4f}")
    for r in rows[:3]:
        print(f"    seed {r[5]}: girth {r[3]}, maxcut {r[4]}/21, "
              f"F2 {r[1]:.4f}, F3 {r[2]:.4f}, gain {r[0]:.4f}")
    # Refine the smallest-gain candidate with per-graph optimisation.
    seed = rows[0][5]
    edges = random_cubic(14, seed=seed)
    vals = cut_values(14, edges)
    f2, x2 = optimize_qaoa(14, edges, 2, starts=1, seed=7, iters=150,
                           vals=vals)
    fa, xa = append_layer(14, edges, x2, vals=vals, starts=2, iters=90)
    f3, _ = optimize_qaoa(14, edges, 3, starts=1, seed=7, iters=150,
                          vals=vals, extra_starts=[xa, BIPARTITE_P3])
    print(f"  refined seed {seed}: F2* {f2:.4f}, append {fa:.4f}, "
          f"F3* {f3:.4f}, gain {f3 - f2:.4f}", flush=True)

    print("\n== 8. Sampling at p=3 optimum (Petersen) ==")
    n, edges, vals, row = cache["petersen10"]
    g, b = split_angles(row[3][1], 3)
    probs = probabilities(n, edges, g, b, vals)
    mc = maxcut(n, edges, vals)
    dist = defaultdict(float)
    for v, p_ in zip(vals, probs):
        dist[v] += p_
    mean = sum(v * p_ for v, p_ in zip(vals, probs))
    var = sum(p_ * (v - mean) ** 2 for v, p_ in zip(vals, probs))
    print(f"  F3* {row[3][0]:.4f}, P(cut=maxcut={mc}) = {dist[mc]:.4f}, "
          f"P(cut>={mc - 1}) = {dist[mc] + dist[mc - 1]:.4f}, "
          f"sd(cut) = {math.sqrt(var):.4f}")
    print("  distribution:", {k: round(dist[k], 4) for k in sorted(dist)})

    print("\n== 9. Angle perturbation and local optima (Petersen p=3) ==")
    rng = random.Random(5)
    base = row[3][0]
    for sigma in (0.01, 0.03, 0.1):
        drops = []
        for _ in range(24):
            gg = [x + rng.gauss(0, sigma) for x in g]
            bb = [x + rng.gauss(0, sigma) for x in b]
            drops.append(base - expected_cut_fraction(n, edges, gg, bb, vals))
        print(f"  sigma {sigma}: mean drop {statistics.mean(drops):.5f}, "
              f"max drop {max(drops):.5f}")
    local = []
    for s in range(12):
        r = random.Random(100 + s)
        x0 = ([r.uniform(0, 1.4) for _ in range(3)]
              + [r.uniform(0, 0.8) for _ in range(3)])

        def f(x):
            gg, bb = split_angles(x, 3)
            return expected_cut_fraction(n, edges, gg, bb, vals)

        v, _ = nelder_mead_max(f, x0, step=0.25, iters=200)
        local.append(v)
    print(f"  12 random starts: {sum(1 for v in local if v > max(local) - 0.001)}"
          f" reach within 0.001 of best {max(local):.4f}; "
          f"median {statistics.median(local):.4f}, min {min(local):.4f}")

    print(f"\nTotal benchmark time: {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
