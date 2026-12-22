"""Exact small-scale QAOA for MaxCut on cubic graphs.

Reconstruction inspired by arXiv:2612.34260 (abstract only): compare two
and three QAOA layers on connected cubic graphs, the gain from appending
a third layer, and what happens when the third layer is deleted again.

Conventions
-----------
Cost Hamiltonian  C = sum_{(u,v) in E} (1 - Z_u Z_v) / 2  (cut size).
QAOA state        |psi> = prod_{l=1..p} exp(-i beta_l sum_i X_i)
                                          exp(-i gamma_l C) |+>^n
applied right to left (layer 1 first).  The objective F is the expected
cut *fraction* <C>/|E|, matching the percentages in the abstract
(78%, 71.5%, 75%), not the ratio to MaxCut.

Everything is a full statevector simulation (no sampling) with the
standard library only.  Angles are transcendental, so values are float;
the p=1 closed form below is exact and is used as an oracle for the
statevector code.
"""

from __future__ import annotations

import itertools
import math
import random
from collections import deque


# ---------------------------------------------------------------- graphs

def adjacency(n, edges):
    adj = [set() for _ in range(n)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    return adj


def is_cubic_connected(n, edges):
    adj = adjacency(n, edges)
    if any(len(a) != 3 for a in adj):
        return False
    seen = {0}
    queue = deque([0])
    while queue:
        u = queue.popleft()
        for w in adj[u]:
            if w not in seen:
                seen.add(w)
                queue.append(w)
    return len(seen) == n


def girth(n, edges):
    adj = adjacency(n, edges)
    best = math.inf
    for s in range(n):
        dist = {s: 0}
        parent = {s: -1}
        queue = deque([s])
        while queue:
            u = queue.popleft()
            for w in adj[u]:
                if w not in dist:
                    dist[w] = dist[u] + 1
                    parent[w] = u
                    queue.append(w)
                elif parent[u] != w and parent[w] != u:
                    best = min(best, dist[u] + dist[w] + 1)
    return best


def triangle_counts(n, edges):
    """Common neighbours per edge (triangles through that edge)."""
    adj = adjacency(n, edges)
    return [len(adj[u] & adj[v]) for u, v in edges]


def cut_values(n, edges):
    """Cut size of every computational basis state, as a list of 2^n ints."""
    vals = [0] * (1 << n)
    for x in range(1 << n):
        c = 0
        for u, v in edges:
            c += ((x >> u) ^ (x >> v)) & 1
        vals[x] = c
    return vals


def maxcut(n, edges, vals=None):
    if vals is None:
        vals = cut_values(n, edges)
    return max(vals)


def named_graphs():
    """Deterministic cubic graphs used throughout the lab."""
    g = {}
    g["K3,3"] = (6, [(i, 3 + j) for i in range(3) for j in range(3)])
    g["prism6"] = (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3),
                       (0, 3), (1, 4), (2, 5)])
    g["cube8"] = (8, [(i, i ^ b) for b in (1, 2, 4)
                      for i in range(8) if i < i ^ b])
    g["wagner8"] = (8, [(i, (i + 1) % 8) for i in range(8)]
                    + [(i, i + 4) for i in range(4)])
    g["petersen10"] = (10, [(i, (i + 1) % 5) for i in range(5)]
                       + [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
                       + [(i, 5 + i) for i in range(5)])
    g["gp6,2"] = (12, [(i, (i + 1) % 6) for i in range(6)]
                  + [(6 + i, 6 + (i + 2) % 6) for i in range(6)]
                  + [(i, 6 + i) for i in range(6)])
    g["prism12"] = (12, [(i, (i + 1) % 12) for i in range(12)]
                    + [(i, i + 6) for i in range(6)])
    g["heawood14"] = (14, [(i, (i + 1) % 14) for i in range(14)]
                      + [(i, (i + 5) % 14) for i in range(0, 14, 2)])
    g["gp7,2"] = (14, [(i, (i + 1) % 7) for i in range(7)]
                  + [(7 + i, 7 + (i + 2) % 7) for i in range(7)]
                  + [(i, 7 + i) for i in range(7)])
    return g


def random_cubic(n, seed):
    """Seeded random connected cubic graph via the pairing model.

    Stubs are paired uniformly; pairings with loops, multi-edges or a
    disconnected result are rejected.  Deterministic in ``seed``.
    """
    if n % 2 or n < 4:
        raise ValueError("cubic graph needs even n >= 4")
    rng = random.Random(seed)
    while True:
        stubs = [i for i in range(n) for _ in range(3)]
        rng.shuffle(stubs)
        edges = set()
        ok = True
        for i in range(0, len(stubs), 2):
            u, v = stubs[i], stubs[i + 1]
            if u == v:
                ok = False
                break
            e = (min(u, v), max(u, v))
            if e in edges:
                ok = False
                break
            edges.add(e)
        if ok and is_cubic_connected(n, sorted(edges)):
            return sorted(edges)


# ------------------------------------------------------------- statevector

def probabilities(n, edges, gammas, betas, vals=None):
    """Exact output distribution of the QAOA circuit (list of 2^n floats)."""
    if vals is None:
        vals = cut_values(n, edges)
    size = 1 << n
    m = len(edges)
    amp = 1.0 / math.sqrt(size)
    re = [amp] * size
    im = [0.0] * size
    for gamma, beta in zip(gammas, betas):
        phr = [math.cos(-gamma * k) for k in range(m + 1)]
        phi = [math.sin(-gamma * k) for k in range(m + 1)]
        for x, v in enumerate(vals):
            c, s = phr[v], phi[v]
            a, b = re[x], im[x]
            re[x] = a * c - b * s
            im[x] = a * s + b * c
        cb, sb = math.cos(beta), math.sin(beta)
        for q in range(n):
            step = 1 << q
            for base in range(0, size, step << 1):
                for x in range(base, base + step):
                    y = x | step
                    a, b, c, d = re[x], im[x], re[y], im[y]
                    re[x] = cb * a + sb * d
                    im[x] = cb * b - sb * c
                    re[y] = cb * c + sb * b
                    im[y] = cb * d - sb * a
    return [re[x] * re[x] + im[x] * im[x] for x in range(size)]


def expected_cut_fraction(n, edges, gammas, betas, vals=None):
    if vals is None:
        vals = cut_values(n, edges)
    probs = probabilities(n, edges, gammas, betas, vals)
    return sum(v * p for v, p in zip(vals, probs)) / len(edges)


def edge_expectations(n, edges, gammas, betas, vals=None):
    probs = probabilities(n, edges, gammas, betas, vals)
    out = []
    for u, v in edges:
        out.append(sum(p for x, p in enumerate(probs)
                       if ((x >> u) ^ (x >> v)) & 1))
    return out


# ------------------------------------------------------------ p = 1 exact

def p1_edge_formula(gamma, beta, triangles):
    """Exact p=1 expectation for one edge of a cubic graph.

    Derived by Pauli propagation: with t common neighbours of the edge
    endpoints,

        <C_e> = 1/2 + (1/2) sin(4 beta) sin(gamma) cos^2(gamma)
                    - (t/2) sin^2(2 beta) sin^2(gamma) cos^2(gamma).

    The triangle term is a pure penalty: it vanishes at beta = 0 and is
    maximal exactly where the triangle-free term wants beta = pi/8.
    """
    return (0.5
            + 0.5 * math.sin(4 * beta) * math.sin(gamma) * math.cos(gamma) ** 2
            - 0.5 * triangles * math.sin(2 * beta) ** 2
            * math.sin(gamma) ** 2 * math.cos(gamma) ** 2)


def p1_fraction_formula(gamma, beta, mean_triangles):
    return p1_edge_formula(gamma, beta, mean_triangles)


def p1_triangle_free_optimum():
    """(value, gamma, beta) for any triangle-free cubic graph at p=1."""
    return (0.5 + 1.0 / (3.0 * math.sqrt(3.0)),
            math.asin(1.0 / math.sqrt(3.0)), math.pi / 8.0)


# -------------------------------------------------------------- optimiser

def nelder_mead_max(f, x0, step=0.25, iters=300, tol=1e-11):
    """Deterministic Nelder-Mead maximisation; never worse than f(x0)."""
    n = len(x0)
    pts = [list(x0)]
    for i in range(n):
        p = list(x0)
        p[i] += step
        pts.append(p)
    vals = [f(p) for p in pts]
    for _ in range(iters):
        order = sorted(range(n + 1), key=lambda i: -vals[i])
        pts = [pts[i] for i in order]
        vals = [vals[i] for i in order]
        if max(abs(vals[i] - vals[0]) for i in range(n + 1)) < tol:
            break
        cent = [sum(pts[i][j] for i in range(n)) / n for j in range(n)]
        xr = [cent[j] + (cent[j] - pts[-1][j]) for j in range(n)]
        fr = f(xr)
        if fr > vals[0]:
            xe = [cent[j] + 2.0 * (cent[j] - pts[-1][j]) for j in range(n)]
            fe = f(xe)
            pts[-1], vals[-1] = (xe, fe) if fe > fr else (xr, fr)
        elif fr > vals[-2]:
            pts[-1], vals[-1] = xr, fr
        else:
            xc = [cent[j] + 0.5 * (pts[-1][j] - cent[j]) for j in range(n)]
            fc = f(xc)
            if fc > vals[-1]:
                pts[-1], vals[-1] = xc, fc
            else:
                for i in range(1, n + 1):
                    pts[i] = [pts[0][j] + 0.5 * (pts[i][j] - pts[0][j])
                              for j in range(n)]
                    vals[i] = f(pts[i])
    i = max(range(n + 1), key=lambda i: vals[i])
    return vals[i], pts[i]


# Warm-start angle vectors (gammas then betas) found on the Petersen graph;
# they transfer well across cubic graphs and keep the optimiser honest.
WARM_ANGLES = {
    1: [0.6154714835991177, 0.3926993544984334],
    2: [0.4873552108020818, 0.8750202531515313,
        0.49215186952263557, 0.23057252156573732],
    3: [0.4275710541033665, 0.9341127328163825, 1.228962429556118,
        0.501210328236998, 0.29801359377153425, 0.19284772779980686],
}


def split_angles(x, p):
    return list(x[:p]), list(x[p:])


def optimize_qaoa(n, edges, p, starts=4, seed=1, iters=300, vals=None,
                  extra_starts=()):
    """Best (value, angle vector) found for depth p from several starts."""
    if vals is None:
        vals = cut_values(n, edges)

    def f(x):
        gammas, betas = split_angles(x, p)
        return expected_cut_fraction(n, edges, gammas, betas, vals)

    rng = random.Random(seed)
    inits = [list(WARM_ANGLES[p])]
    inits.extend(list(s) for s in extra_starts)
    while len(inits) < starts:
        inits.append([rng.uniform(0.0, 1.4) for _ in range(p)]
                     + [rng.uniform(0.0, 0.8) for _ in range(p)])
    best = (-1.0, None)
    for x0 in inits[:max(starts, len(inits))]:
        v, x = nelder_mead_max(f, x0, step=0.25, iters=iters)
        # polish with a smaller simplex
        v, x = nelder_mead_max(f, x, step=0.05, iters=iters // 2)
        if v > best[0]:
            best = (v, x)
    return best


def append_layer(n, edges, angles_p, vals=None, starts=6, seed=3, iters=200):
    """Append one layer to a fixed p-layer circuit, optimising only the
    two new angles.  Returns (value, angle vector of length 2(p+1))."""
    p = len(angles_p) // 2
    if vals is None:
        vals = cut_values(n, edges)
    gammas, betas = split_angles(angles_p, p)

    def f(y):
        return expected_cut_fraction(n, edges, gammas + [y[0]],
                                     betas + [y[1]], vals)

    rng = random.Random(seed)
    inits = [[0.0, 0.0], [0.9, 0.2], [0.5, 0.4]]
    while len(inits) < starts:
        inits.append([rng.uniform(0.0, 1.6), rng.uniform(0.0, 0.8)])
    best = (-1.0, None)
    for y0 in inits:
        v, y = nelder_mead_max(f, y0, step=0.2, iters=iters)
        if v > best[0]:
            best = (v, y)
    v, y = best
    return v, gammas + [y[0]] + betas + [y[1]]


def delete_layer_subset_values(n, edges, angles_p3, vals=None, iters=250):
    """Delete the third layer, then re-optimise subsets of the remaining
    four angles.

    Returns a dict k -> (best value, subset) for k = 0..4 changed angles.
    k=0 is the truncated circuit as-is; k=4 is full p=2 re-optimisation
    from the truncated angles.
    """
    if vals is None:
        vals = cut_values(n, edges)
    gammas, betas = split_angles(angles_p3, 3)
    base = gammas[:2] + betas[:2]

    def value(x):
        g, b = split_angles(x, 2)
        return expected_cut_fraction(n, edges, g, b, vals)

    out = {}
    for k in range(5):
        best = (-1.0, None)
        for subset in itertools.combinations(range(4), k):
            if k == 0:
                v, x = value(base), list(base)
            else:
                def f(y, subset=subset):
                    x = list(base)
                    for idx, val in zip(subset, y):
                        x[idx] = val
                    return value(x)

                v, y = nelder_mead_max(f, [base[i] for i in subset],
                                       step=0.2, iters=iters)
                x = list(base)
                for idx, val in zip(subset, y):
                    x[idx] = val
            if v > best[0]:
                best = (v, subset)
        out[k] = best
    return out
