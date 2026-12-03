#!/usr/bin/env python3
"""Independent checker: bounded sets of diameter one in R^8 split into 86 parts of smaller diameter.

Construction under test (n = 8, R = 2/3, t = 81/200):

* After a rigid motion every such set S lies in the lens
  L = B(0, R) ∩ B(R e8, 1).  Jung's theorem gives a circumscribed ball of
  cl(S) of radius r <= R.  Enlarge it to radius R about a centre on the ray
  from a contact point p in cl(S) through the old centre, so that p stays on
  the boundary, and use cl(S) ⊂ B(p, 1).
* Points are written x = (x', h) with x' in R^7 and h = x8.
* Lower pieces (h <= t): x' lies in the cone over one of the 78 normal regions
  of V = {±a e_i} ∪ H_7 with a = 59/25, where H_7 is the even half of {±1}^7
  (Tolmachev, arXiv:2611.16775v1, Proposition 5.2 with m = 7).
* Upper pieces (h >= t): x' lies in the cone over one of the 8 normal regions
  of a regular simplex centred at 0 in R^7.

Exact rational arithmetic proves the bounds.  Seeded stochastic searches try
to break them.  Negative controls confirm that the checks catch broken
variants.  Exit status 0 means every check held and every control was caught.
"""

import itertools
import math
import operator
import random
import sys
from fractions import Fraction as Fr

RESULTS = []


def check(name, ok, detail=""):
    """A statement that must hold for the claim to stand."""
    RESULTS.append(("check", name, bool(ok), detail))


def control(name, caught, detail=""):
    """A deliberately broken variant; it passes when the defect is caught."""
    RESULTS.append(("control", name, bool(caught), detail))


# ----------------------------------------------------------------------------
# Exact helpers


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def sqrt_lt(square, bound):
    """sqrt(square) < bound, for a rational square >= 0."""
    return bound > 0 and square < bound * bound


def sqrt_gt(square, bound):
    """sqrt(square) > bound, for a rational square >= 0."""
    return bound < 0 or square > bound * bound


def solve(rows, rhs):
    """Solve a square rational system; return None when it is singular."""
    n = len(rows)
    mat = [list(map(Fr, r)) + [Fr(b)] for r, b in zip(rows, rhs)]
    for col in range(n):
        piv = next((r for r in range(col, n) if mat[r][col] != 0), None)
        if piv is None:
            return None
        mat[col], mat[piv] = mat[piv], mat[col]
        p = mat[col][col]
        mat[col] = [v / p for v in mat[col]]
        for r in range(n):
            if r != col and mat[r][col] != 0:
                f = mat[r][col]
                mat[r] = [a - f * b for a, b in zip(mat[r], mat[col])]
    return [mat[r][n] for r in range(n)]


# ----------------------------------------------------------------------------
# Parameters

N = 8
M = N - 1                      # dimension of the horizontal space
R2 = Fr(N, 2 * (N + 1))        # Jung: squared radius n / (2n + 2)
R = Fr(2, 3)
T = Fr(81, 200)                # split height
A = Fr(59, 25)                 # weight of the coordinate vectors
B0 = (1 - 2 * R2) / (2 * R)    # depth of the rim where the two spheres meet
AUTHOR_BOUND = Fr(599677, 600000)
AUTHOR_MU = Fr(61, 1000)       # rational upper bound for the tolerance


# ----------------------------------------------------------------------------
# 1. Lens and reduction constants


def lens_checks():
    check("Jung radius for n=8 is 2/3", R * R == R2 == Fr(4, 9))
    # The regular 8-simplex with unit edges attains Jung's bound: vertices
    # e_i / sqrt(2) in R^9, squared circumradius |e_1 - c|^2 / 2.
    c = [Fr(1, 9)] * 9
    e1 = [Fr(1)] + [Fr(0)] * 8
    circ2 = Fr(1, 2) * sum((a - b) ** 2 for a, b in zip(e1, c))
    check("regular 8-simplex of unit edge has squared circumradius 4/9", circ2 == R2)
    check("rim of the lens is at height -1/12", B0 == Fr(1, 12) and (2 * R2 - 1) / (2 * R) == -B0)
    check("rim radius squared R^2 - b0^2 = 7/16", R2 - B0 ** 2 == Fr(7, 16))
    check("rim lies on both spheres", (R2 - B0 ** 2) + (B0 + R) ** 2 == 1)
    check("lowest point of the lens is at height R - 1 = -1/3", R - 1 == Fr(-1, 3))
    check("apex R e8 lies in L", R2 <= R2 and (R - R) ** 2 <= 1)
    check("split height is inside the lens: -1/12 < t < R", -B0 < T < R)
    check("part count 78 + 8 = 86", 2 * M + 2 ** (M - 1) + (M + 1) == 86)


# ----------------------------------------------------------------------------
# 2. Proposition 5.2 of Tolmachev at m = 7, a = 59/25


def configuration(m, a, with_half_cube=True):
    vecs = []
    for i in range(m):
        for s in (1, -1):
            v = [Fr(0)] * m
            v[i] = s * a
            vecs.append(tuple(v))
    if with_half_cube:
        for signs in itertools.product((1, -1), repeat=m):
            if math.prod(signs) == 1:
                vecs.append(tuple(Fr(s) for s in signs))
    return vecs


def in_normal_region(x, v, vecs):
    xv = dot(x, v)
    return all(xv >= dot(x, w) for w in vecs)


def eta_parts(m, a):
    ell = Fr(m - 3) / (a - 1)
    eta_a = (a - 2) ** 2 / (2 + (a - 2) ** 2)
    eta_h = max(Fr(0), (2 * ell - m + 2) / (ell ** 2 + m - 1))
    return ell, eta_a, eta_h, max(eta_a, eta_h)


def relaxed_vertices(k, q):
    """Vertices of {1 >= b_1 >= ... >= b_k >= 0, sum b - 2 b_k <= q}."""
    cons = [([1] + [0] * (k - 1), 1)]
    for i in range(k - 1):
        row = [0] * k
        row[i], row[i + 1] = -1, 1
        cons.append((row, 0))
    row = [0] * k
    row[k - 1] = -1
    cons.append((row, 0))
    cons.append(([1] * (k - 1) + [-1], q))
    verts = set()
    for sub in itertools.combinations(range(len(cons)), k):
        sol = solve([cons[j][0] for j in sub], [cons[j][1] for j in sub])
        if sol is not None and all(dot(r, sol) <= b for r, b in cons):
            verts.add(tuple(sol))
    return verts


def cos2_signed(x, y):
    """(sign of <x,y>, <x,y>^2 / (|x|^2 |y|^2)) in exact arithmetic."""
    p = dot(x, y)
    return (p > 0) - (p < 0), p * p / (dot(x, x) * dot(y, y))


def proposition_checks():
    m, a = M, A
    vecs = configuration(m, a)
    check("|V| = 2m + 2^(m-1) = 78 distinct vectors", len(vecs) == len(set(vecs)) == 78)
    ell, eta_a, eta_h, eta = eta_parts(m, a)
    k_axis, q = m - 1, a - 1
    k_pair, c = m - 2, a - 1
    check("hypotheses of Prop 5.2: m >= 6 and 2 <= a <= 5/2", m >= 6 and 2 <= a <= Fr(5, 2))
    check("Lemma 5.1 hypotheses: k = m-1 >= 5, 1 <= q = a-1 <= 3/2",
          k_axis >= 5 and 1 <= q <= Fr(3, 2))
    check("negative-pair hypotheses: k = m-2 >= 1, c = a-1 >= 1, 1 <= l < k",
          k_pair >= 1 and c >= 1 and 1 <= ell < k_pair, f"l = {ell}")
    check("eta_A = 81/1331", eta_a == Fr(81, 1331))
    check("eta_H = 255/4234", eta_h == Fr(255, 4234))
    check("eta = max = 81/1331", eta == Fr(81, 1331))

    # Region of a e_1, normalised to x_1 = 1: the relaxed polytope in the sorted
    # absolute values b of x_2..x_7 has max sum b^2 = 1 + (q-1)^2.
    verts = relaxed_vertices(k_axis, q)
    best = max(sum(b * b for b in v) for v in verts)
    check("vertex enumeration: max sum b^2 = 1 + (q-1)^2 = 706/625",
          best == 1 + (q - 1) ** 2 == Fr(706, 625), f"{len(verts)} vertices")
    gamma = 1 / (1 + best)
    check("cap lemma: 2*gamma - 1 = -eta_A", 2 * gamma - 1 == -eta_a, f"gamma = {gamma}")

    # Region of h: the two-variable bound g(b', d') of the negative-pair lemma.
    k = k_pair

    def g(bp, dp):
        return (k - bp - dp), (bp ** 2 + k + 1) * (dp ** 2 + k + 1)

    num, den = g(ell, ell)
    check("negative-pair corner value equals -eta_H",
          num < 0 and num * num / den == eta_h ** 2)
    # d g / d b' has the sign of -(k+1) - b'(k - d'), negative because d' <= l < k.
    grid = [1 + (ell - 1) * Fr(i, 12) for i in range(13)]
    ok = True
    for bp in grid:
        for dp in grid:
            if -(k + 1) - bp * (k - dp) >= 0:
                ok = False
            n_, d_ = g(bp, dp)
            # value >= corner value: n_/sqrt(d_) >= num/sqrt(den)
            if n_ < 0 and n_ * n_ * den > num * num * d_:
                ok = False
    check("negative-pair bound is decreasing and minimal at (l, l) on a 13x13 grid", ok)

    # Equality cases, checked for membership against all 78 vectors.
    ax = [Fr(1), Fr(1), a - 2] + [Fr(0)] * (m - 3)
    ay = [Fr(1), Fr(-1), -(a - 2)] + [Fr(0)] * (m - 3)
    e1 = vecs[0]
    s, c2 = cos2_signed(ax, ay)
    check("axis extremal pair lies in the region of a e_1",
          in_normal_region(ax, e1, vecs) and in_normal_region(ay, e1, vecs))
    check("axis extremal pair has cosine -81/1331", s < 0 and c2 == eta_a ** 2)
    hx = [Fr(-1), ell] + [Fr(1)] * (m - 2)
    hy = [ell, Fr(-1)] + [Fr(1)] * (m - 2)
    hvec = tuple(Fr(1) for _ in range(m))
    s, c2 = cos2_signed(hx, hy)
    check("half-cube extremal pair lies in the region of h",
          in_normal_region(hx, hvec, vecs) and in_normal_region(hy, hvec, vecs))
    check("half-cube extremal pair has cosine -255/4234", s < 0 and c2 == eta_h ** 2)
    zero = [Fr(0)] * m
    check("the axis x' = 0 lies in every lower cone",
          all(in_normal_region(zero, v, vecs) for v in vecs))
    return vecs


# ----------------------------------------------------------------------------
# 3. Regular simplex regions in R^7, modelled on the sum-zero hyperplane of Q^8


def simplex_checks():
    n8 = M + 1
    ones = [Fr(1, n8)] * n8
    verts = []
    for j in range(n8):
        v = [-o for o in ones]
        v[j] += 1
        verts.append(v)
    ok = all(dot(v, v) == Fr(7, 8) for v in verts)
    ok &= all(dot(verts[i], verts[j]) / dot(verts[i], verts[i]) == Fr(-1, 7)
              for i in range(n8) for j in range(n8) if i != j)
    ok &= all(sum(v[i] for v in verts) == 0 for i in range(n8))
    check("8 vectors e_j - 1/8 form a regular simplex centred at 0", ok)

    # KKT at a minimiser of <u,w> over unit u, w in the region of vertex 0:
    # supports A, B of the generator coefficients cover all 7 generators,
    # i = |A ∩ B|, a' = |A \ B| >= 1, b' = |B \ A| >= 1, and
    # kappa^2 = a' b' / ((1 + a')(1 + b')).
    values = {}
    for i in range(M + 1):
        for ap in range(1, M + 1):
            bp = M - i - ap
            if bp >= 1:
                values[(i, ap, bp)] = Fr(ap * bp, (1 + ap) * (1 + bp))
    top = max(values.values())
    check("KKT candidates: max kappa^2 = 3/5, at (i, a', b') = (0, 3, 4)",
          top == Fr(3, 5) and {key for key, v in values.items() if v == top} == {(0, 3, 4), (0, 4, 3)})

    gens = [[-x for x in verts[j]] for j in range(1, n8)]
    u = [sum(col) for col in zip(*gens[0:3])]
    w = [sum(col) for col in zip(*gens[3:7])]
    in0 = all(u[0] >= u[j] for j in range(n8)) and all(w[0] >= w[j] for j in range(n8))
    s, c2 = cos2_signed(u, w)
    check("simplex extremal pair lies in region 0 and has cosine -sqrt(3/5)",
          in0 and sum(u) == 0 == sum(w) and s < 0 and c2 == Fr(3, 5))
    control("naive simplex bound -1/7 is violated by an actual pair",
            s < 0 and c2 > Fr(1, 49))
    return u, w


# ----------------------------------------------------------------------------
# 4. Diameter bounds


def tangent_bound(t, mu):
    """Rational bound for pairs of a lower piece with heights of opposite sign.

    For x = (xi u, alpha), y = (zeta v, -b) with 0 < alpha <= t, 0 < b:
      |x-y|^2 <= |x|^2 + |y|^2 + 2 alpha b + 2 mu xi zeta,
      xi <= 5/6 - (3/4) alpha  (tangent of slope -3/4 to the circle of radius 2/3),
      zeta <= 2/3.
    """
    def g(alpha, b):
        return 2 * R2 + 2 * alpha * b + 2 * mu * R * (Fr(5, 6) - Fr(3, 4) * alpha)
    corners = [g(al, b) for al in (Fr(0), t) for b in (Fr(0), B0)]
    return max(corners), corners


def sharp_lower_lt(t, mu, bound):
    """F(t, b0) = 2R^2 + 2 t b0 + 2 mu sqrt(R^2-t^2) sqrt(R^2-b0^2) < bound."""
    rest = bound - 2 * R2 - 2 * t * B0
    return sqrt_lt(4 * mu * mu * (R2 - t * t) * (R2 - B0 * B0), rest)


def sharp_lower_gt(t, mu, bound):
    rest = bound - 2 * R2 - 2 * t * B0
    return sqrt_gt(4 * mu * mu * (R2 - t * t) * (R2 - B0 * B0), rest)


def upper_lt(t, bound, c2=Fr(3, 5)):
    """2 (R^2 - t^2)(1 + sqrt(c2)) < bound."""
    return sqrt_lt(c2, bound / (2 * (R2 - t * t)) - 1)


def upper_gt(t, bound, c2=Fr(3, 5)):
    return sqrt_gt(c2, bound / (2 * (R2 - t * t)) - 1)


def sharp_lower_float(t, mu):
    t, mu = float(t), float(mu)
    r2, b0 = float(R2), float(B0)
    return 2 * r2 + 2 * t * b0 + 2 * mu * math.sqrt(r2 - t * t) * math.sqrt(r2 - b0 * b0)


def upper_float(t):
    t = float(t)
    return 2 * (float(R2) - t * t) * (1 + math.sqrt(0.6))


def diameter_checks():
    mu = Fr(81, 1331)
    # Pairs with heights of the same sign.
    same = 2 * R2 * (1 + mu)
    check("same-sign lower pairs: 2R^2(1+mu) < 1", same < 1, f"{float(same):.6f}")

    # Tangent line: (4/5) xi + (3/5) alpha <= |(xi, alpha)| <= 2/3.
    check("tangent line (4/5, 3/5) is a unit normal and touches the circle at (8/15, 2/5)",
          Fr(4, 5) ** 2 + Fr(3, 5) ** 2 == 1 and Fr(5, 4) * R == Fr(5, 6)
          and Fr(8, 15) == Fr(5, 6) - Fr(3, 4) * Fr(2, 5) and Fr(8, 15) ** 2 + Fr(2, 5) ** 2 == R2)
    check("tangent value stays positive on [0, t]", Fr(5, 6) - Fr(3, 4) * T > 0)
    g_max, corners = tangent_bound(T, mu)
    check("bilinear tangent bound peaks at the corner (t, b0)", g_max == corners[-1])
    check("tangent bound with mu = 81/1331 is below 1", g_max < 1, f"{float(g_max):.6f}")
    # Deep regime b >= b0: 1 - 2(R - alpha) b + ..., decreasing in b, equal to
    # the shallow bound at b = b0 because 1 - 2 R b0 = 2 R^2.
    check("deep regime matches shallow bound at b0: 1 - 2 R b0 = 2R^2", 1 - 2 * R * B0 == 2 * R2)
    check("deep regime decreases in b: R - t > 0", R - T > 0)
    check("author's tolerance 61/1000 dominates 81/1331", mu <= AUTHOR_MU)
    g_auth, _ = tangent_bound(T, AUTHOR_MU)
    check("tangent bound with mu = 61/1000 equals 599677/600000", g_auth == AUTHOR_BOUND)
    check("599677/600000 < 1", AUTHOR_BOUND < 1)

    # Sharp bound: maximum of F(alpha, b) on [0,t] x [0,b0].
    check("no interior critical point: mu^2 != 1", mu * mu != 1)
    check("F_b(t, b) > 0 on [0, b0]: t^2 (R^2-b0^2) > mu^2 b0^2 (R^2-t^2)",
          T * T * (R2 - B0 * B0) > mu * mu * B0 * B0 * (R2 - T * T))
    check("F_alpha(alpha, b0) > 0 on [0, t]: b0^2 (R^2-t^2) > mu^2 t^2 (R^2-b0^2)",
          B0 * B0 * (R2 - T * T) > mu * mu * T * T * (R2 - B0 * B0))
    check("sides alpha = 0 and b = 0 stay below 2R^2(1+mu) < F(t, b0)",
          sharp_lower_gt(T, mu, same))
    check("sharp lower bound F(t, b0) < 1", sharp_lower_lt(T, mu, Fr(1)),
          f"{sharp_lower_float(T, mu):.6f}")
    check("sharp lower bound F(t, b0) < 599677/600000", sharp_lower_lt(T, mu, AUTHOR_BOUND))

    # Upper pieces.
    check("upper bound 2(R^2-t^2)(1+sqrt(3/5)) < 1", upper_lt(T, Fr(1)), f"{upper_float(T):.6f}")
    check("upper bound < 599677/600000", upper_lt(T, AUTHOR_BOUND))
    check("upper bound with rational sqrt(3/5) <= 7746/10000 is below 1",
          Fr(7746, 10000) ** 2 >= Fr(3, 5) and 2 * (R2 - T * T) * (1 + Fr(7746, 10000)) < 1)

    # Window of admissible split heights for this construction.
    lo = math.sqrt(float(R2) - 1 / (2 * (1 + math.sqrt(0.6))))
    hi = lo
    while sharp_lower_float(hi + 1e-6, mu) < 1:
        hi += 1e-6
    check("t lies in the admissible window (upper < 1 and lower < 1)",
          lo < float(T) < hi, f"window ≈ ({lo:.5f}, {hi:.5f})")
    # Largest tolerance mu for which some split height works.
    mu_star = (1 / 9 - lo / 6) / (math.sqrt(7) / 2 * math.sqrt(float(R2) - lo * lo))
    s8 = math.sqrt(7 / 16)
    mu_hat = (1 - s8) / (9 * s8)
    return {"same": float(same), "tangent": float(g_max), "author": float(g_auth),
            "sharp": sharp_lower_float(T, mu), "upper": upper_float(T),
            "window": (lo, hi), "mu_star": mu_star, "mu_hat_8": mu_hat}


# ----------------------------------------------------------------------------
# 5. Floating-point model of the partition and searches for counterexamples
#
# A lower piece is {(xi u, alpha) : u in C, (xi, alpha) in D} with C a cone of
# directions in R^7 and D a convex region of the meridian half-plane, and an
# upper piece has the same form.  So
#   sup |x - y|^2 = max over p, q in D of xi^2 + zeta^2 + 2 kappa xi zeta + (alpha - beta)^2,
# with kappa = -min cos over C.  The searches estimate kappa by alternating
# best responses (exact projections onto C) and maximise the convex meridian
# function over pairs of boundary points of D.  Every reported value comes from
# an explicit pair of points of R^8 that is checked for membership.

RF, R2F = 2.0 / 3.0, 4.0 / 9.0


def fdot(x, y):
    return sum(map(operator.mul, x, y))


def norm(x):
    return math.sqrt(fdot(x, x))


def unit(x):
    n = norm(x)
    return [v / n for v in x]


def cos_of(x, y):
    return fdot(x, y) / (norm(x) * norm(y))


def sq_dist(x, y):
    return sum((a - b) ** 2 for a, b in zip(x, y))


def max_over_v(x, a):
    """max_{w in V} <x, w> in closed form."""
    absx = [abs(v) for v in x]
    s = sum(absx)
    odd = sum(1 for v in x if v < 0) % 2
    half = s - 2 * min(absx) if odd else s
    return max(a * max(absx), half)


def helmert():
    """Orthonormal rows spanning the sum-zero hyperplane of R^8."""
    rows = []
    for k in range(1, M + 1):
        s = math.sqrt(k * (k + 1))
        rows.append([1 / s] * k + [-k / s] + [0.0] * (M - k))
    return rows


HEL = helmert()
SIMPLEX = [[HEL[k][j] for k in range(M)] for j in range(M + 1)]   # regular simplex in R^7


class Cone:
    """Polyhedral cone {x : <n, x> <= 0 for every normal n}; `center` is interior."""

    def __init__(self, normals, center):
        self.normals = [list(map(float, n)) for n in normals if any(n)]
        self.nn = [fdot(n, n) for n in self.normals]
        self.center = unit(list(map(float, center)))

    def member(self, x):
        return all(fdot(n, x) <= 0.0 for n in self.normals)

    def project(self, z, sweeps=400, tol=1e-14):
        """Hildreth's dual coordinate ascent for the nearest point of the cone."""
        x = list(z)
        lam = [0.0] * len(self.normals)
        for _ in range(sweeps):
            change = 0.0
            for i, n in enumerate(self.normals):
                delta = max(-lam[i], fdot(n, x) / self.nn[i])
                if delta:
                    lam[i] += delta
                    x = [a - delta * b for a, b in zip(x, n)]
                    change = max(change, abs(delta))
            if change < tol:
                break
        return x

    def nudge(self, x):
        """Move a unit vector into the closed cone along the interior direction."""
        eps = 1e-13
        while not self.member(x):
            x = unit([a + eps * c for a, c in zip(x, self.center)])
            eps *= 4
        return x

    def boundary_sample(self, rng):
        while True:
            p = self.project([rng.gauss(0, 1) for _ in range(len(self.center))])
            if norm(p) > 1e-9:
                return self.nudge(unit(p))


def normal_region_cone(vecs, idx):
    v = vecs[idx]
    return Cone([[float(w_i - v_i) for w_i, v_i in zip(w, v)] for w in vecs], v)


def simplex_cone(j):
    s = SIMPLEX[j]
    return Cone([[a - b for a, b in zip(SIMPLEX[k], s)] for k in range(M + 1)], s)


def cone_min_cos(cone, rng, restarts=16, rounds=30):
    """Smallest cosine found by alternating best responses y = P(-x), x = P(-y)."""
    best = (2.0, None, None)
    for _ in range(restarts):
        x = cone.boundary_sample(rng)
        y = cone.boundary_sample(rng)
        cur = cos_of(x, y)
        if cur < best[0]:
            best = (cur, x, y)
        for _ in range(rounds):
            py = cone.project([-v for v in x])
            if norm(py) < 1e-12:
                break
            y = cone.nudge(unit(py))
            px = cone.project([-v for v in y])
            if norm(px) < 1e-12:
                break
            x = cone.nudge(unit(px))
            c = cos_of(x, y)
            if c < best[0]:
                best = (c, x, y)
            if c > cur - 1e-14:
                break
            cur = c
    return best


def golden_max(f, lo, hi, iters=48):
    g = (math.sqrt(5) - 1) / 2
    c, d = hi - g * (hi - lo), lo + g * (hi - lo)
    fc, fd = f(c), f(d)
    for _ in range(iters):
        if fc > fd:
            hi, d, fd = d, c, fc
            c = hi - g * (hi - lo)
            fc = f(c)
        else:
            lo, c, fc = c, d, fd
            d = lo + g * (hi - lo)
            fd = f(d)
    return (c, fc) if fc > fd else (d, fd)


def meridian_region(lower, t, ball_only=False):
    """Membership in the meridian section D and an interior point of it."""
    if lower:
        def inside(xi, al):
            return (xi >= 0 and xi * xi + al * al <= R2F and al <= t
                    and (ball_only or xi * xi + (al - RF) ** 2 <= 1.0))
        return inside, (0.2, 0.0)

    def inside(xi, al):
        return xi >= 0 and xi * xi + al * al <= R2F and al >= t and xi * xi + (al - RF) ** 2 <= 1.0
    return inside, (0.1, (t + RF) / 2)


def meridian_max(inside, interior, kappa, count=900):
    """Maximise xi^2 + zeta^2 + 2 kappa xi zeta + (alpha - beta)^2 over pairs of D."""
    def boundary(theta):
        dx, dy = math.cos(theta), math.sin(theta)
        lo, hi = 0.0, 3.0
        for _ in range(64):
            mid = (lo + hi) / 2
            if inside(interior[0] + mid * dx, interior[1] + mid * dy):
                lo = mid
            else:
                hi = mid
        return (interior[0] + lo * dx, interior[1] + lo * dy)

    def phi(p, q):
        return p[0] ** 2 + q[0] ** 2 + 2 * kappa * p[0] * q[0] + (p[1] - q[1]) ** 2

    thetas = [2 * math.pi * k / count for k in range(count)]
    pts = [boundary(th) for th in thetas]
    best = (-1.0, 0, 0)
    for i, p in enumerate(pts):
        for j in range(i, count):
            v = phi(p, pts[j])
            if v > best[0]:
                best = (v, i, j)
    val, ti, tj = best[0], thetas[best[1]], thetas[best[2]]
    step = 2 * math.pi / count
    for _ in range(4):
        ti, _ = golden_max(lambda th: phi(boundary(th), boundary(tj)), ti - 2 * step, ti + 2 * step)
        tj, v = golden_max(lambda th: phi(boundary(ti), boundary(th)), tj - 2 * step, tj + 2 * step)
        val = max(val, v)
    p, q = boundary(ti), boundary(tj)
    return phi(p, q), p, q


def witness(cone, u, v, p, q, lower, t, interior, ball_only=False):
    """Explicit points x = (xi u, alpha), y = (zeta v, beta) of one piece.

    Extremal points sit where several constraints are tight, so rounding can put
    them a few ulps outside.  Each point is pulled towards an interior point of
    the piece until the membership test accepts it; the pull is reported.
    """
    def in_piece(z):
        r = fdot(z, z)
        lens = r <= R2F and (ball_only or r - 2 * RF * z[M] + R2F <= 1.0)
        height = z[M] <= t if lower else z[M] >= t
        return lens and height and cone.member(z[:M])

    centre = [interior[0] * c for c in cone.center] + [interior[1]]
    pulled = 0.0
    pts = []
    for z in ([p[0] * c for c in u] + [p[1]], [q[0] * c for c in v] + [q[1]]):
        eps = 0.0
        while not in_piece(z) and eps < 1e-6:
            eps = max(2 * eps, 1e-15)
            z = [a + eps * (c - a) for a, c in zip(z, centre)]
        pulled = max(pulled, eps)
        pts.append(z)
    return sq_dist(*pts), all(in_piece(z) for z in pts), pulled


def piece_search(cone, kappa_pair, lower, t, ball_only=False):
    kappa = -cos_of(*kappa_pair)
    inside, interior = meridian_region(lower, float(t), ball_only)
    _, p, q = meridian_max(inside, interior, kappa)
    return witness(cone, kappa_pair[0], kappa_pair[1], p, q, lower, float(t), interior, ball_only)


def piece_of(x, t, a):
    """Label of the piece that contains x under the partition (ties to the first label)."""
    xp = x[:M]
    if x[M] <= t:
        vals = [a * v for v in xp] + [-a * v for v in xp]
        i = max(range(2 * M), key=lambda k: vals[k])
        if vals[i] >= max_over_v(xp, a):
            return ("low-axis", i)
        signs = [1 if v >= 0 else -1 for v in xp]
        if math.prod(signs) != 1:
            k = min(range(M), key=lambda k: abs(xp[k]))
            signs[k] = -signs[k]
        return ("low-half", tuple(signs))
    sc = [fdot(s, xp) for s in SIMPLEX]
    return ("high", max(range(M + 1), key=lambda j: sc[j]))


def numeric_checks(vecs, rng, sharp):
    a = float(A)
    vecs_f = [[float(c) for c in w] for w in vecs]
    worst = 0.0
    for _ in range(3000):
        x = [rng.gauss(0, 1) for _ in range(M)]
        worst = max(worst, abs(max_over_v(x, a) - max(fdot(x, w) for w in vecs_f)))
    check("closed-form max over V matches brute force on 3000 random vectors", worst < 1e-12)

    axis = normal_region_cone(vecs, 0)
    half = normal_region_cone(vecs, 2 * M)          # the vector h = (1, ..., 1)
    simp = simplex_cone(0)
    check("cone models: a e_1 and h are the regions searched",
          vecs[0][0] == A and all(c == 1 for c in vecs[2 * M]))

    # Relaxation step behind Lemma 5.1, on points of the faces of the region of a e_1.
    ok = True
    for _ in range(2000):
        x = axis.boundary_sample(rng)
        x = [v / x[0] for v in x]
        b = sorted((abs(v) for v in x[1:]), reverse=True)
        ok &= b[0] <= 1 + 1e-9 and sum(b) - 2 * b[-1] <= a - 1 + 1e-9
    check("relaxation of Lemma 5.1 holds on 2000 boundary points of the region of a e_1", ok)

    res = {}
    for name, cone, exact in (("axis", axis, -81 / 1331), ("half", half, -255 / 4234),
                              ("simplex", simp, -math.sqrt(0.6))):
        c, u, v = cone_min_cos(cone, rng)
        res[name] = (c, u, v)
        check(f"search: smallest cosine in the {name} region is >= its exact value",
              c >= exact - 1e-9, f"found {c:.9f}, exact {exact:.9f}")

    # Meridian maximisation with exact tolerances reproduces the analytic sup.
    for name, kappa, bound, lower in (("axis", 81 / 1331, sharp["sharp"], True),
                                      ("half", 255 / 4234, sharp_lower_float(T, Fr(255, 4234)), True),
                                      ("simplex", math.sqrt(0.6), sharp["upper"], False)):
        inside, interior = meridian_region(lower, float(T))
        val, p, q = meridian_max(inside, interior, kappa)
        check(f"meridian search with exact kappa ({name}) equals the analytic sup",
              abs(val - bound) < 1e-9, f"search {val:.10f}, analytic {bound:.10f}, p={p[0]:.4f},{p[1]:.4f} q={q[0]:.4f},{q[1]:.4f}")

    for name, cone, lower in (("axis", axis, True), ("half", half, True), ("simplex", simp, False)):
        d2, inside_ok, pulled = piece_search(cone, res[name][1:], lower, T)
        check(f"search: widest explicit pair in a {'lower' if lower else 'upper'} {name} piece is below 1",
              inside_ok and d2 < 1, f"|x-y|^2 = {d2:.9f} (pull {pulled:.0e})")
        res[name + "_diam"] = d2

    # End-to-end: random points of L, assigned by the partition map.
    pts = []
    while len(pts) < 4000:
        x = [rng.uniform(-RF, RF) for _ in range(M)] + [rng.uniform(-1 / 3, RF)]
        r = fdot(x, x)
        if r <= R2F and r - 2 * RF * x[M] + R2F <= 1.0:
            pts.append(x)
    groups = {}
    for x in pts:
        groups.setdefault(piece_of(x, float(T), a), []).append(x)
    worst = max(sq_dist(p, q) for g in groups.values() for p, q in itertools.combinations(g, 2))
    check("random cloud of 4000 points: every piece has squared diameter < 1", worst < 1,
          f"{len(groups)} pieces used, max {worst:.4f}")
    return res


# ----------------------------------------------------------------------------
# 6. Negative controls


def negative_controls(rng, res):
    mu = Fr(81, 1331)
    # Split too low: the upper pieces break, by an attained pair.
    control("t = 2/5: upper pieces exceed diameter 1 (exact)", upper_gt(Fr(2, 5), Fr(1)))
    # Split too high: the lower pieces break, by an attained pair.
    control("t = 11/25: lower pieces exceed diameter 1 (exact)", sharp_lower_gt(Fr(11, 25), mu, Fr(1)))
    # Wrong weight a: the tolerance grows and the lower pieces break.
    for a_bad in (Fr(12, 5), Fr(11, 5)):
        eta = eta_parts(M, a_bad)[3]
        control(f"a = {a_bad}: eta = {eta} breaks the lower pieces (exact)",
                eta > mu and sharp_lower_gt(T, eta, Fr(1)))
    # Tolmachev's own lens criterion D(8; p, q) > 0 fails for mu = 81/1331, so the
    # claim does not follow from his lens proposition with 1 + 78 parts.
    p, q = 81, 1331
    d8 = 2 * 8 * q * q - 7 * (q + 9 * p) ** 2
    control("mu = 81/1331 fails Tolmachev's lens criterion D(8;81,1331) > 0", d8 <= 0, f"D = {d8}")
    # Without the second ball the lower part reaches down to -2/3.
    far = (R2 - T * T) + (T + R) ** 2
    control("lens without B(R e8, 1): lower pieces exceed diameter 1 (exact)", far > 1)
    # Configuration without the half-cube: the region of a e_1 is far too wide.
    vecs_axis = configuration(M, A, with_half_cube=False)
    x = [Fr(1)] * M
    y = [Fr(1)] + [Fr(-1)] * (M - 1)
    s, c2 = cos2_signed(x, y)
    control("V without H_7: region of a e_1 has an inner product below -81/1331 (exact)",
            in_normal_region(x, vecs_axis[0], vecs_axis) and in_normal_region(y, vecs_axis[0], vecs_axis)
            and s < 0 and c2 > mu * mu)
    # A line of slope -1 through (5/6, 0) is not a supporting line of the disk.
    al = Fr(1, 2)
    control("slope -1 line through (5/6, 0) is cut by the disk (exact)", R2 - al * al > (Fr(5, 6) - al) ** 2)

    # The searches find explicit counterexamples for the same broken variants.
    bad_axis = normal_region_cone(configuration(M, Fr(12, 5)), 0)
    c_bad = cone_min_cos(bad_axis, rng)
    control("search: a = 12/5 region of a e_1 has cosine below -81/1331",
            c_bad[0] < -81 / 1331, f"found {c_bad[0]:.6f}")
    c_noh = cone_min_cos(normal_region_cone(vecs_axis, 0), rng)
    control("search: V without H_7 has cosine below -81/1331",
            c_noh[0] < -81 / 1331, f"found {c_noh[0]:.6f}")
    simp, axis = simplex_cone(0), normal_region_cone(configuration(M, A), 0)
    cases = (("t = 2/5 upper piece", simp, res["simplex"][1:], False, Fr(2, 5), False),
             ("t = 11/25 lower axis piece", axis, res["axis"][1:], True, Fr(11, 25), False),
             ("a = 12/5 lower axis piece", bad_axis, c_bad[1:], True, T, False),
             ("lens without B(R e8,1), lower axis piece", axis, res["axis"][1:], True, T, True))
    for name, cone, pair, lower, t, ball_only in cases:
        d2, ok, pulled = piece_search(cone, pair, lower, t, ball_only)
        control(f"search: {name} has an explicit pair at distance > 1", ok and d2 > 1,
                f"|x-y|^2 = {d2:.6f} (pull {pulled:.0e})")


# ----------------------------------------------------------------------------


def main():
    rng = random.Random(20261203)
    lens_checks()
    vecs = proposition_checks()
    simplex_checks()
    sharp = diameter_checks()
    res = numeric_checks(vecs, rng, sharp)
    negative_controls(rng, res)

    width = max(len(r[1]) for r in RESULTS)
    failed = 0
    for kind, name, ok, detail in RESULTS:
        tag = ("PASS" if ok else "FAIL") if kind == "check" else ("CAUGHT" if ok else "MISSED")
        failed += not ok
        print(f"[{tag:6}] {name:<{width}}  {detail}")
    print()
    print(f"same-sign lower bound 2R^2(1+mu)              = {sharp['same']:.6f}")
    print(f"tangent bound (mu = 81/1331)                  = {sharp['tangent']:.6f}")
    print(f"tangent bound (mu = 61/1000)                  = {sharp['author']:.6f}  (599677/600000)")
    print(f"sharp lower bound F(t, b0), attained          = {sharp['sharp']:.6f}")
    print(f"upper bound 2(R^2-t^2)(1+sqrt(3/5)), attained = {sharp['upper']:.6f}")
    print(f"admissible split heights                      ≈ ({sharp['window'][0]:.5f}, {sharp['window'][1]:.5f})")
    print(f"largest tolerance for this scheme mu*         ≈ {sharp['mu_star']:.5f}"
          f"  (Tolmachev's mu_hat_8 ≈ {sharp['mu_hat_8']:.5f})")
    checks = sum(1 for r in RESULTS if r[0] == "check")
    controls = len(RESULTS) - checks
    print(f"\n{checks} checks, {controls} negative controls, {failed} failures")
    print("VERDICT:", "ACCEPT" if failed == 0 else "REJECT")
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
