"""Checks for the examples in "The sharp constant for set-valued quasi-contractions in metric and
strong b-metric spaces".

Notation as in the paper: D_m is the dihedral group of order 2m, with rotations rho_i and
reflections sigma_i; an element is stored as (i, 0) for rho_i and (i, 1) for sigma_i. The distance is
d(x, y) = l(x^{-1} y) and F(x) = xA.

1. Tables 2 and 3 are recomputed from the group multiplication. Every entry is a minimum or a maximum
   of lengths, so it is computed on the position of each length in the ordered list of values; this is
   exact and does not depend on h (the argument of Propositions 5.3 and 5.6).
2. Example 5.4 at h = 1, exactly in Q(3^(1/3)): the length table equals the shortest-path length in
   the Cayley graph with weights 1 (rho_1, rho_6), 3^(1/3) (sigma_0), 3^(2/3) (sigma_1), capped at 3;
   the triangle inequality and the quasi-contraction condition with constant 3^(-1/3) hold on all
   triples and pairs.
3. Both examples on a grid of h, with 60-digit decimals: the strong triangle inequality with
   coefficient h on all triples, the coefficient h is needed, the residual is 1, and the
   quasi-contraction condition with constant 1/R holds on all ordered pairs.
4. L_j = 1 + (j - 1) h <= R(h)^j for j < 200 on several h.

Run: python verify.py   (standard library only; mpshim.py must sit next to this file)
"""
from fractions import Fraction as Q
from itertools import product
import os, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpshim as mp


def mul(x, y, m):
    return ((x[0] + (-1 if x[1] else 1) * y[0]) % m, x[1] ^ y[1])


def inv(g, m):
    return ((-g[0]) % m, 0) if g[1] == 0 else g


def name(g):
    return ("rho" if g[1] == 0 else "sigma") + str(g[0])


def elements(m):
    return [(i, 0) for i in range(m)] + [(i, 1) for i in range(m)]


# ---------------- the two examples, lengths given by position in the list of values ----------------
# Example 5.2 (eight points): values 0 < 1 < R < R^2, R = (1+h)^(1/2)
EIGHT_VALUES = ["0", "1", "R", "R^2"]
EIGHT_LEN = {(0, 0): 0, (1, 0): 1, (3, 0): 1, (0, 1): 2}          # all other elements: R^2
EIGHT_A = [(0, 1), (1, 0), (2, 1), (3, 1)]
EIGHT_TABLE = {  # g: (l(g), delta(g), H(A, gA), M(e, g)), as printed in Table 2
    "rho0": ("0", "1", "0", "1"), "rho1": ("1", "0", "1", "R"), "rho2": ("R^2", "1", "R", "R^2"),
    "rho3": ("1", "R", "1", "R"), "sigma0": ("R", "0", "1", "R"), "sigma1": ("R^2", "1", "R", "R^2"),
    "sigma2": ("R^2", "0", "R", "R^2"), "sigma3": ("R^2", "0", "R", "R^2")}

# Example 5.4 (fourteen points): values 0 < 1 < R <= L2 <= R^2 <= U <= L3 (Lemma 5.5), R = (1+2h)^(1/3)
FOURTEEN_VALUES = ["0", "1", "R", "L_2", "R^2", "U", "L_3"]
FOURTEEN_LEN = {(0, 0): 0, (1, 0): 1, (6, 0): 1, (0, 1): 2, (2, 0): 3, (5, 0): 3, (1, 1): 4, (6, 1): 5}  # others: L_3
FOURTEEN_A = [(1, 0), (2, 0), (0, 1), (4, 1), (6, 1)]
FOURTEEN_TABLE = {  # as printed in Table 3 (R^3 = L_3 is written L_3 here)
    "rho0": ("0", "1", "0", "1"), "rho1": ("1", "0", "1", "R"), "rho2": ("L_2", "0", "R", "R^2"),
    "rho3": ("L_3", "1", "R^2", "L_3"), "rho4": ("L_3", "R", "R^2", "L_3"), "rho5": ("L_2", "R^2", "R", "R^2"),
    "rho6": ("1", "R", "1", "R"), "sigma0": ("R", "0", "1", "R"), "sigma1": ("R^2", "1", "R", "R^2"),
    "sigma2": ("L_3", "R", "R^2", "L_3"), "sigma3": ("L_3", "1", "R", "L_3"), "sigma4": ("L_3", "0", "R^2", "L_3"),
    "sigma5": ("L_3", "1", "R^2", "L_3"), "sigma6": ("U", "0", "R", "U")}


def length_positions(m, lens, top):
    return {g: lens.get(g, top) for g in elements(m)}


def row(m, ell, A, g):
    """(l(g), delta(g), H(A, gA), M(e, g)) as positions; min and max of positions = min and max of values."""
    d = lambda x, y: ell[mul(inv(x, m), y, m)]
    dset = lambda x, Y: min(d(x, y) for y in Y)
    e = (0, 0)
    gA = [mul(g, a, m) for a in A]
    H = max(max(dset(a, gA) for a in A), max(dset(b, A) for b in gA))
    M = max(ell[g], dset(e, A), dset(g, gA), dset(e, gA), dset(g, A))
    return ell[g], dset(g, A), H, M


def check_table(m, lens, A, values, table, label):
    ell = length_positions(m, lens, len(values) - 1)
    for g in elements(m):
        assert ell[g] == ell[inv(g, m)], label + ": length not symmetric at " + name(g)
        got = tuple(values[v] for v in row(m, ell, A, g))
        assert got == table[name(g)], "%s: row %s is %s, the paper prints %s" % (label, name(g), got, table[name(g)])
    print("%s: all %d rows agree with the printed table" % (label, 2 * m))


check_table(4, EIGHT_LEN, EIGHT_A, EIGHT_VALUES, EIGHT_TABLE, "Table 2 (eight points)")
check_table(7, FOURTEEN_LEN, FOURTEEN_A, FOURTEEN_VALUES, FOURTEEN_TABLE, "Table 3 (fourteen points)")


# ---------------- exact field Q(s), s^3 = 3 ----------------
class K:
    __slots__ = ("a", "b", "c")

    def __init__(self, a=0, b=0, c=0):
        self.a, self.b, self.c = Q(a), Q(b), Q(c)

    def __add__(self, o): return K(self.a + o.a, self.b + o.b, self.c + o.c)
    def __sub__(self, o): return K(self.a - o.a, self.b - o.b, self.c - o.c)

    def __mul__(self, o):
        return K(self.a * o.a + 3 * (self.b * o.c + self.c * o.b),
                 self.a * o.b + self.b * o.a + 3 * self.c * o.c,
                 self.a * o.c + self.c * o.a + self.b * o.b)

    def sign(self):
        """Exact sign: s is irrational, so a nonzero element has a definite sign; bisect until it shows."""
        if self.a == 0 and self.b == 0 and self.c == 0:
            return 0
        lo, hi = Q(1442, 1000), Q(1443, 1000)
        assert lo ** 3 < 3 < hi ** 3
        while True:
            vals = [self.a + self.b * x + self.c * x * x for x in (lo, hi)]
            slack = abs(self.c) * (hi - lo) * (hi + lo) + abs(self.b) * (hi - lo)
            if min(vals) - slack > 0: return 1
            if max(vals) + slack < 0: return -1
            mid = (lo + hi) / 2
            if mid ** 3 < 3: lo = mid
            else: hi = mid

    def __lt__(self, o): return (self - o).sign() < 0
    def __le__(self, o): return (self - o).sign() <= 0
    def __eq__(self, o): return (self - o).sign() == 0
    def __hash__(self): return hash((self.a, self.b, self.c))


def kmin(xs):
    out = None
    for x in xs:
        if out is None or x < out: out = x
    return out


def kmax(xs):
    out = None
    for x in xs:
        if out is None or out < x: out = x
    return out


def check_pairs(G, d, A, m, ok_ratio, ok_triangle, lt, mn, mx, label):
    fib = {x: [mul(x, a, m) for a in A] for x in G}
    assert all(x not in fib[x] for x in G), label + ": a fixed point"
    bad = [(x, y, z) for x in G for y in G for z in G if not ok_triangle(d[x, z], d[x, y], d[y, z])]
    assert not bad, label + ": triangle inequality fails at %s" % (bad[:3],)
    ds = {(x, y): mn(d[x, z] for z in fib[y]) for x in G for y in G}
    eq = 0
    for x, y in product(G, repeat=2):
        e1 = mx(ds[z, y] for z in fib[x]); e2 = mx(ds[z, x] for z in fib[y])
        H = e2 if lt(e1, e2) else e1
        M = mx([d[x, y], ds[x, x], ds[y, y], ds[x, y], ds[y, x]])
        ok, is_eq = ok_ratio(H, M)
        assert ok, label + ": quasi-contraction condition fails at %s, %s" % (name(x), name(y))
        eq += is_eq
    print("%s: %d ordered pairs satisfy the condition, %d with equality; residual checked" % (label, len(G) ** 2, eq))
    return ds


one, s, s2, three = K(1), K(0, 1), K(0, 0, 1), K(3)
G7 = elements(7)
dist = {(x, y): (K(0) if x == y else three) for x in G7 for y in G7}
for x in G7:
    for g, w in [((1, 0), one), ((6, 0), one), ((0, 1), s), ((1, 1), s2)]:
        y = mul(x, g, 7)
        if w < dist[x, y]: dist[x, y] = w
        if w < dist[y, x]: dist[y, x] = w
for z in G7:
    for x in G7:
        for y in G7:
            if dist[x, z] + dist[z, y] < dist[x, y]: dist[x, y] = dist[x, z] + dist[z, y]
exact_values = [K(0), one, s, K(2), s2, K(1, 1), three]          # the values (16) at h = 1
for g in G7:
    pos = FOURTEEN_LEN.get(g, 6)
    assert dist[(0, 0), g] == exact_values[pos], "Example 5.4 at h = 1: length of %s is not the shortest-path length" % name(g)
print("Example 5.4 at h = 1: the length table is the capped shortest-path metric of the weighted Cayley graph")
ds = check_pairs(G7, dist, FOURTEEN_A, 7, lambda H, M: ((s * H) <= M, (s * H) == M),
                 lambda xz, xy, yz: xz <= xy + yz, lambda a, b: a < b, kmin, kmax,
                 "Example 5.4 at h = 1, exact, constant 3^(-1/3)")
assert all(ds[x, x] == one for x in G7)

# ---------------- both examples on a grid of h ----------------
TOL = mp.mpf("1e-40")
phi = (1 + mp.sqrt(5)) / 2


def numeric(h, which):
    h = mp.mpf(h)
    if which == 14:
        m, A, lens = 7, FOURTEEN_A, FOURTEEN_LEN
        R = mp.cbrt(1 + 2 * h)
        vals = [mp.mpf(0), mp.mpf(1), R, 1 + h, R * R, R + h, 1 + 2 * h]
    else:
        m, A, lens = 4, EIGHT_A, EIGHT_LEN
        R = mp.sqrt(1 + h)
        vals = [mp.mpf(0), mp.mpf(1), R, R * R]
    G = elements(m)
    ell = {g: vals[lens.get(g, len(vals) - 1)] for g in G}
    d = {(x, y): ell[mul(inv(x, m), y, m)] for x in G for y in G}
    label = "Example %s, h = %s, constant 1/%s" % ("5.4" if which == 14 else "5.2", mp.nstr(h, 6), mp.nstr(R, 8))
    ds = check_pairs(G, d, A, m, lambda H, M: (H <= M / R + TOL, abs(H - M / R) < mp.mpf("1e-30")),
                     lambda xz, xy, yz: xz <= xy + h * yz + TOL, lambda a, b: a < b - TOL, min, max, label)
    assert all(abs(ds[x, x] - 1) < TOL for x in G)
    hp = h - mp.mpf("1e-6")
    assert any(d[x, z] > d[x, y] + hp * d[y, z] + TOL for x in G for y in G for z in G), label + ": h is not needed"


for i in range(41):
    numeric(1 + (phi - 1) * mp.mpf(i) / 40, 14)
for h in [1, mp.mpf("1.3"), phi, 2, 3, 10, 100] + [1 + mp.mpf(i) / 4 for i in range(1, 60)]:
    numeric(h, 8)

for h in [1, mp.mpf("1.2"), phi, 2, 5, 50]:
    h = mp.mpf(h)
    R = max(mp.sqrt(1 + h), mp.cbrt(1 + 2 * h))
    assert all(1 + (j - 1) * h <= R ** j + TOL for j in range(1, 200))
print("L_j <= R(h)^j checked for j < 200 on six values of h")
print("ALL CHECKS PASSED")
