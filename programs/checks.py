"""Exact checks for the paper "Vacuum stress of a massless scalar field in weak gravitational waves".

Python 3.9 or newer, standard library only. All numbers are rational or Gaussian rational; there is no floating point.
Signature (-+++), hbar = c = 1. A wave is h_ab = e_a e_b exp(ikx) with k.k = e.e = e.k = 0. q = k1 + k2, K = k1 - k2.
Unit of the stress tensor: u = 1/(11520 pi^2). Integrals carry the common factor 1/(16 pi^2).
"""
from fractions import Fraction as F
from itertools import product
from math import factorial
import random
import sys


class G:
    """Gaussian rational number."""
    __slots__ = ("r", "i")

    def __init__(self, r=0, i=0):
        self.r, self.i = F(r), F(i)

    def __add__(self, o):
        o = g(o)
        return G(self.r + o.r, self.i + o.i)
    __radd__ = __add__

    def __neg__(self):
        return G(-self.r, -self.i)

    def __sub__(self, o):
        return self + (-g(o))

    def __rsub__(self, o):
        return g(o) - self

    def __mul__(self, o):
        o = g(o)
        return G(self.r * o.r - self.i * o.i, self.r * o.i + self.i * o.r)
    __rmul__ = __mul__

    def conj(self):
        return G(self.r, -self.i)

    def __truediv__(self, o):
        o = g(o)
        n = o.r * o.r + o.i * o.i
        return G((self.r * o.r + self.i * o.i) / n, (self.i * o.r - self.r * o.i) / n)

    def __rtruediv__(self, o):
        return g(o) / self

    def __eq__(self, o):
        o = g(o)
        return self.r == o.r and self.i == o.i

    def __repr__(self):
        return "(%s,%s)" % (self.r, self.i)


def g(x):
    return x if isinstance(x, G) else G(x)


ETA = (-1, 1, 1, 1)
R4 = range(4)
I = G(0, 1)


def dot(a, b):
    return sum((ETA[n] * a[n] * b[n] for n in R4), G(0))


def add(a, b, s=1):
    return [a[n] + s * b[n] for n in R4]


def scal(c, a):
    return [c * x for x in a]


def low(a):
    return [ETA[n] * a[n] for n in R4]


def bispinor(a, b):
    """Null vector a x b: components (t, x, y, z) of the matrix ((t+z, x-iy), (x+iy, t-z)) = a b^T."""
    m = [[a[r] * b[s] for s in (0, 1)] for r in (0, 1)]
    half = F(1, 2)
    return [(m[0][0] + m[1][1]) * half, (m[0][1] + m[1][0]) * half,
            (m[1][0] - m[0][1]) * half / I, (m[0][0] - m[1][1]) * half]


results = []


def check(name, ok, detail=""):
    results.append(ok)
    print(("ok      " if ok else "FAILED  ") + name + (("  [" + detail + "]") if detail else ""))


def control(name, wrong_version_passes):
    """A wrong version has to be rejected."""
    results.append(not wrong_version_passes)
    print(("ok      " if not wrong_version_passes else "FAILED  ") + "control, must be rejected: " + name)


# ---------------------------------------------------------------- 1. waves and the second-order vacuum metric
def ricci2(h, k, hh, kk):
    """Part of the second-order Ricci tensor bilinear in two transverse traceless waves (Misner, Thorne, Wheeler, (35.58g)),
    lower indices; d_a h_cd -> i k_a h_cd."""
    out = [[G(0)] * 4 for _ in R4]
    pairs = ((h, k, hh, kk), (hh, kk, h, k))
    up = lambda M: [[ETA[a] * ETA[b] * M[a][b] for b in R4] for a in R4]
    for (A, p, B, s) in pairs:          # first factor A with momentum p, second factor B with momentum s
        Au = up(A)
        lp, ls = low(p), low(s)
        for a, b in product(R4, R4):
            x = G(0)
            for c, d in product(R4, R4):
                x = x + F(1, 2) * (-1) * lp[a] * ls[b] * A[c][d] * ETA[c] * ETA[d] * B[c][d]
                x = x + Au[c][d] * (-1) * (ls[a] * ls[b] * B[c][d] + ls[c] * ls[d] * B[a][b]
                                          - ls[a] * ls[c] * B[b][d] - ls[b] * ls[c] * B[a][d])
                # d^d h_b^c (d_d h_ca - d_c h_da)
                x = x + (-1) * ETA[d] * ETA[c] * lp[d] * A[b][c] * (ls[d] * B[c][a] - ls[c] * B[d][a])
            out[a][b] = out[a][b] + F(1, 2) * x
    return out


def ricci1(h, k):
    """First-order Ricci tensor of h exp(ikx), any gauge, lower indices."""
    lk = low(k)
    tr = sum((ETA[a] * h[a][a] for a in R4), G(0))
    div = [sum((ETA[c] * lk[c] * h[c][b] for c in R4), G(0)) for b in R4]
    k2 = dot(k, k)
    return [[F(1, 2) * (k2 * h[a][b] + lk[a] * lk[b] * tr - lk[a] * div[b] - lk[b] * div[a]) for b in R4] for a in R4]


class Pair:
    """Two on-shell waves; helicity +1 or -1 for each (both momenta incoming), arbitrary gauge shifts."""

    def __init__(self, rnd, hel):
        c = lambda: G(F(rnd.randint(-5, 5), rnd.randint(1, 3)), F(rnd.randint(-5, 5), rnd.randint(1, 3)))
        while True:
            la = [[c(), c()] for _ in (0, 1)]
            sign = [rnd.choice((1, -1)) for _ in (0, 1)]
            self.k = [scal(sign[n], bispinor(la[n], [x.conj() for x in la[n]])) for n in (0, 1)]
            self.q = add(self.k[0], self.k[1])
            self.K = add(self.k[0], self.k[1], -1)
            self.q2 = dot(self.q, self.q)
            if self.q2 == 0 or any(all(x == 0 for x in kk) for kk in self.k):
                continue
            self.e = []
            for n in (0, 1):
                ref = [c(), c()]
                e = bispinor(ref, [x.conj() for x in la[n]]) if hel[n] > 0 else bispinor(la[n], ref)
                self.e.append(add(e, scal(c(), self.k[n])))
            break
        k1, k2 = self.k
        e1, e2 = self.e
        assert dot(k1, k1) == 0 and dot(k2, k2) == 0 and dot(e1, e1) == 0 and dot(e2, e2) == 0
        assert dot(e1, k1) == 0 and dot(e2, k2) == 0 and all(x.i == 0 for x in k1 + k2)
        self.CC = (dot(k1, k2) * dot(e1, e2) - dot(k1, e2) * dot(k2, e1))
        self.CC = self.CC * self.CC                         # contraction C1_abcd C2^abcd of the two Weyl tensors
        h = [[[low(e)[a] * low(e)[b] for b in R4] for a in R4] for e in self.e]
        R2 = ricci2(h[0], k1, h[1], k2)
        self.h2 = [[-2 * R2[a][b] / self.q2 for b in R4] for a in R4]
        self.R1 = ricci1(self.h2, self.q)
        self.R2 = R2
        # sqrt(-g) g^ab, part bilinear in the two waves, upper indices
        e12 = dot(e1, e2)
        f = F(1, 2) * sum((ETA[a] * self.h2[a][a] for a in R4), G(0)) - F(1, 2) * e12 * e12
        self.f = f                                          # the same component along the extra dimensions
        self.gothic = [[-ETA[a] * ETA[b] * self.h2[a][b] + e12 * (e1[a] * e2[b] + e2[a] * e1[b])
                        + (f * ETA[a] if a == b else 0) for b in R4] for a in R4]

    def amplitude(self, p, mu2, contact=True, extra=True):
        """Tree amplitude: massless scalar in 4 - 2 eps dimensions, momentum (p, mu) on shell, absorbs both waves and leaves
        with (p + q, mu). The waves have no components along the extra dimensions, but sqrt(-g) g^ab has: f mu^2."""
        k1, k2 = self.k
        e1, e2 = self.e
        A = G(0)
        for (ka, ea, eb) in ((k1, e1, e2), (k2, e2, e1)):
            pa = add(p, ka)
            v = dot(ea, p) * dot(eb, pa)
            A = A + v * v / (dot(pa, pa) + mu2)
        if contact:
            pq, lp = low(add(p, self.q)), low(p)
            for a, b in product(R4, R4):
                A = A - pq[a] * self.gothic[a][b] * lp[b]
            if extra:
                A = A - self.f * mu2
        return A

    def on_shell(self, rnd):
        """Random p with (p+q)^2 = p^2 and mu^2 = -p^2."""
        c = lambda: G(F(rnd.randint(-5, 5), rnd.randint(1, 3)), F(rnd.randint(-5, 5), rnd.randint(1, 3)))
        while True:
            p = [c() for _ in R4]
            n = next(j for j in R4 if not self.q[j] == 0)
            p[n] = G(0)
            p[n] = (-F(1, 2) * self.q2 - dot(p, self.q)) / (ETA[n] * self.q[n])
            mu2 = -dot(p, p)
            t = [dot(add(p, k), add(p, k)) + mu2 for k in self.k]
            if not (t[0] == 0 or t[1] == 0 or mu2 == 0):
                return p, mu2, t


def short_amplitude(P, mu2, t):
    return P.CC / (P.q2 * P.q2) * mu2 * mu2 * (1 / t[0] + 1 / t[1])


# ---------------------------------------------------------------- 2. loop integral with mu^4
def mom(a, b, c):
    """integral of x1^a x2^b x3^c over the simplex x1 + x2 + x3 = 1"""
    return F(factorial(a) * factorial(b) * factorial(c), factorial(a + b + c + 2))


def stress(P, xi, trace_dim_reg=True):
    """<T_ab> in units u from the mu^4 amplitude, equal helicities, lower indices.
    J[f] = integral of mu^4 f / (p^2 (p+k1)^2 (p+q)^2); after the shift p = p' - x2 k1 - x3 q only the ultraviolet pole in
    8 - 2 eps dimensions contributes: J[1] = <Delta>/(16 pi^2), J[p'_a p'_b] = -eta_ab <Delta^2>/(4 * 16 pi^2),
    Delta = x1 x3 q^2, <.> = integral over the simplex."""
    q2, lq = P.q2, low(P.q)
    pref = P.CC / (q2 * q2) * 720                                # 1/(16 pi^2) = 720 u
    phi2 = pref * 2 * q2 * mom(1, 0, 1)
    M = [[G(0)] * 4 for _ in R4]
    for k in P.k:
        lk = low(k)
        for a, b in product(R4, R4):
            # (p+q)_a p_b -> ((x1+x2) q - x2 k)_a (-x3 q - x2 k)_b, weight x1 x3 q^2
            s = (-(mom(2, 0, 2) + mom(1, 1, 2)) * lq[a] * lq[b]
                 - (mom(2, 1, 1) + mom(1, 2, 1)) * lq[a] * lk[b]
                 + mom(1, 1, 2) * lk[a] * lq[b] + mom(1, 2, 1) * lk[a] * lk[b]) * q2
            if a == b:
                s = s - F(1, 4) * ETA[a] * mom(2, 0, 2) * q2 * q2
            M[a][b] = M[a][b] + pref * s
    M = [[F(1, 2) * (M[a][b] + M[b][a]) for b in R4] for a in R4]
    if trace_dim_reg:
        kin = -F(1, 2) * q2 * phi2                               # (d phi)^2 = (p+q).p = -q^2/2 with all components of p
    else:
        kin = sum((ETA[a] * M[a][a] for a in R4), G(0))          # wrong: only the four-dimensional components
    T = [[M[a][b] + xi * lq[a] * lq[b] * phi2
          + ((-F(1, 2) * ETA[a] * kin - xi * ETA[a] * q2 * phi2) if a == b else 0) for b in R4] for a in R4]
    return T, phi2, M


def formula(P, xi, c1=F(1, 2)):
    c2 = -(F(13, 2) - 30 * xi)
    lq, lK = low(P.q), low(P.K)
    return [[2 * P.CC * (c1 * lK[a] * lK[b] / P.q2 + c2 * (lq[a] * lq[b] / P.q2 - (ETA[a] if a == b else 0)))
             for b in R4] for a in R4]


def equal(A, B):
    return all(A[a][b] == B[a][b] for a in R4 for b in R4)


def divergence(T, q):
    return [sum((q[a] * T[a][b] for a in R4), G(0)) for b in R4]


def main():
    rnd = random.Random(20261230)
    XI = (F(0), F(1, 6), F(3, 7))
    same = [Pair(rnd, h) for h in ((1, 1), (-1, -1), (1, 1), (-1, -1))]
    opp = [Pair(rnd, h) for h in ((1, -1), (-1, 1))]

    check("second-order vacuum equation solved by h2, 6 pairs of waves",
          all(P.R1[a][b] + P.R2[a][b] == 0 for P in same + opp for a in R4 for b in R4))

    ok = bad = bad2 = True
    for P in same:
        for _ in range(3):
            p, mu2, t = P.on_shell(rnd)
            ok = ok and P.amplitude(p, mu2) == short_amplitude(P, mu2, t)
            bad = bad and P.amplitude(p, mu2, contact=False) == short_amplitude(P, mu2, t)
            bad2 = bad2 and P.amplitude(p, mu2, extra=False) == short_amplitude(P, mu2, t)
    check("equal helicities: full tree amplitude = C1.C2 mu^4 (1/t1 + 1/t2)/(q^2)^2, 12 points", ok)
    control("the same without the second-order vertex", bad)
    control("the same without sqrt(-g) g^ab along the extra dimensions", bad2)

    # opposite helicities: weight 4 under rotations of the plane orthogonal to k1, k2
    ok = True
    ph = G(F(3, 5), F(4, 5))
    for P in same + opp:
        p, mu2, t = P.on_shell(rnd)
        k1, k2 = P.k
        # null basis m, n of the plane orthogonal to k1 and k2
        e = P.e[0]
        m = add(e, scal(dot(e, k2) / dot(k1, k2), k1), -1)
        x = [G(F(1)), G(F(2)), G(0, 1), G(F(3))]
        for s in (0, 1):                                         # remove the parts along k1, k2, m from x to get n
            x = add(x, add(scal(dot(x, k2) / dot(k1, k2), k1), scal(dot(x, k1) / dot(k1, k2), k2)), -1)
        n = add(x, scal(dot(x, x) / (2 * dot(x, m)), m), -1)
        assert dot(m, m) == 0 and dot(n, n) == 0 and not dot(m, n) == 0 and dot(n, k1) == 0 and dot(n, k2) == 0
        pm, pn = dot(p, n) / dot(m, n), dot(p, m) / dot(m, n)    # p = ... + pm m + pn n
        rot = add(add(p, scal(pm * ph - pm, m)), scal(pn * ph.conj() - pn, n))
        assert dot(rot, rot) == dot(p, p)
        A, B = P.amplitude(p, mu2), P.amplitude(rot, mu2)
        w4 = ph.conj() * ph.conj() * ph.conj() * ph.conj()       # A contains (m.p)^4 for opposite helicities
        ok = ok and (B == A if P in same else (B == A * w4 and P.CC == 0 and not A == 0))
    check("rotation weight of the amplitude: 0 for equal, 4 for opposite helicities (their loop integral vanishes)", ok)

    okT = okM = okphi = okdiv = oktr = True
    badsign = baddiv = badtr = True
    for P in same:
        for xi in XI:
            T, phi2, M = stress(P, xi)
            okT = okT and equal(T, formula(P, xi))
            badsign = badsign and equal(T, formula(P, xi, c1=-F(1, 2)))
            okphi = okphi and phi2 == 60 * P.CC / P.q2
            okdiv = okdiv and all(x == 0 for x in divergence(T, P.q))
            Tw = stress(P, xi, trace_dim_reg=False)[0]
            baddiv = baddiv and all(x == 0 for x in divergence(Tw, P.q))
            tr = sum((ETA[a] * T[a][a] for a in R4), G(0))
            oktr = oktr and tr == (19 - 90 * xi) * 2 * P.CC
            badtr = badtr and tr == (19 - 60 * xi) * 2 * P.CC
    check("stress tensor from the loop integral = closed formula, all components, xi = 0, 1/6, 3/7", okT)
    check("<phi^2> = C1.C2/(192 pi^2 q^2)", okphi)
    check("conservation (not used in the calculation)", okdiv)
    check("trace = (19 - 90 xi) u C.C, at xi = 1/6 the trace anomaly 4u C.C = C.C/(2880 pi^2)", oktr and F(4, 11520) == F(1, 180 * 16))
    control("closed formula with the opposite sign of the first term", badsign)
    control("kinetic term with the four-dimensional components of p only (not conserved)", baddiv)
    control("trace with another dependence on xi", badtr)

    # light rays: l.q = 0, crossing waves
    ok = True
    for (x1, y1, x2, y2) in ((1, 0, 0, 2), (2, 1, -1, 3), (F(1, 2), 0, 3, -1)):
        A = F(3, 2)                                             # l = (1,0,0,1), l.k = -A for k = (w, x, y, w - A)
        ks = []
        for (x, y) in ((x1, y1), (x2, y2)):
            r2 = F(x) * x + F(y) * y
            z = (r2 - A * A) / (2 * A)
            ks.append([G(z + A), G(x), G(y), G(z)])
        k1, k2 = ks[0], scal(-1, ks[1])
        l = [G(1), G(0), G(0), G(1)]
        q = add(k1, k2)
        q2 = dot(q, q)
        z12 = G(x1 - x2, y1 - y2)
        assert dot(k1, k1) == 0 and dot(k2, k2) == 0 and dot(l, q) == 0 and q2 == z12 * z12.conj()
        es = []
        for k in ks:                                            # e = m + c l with m = (0, 1, i, 0)/sqrt2; here sqrt2 e
            m = [G(0), G(1), G(0, 1), G(0)]
            c = -1 * dot(m, k) / dot(l, k)
            e = add(m, scal(c, l))
            assert dot(e, k) == 0 and dot(e, e) == 0 and dot(e, l) == 0
            es.append(e)
        # both e have the same rotation weight; k1 incoming, k2 = minus a positive-frequency momentum: C1.C2 with 2^-2
        CC = (dot(k1, k2) * dot(es[0], es[1]) - dot(k1, es[1]) * dot(k2, es[0]))
        CC = CC * CC * F(1, 4)
        ok = ok and CC == F(1, 4) * z12 * z12 * z12 * z12
        lK = dot(l, add(k1, k2, -1))
        Tll = 2 * CC * F(1, 2) * lK * lK / q2                   # units u; c2 drops out because l.q = l.l = 0
        ok = ok and Tll * F(1, 11520) == A * A * CC / (2880 * q2) and not Tll == 0
        ok = ok and CC * CC.conj() == F(1, 16) * q2 * q2 * q2 * q2
    check("light rays: C1.C2 = (z1 - z2)^4/4 and T_ll = A^2 C1.C2/(2880 pi^2 q^2), not zero", ok)

    # rotation of the polarisation by 45 degrees: a+ -> i a+, a- -> -i a-
    f = {1: I, -1: G(0, -1)}
    sg = [f[1] * f[1], f[-1].conj() * f[-1].conj(), f[1] * f[-1].conj()]
    check("rotation of the polarisation by 45 degrees changes the sign of every surviving product", all(x == -1 for x in sg))

    # axis of a rotationally symmetric wave: angular average of (z1-z2)^4/|z1-z2|^2 with weight 2 on each leg
    def axis(r1, r2, N=12):
        # (z1-z2)^3/(z1* - z2*) exp(-2i f1 - 2i f2), r1 > r2: coefficient of the constant term in the angles
        tot = F(0)
        b = (1, -3, 3, -1)
        for m in range(4):                                      # (z1-z2)^3 = sum b_m z1^(3-m) z2^m
            for n in range(N):                                  # 1/(z1*-z2*) = sum z2*^n z1*^(-n-1)
                if m - n - 2 == 0 and (3 - m) + (n + 1) - 2 == 0:
                    tot += b[m] * F(r1) ** (3 - m - n - 1) * F(r2) ** (m + n)
        return tot
    ok = all(axis(r1, r2) == F(r2 * r2 * (3 * r1 * r1 - r2 * r2), r1 * r1) and axis(r1, r2) > 0
             for r1 in range(2, 9) for r2 in range(1, r1))
    check("axis of a rotationally symmetric wave: average r2^2 (3 r1^2 - r2^2)/r1^2 > 0", ok)
    control("the same with r1^2 - 3 r2^2, which has no definite sign",
            all(r1 * r1 - 3 * r2 * r2 > 0 for r1 in range(2, 9) for r2 in range(1, r1)))

    # total four-momentum: spatial q = 0
    ok = True
    for v in ((3, 4, 0), (2, 3, 6), (1, 2, 2)):
        w = {(3, 4, 0): 5, (2, 3, 6): 7, (1, 2, 2): 3}[v]
        k1, k2 = [w, *v], [w, *(-x for x in v)]                 # two positive frequencies
        q, K = [a + b for a, b in zip(k1, k2)], [a - b for a, b in zip(k1, k2)]
        q2 = -q[0] * q[0]
        for b in R4:
            eta = -1 if b == 0 else 0
            ok = ok and K[0] * K[b] == 0 and F(q[0] * (-1) * q[b] * ETA[b], q2) * 1 - eta == 0
    check("two positive frequencies, total momentum zero: T_0b = 0", ok)

    passed = all(results)
    print("%d checks" % len(results))
    print("RESULT ALL CHECKS PASSED" if passed else "RESULT SOME CHECK DID NOT PASS")
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
