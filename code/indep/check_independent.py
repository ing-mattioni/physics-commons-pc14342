"""Independent check of the spherical Wigner kernel claims (PC-14342).

Written from the verification specification only.  The numbers g(x) come from
Clebsch-Gordan coefficients evaluated with Racah's closed formula in exact
arithmetic (each coefficient is stored as sign and exact rational square), NOT
from the recurrence of the specification.  The recurrence is used only for the
objects the specification defines through it (Q_L, e).

Usage:  python check_independent.py [--dmax 200] [--jobs N] [--certificate FILE]
Exit code 0 only if every check passes.  Needs python-flint; sympy is used only
to cross-check the Clebsch-Gordan routine for d <= 6, mpmath only to repeat C1
and C3 with a second interval library for d <= 60.
"""
import argparse
import json
import math
import multiprocessing as mp
import os
import sys
import time

from flint import arb, ctx, fmpq, fmpq_poly

HERE = os.path.dirname(os.path.abspath(__file__))
PREC_START, PREC_MAX = 128, 8192
REPORT_PREC = 768
D_SYMPY, D_I5_L1, D_K2, D_IV = 6, 24, 24, 60      # smaller ranges
K2_TERMS = 64

FACT = [1]


def fact(n):
    while len(FACT) <= n:
        FACT.append(FACT[-1] * len(FACT))
    return FACT[n]


# ---------------------------------------------------------------- outcomes
# A check returns None when it passes, otherwise a text with the first failure.
def first(gen):
    return next(iter(gen), None)


def sign_fail(ball, what):
    """None if ball > 0 is certified, else the reason."""
    if ball > 0:
        return None
    kind = "certified false" if ball <= 0 else "undecided"
    return f"{what}: {kind}, value {ball.str(12)}"


# ---------------------------------------------------------------- objects
def racah_cg(tj1, tm1, tj2, tm2, tJ, tM):
    """<j1 m1; j2 m2 | J M> from Racah's formula, all arguments doubled.
    Returns (sign, square) with square an exact rational.

    The alternating sum over k of 1/[k!(a-k)!(j1-m1-k)!(j2+m2-k)!
    (J-j2+m1+k)!(J-j1-m2+k)!] is written with a common denominator a!b!c!, so
    that it becomes a sum of products of three binomials."""
    if tm1 + tm2 != tM or tJ > tj1 + tj2 or tJ < abs(tj1 - tj2):
        return 0, fmpq(0)
    a, b, c = (tj1 + tj2 - tJ) // 2, (tj1 + tJ - tj2) // 2, (tj2 + tJ - tj1) // 2
    p, q = (tj1 - tm1) // 2, (tj2 + tm2) // 2
    s, comb = 0, math.comb
    for k in range(max(0, p - b, q - c), min(a, p, q) + 1):
        t = comb(a, k) * comb(b, p - k) * comb(c, q - k)
        s += -t if k & 1 else t
    num = (tJ + 1) * s * s
    for n in (tJ + tM, tJ - tM, tj1 + tm1, tj1 - tm1, tj2 + tm2, tj2 - tm2):
        num *= fact(n // 2)
    den = fact(a + b + c + 1) * fact(a) * fact(b) * fact(c)
    return (s > 0) - (s < 0), fmpq(num, den)


def cg_table(d):
    """C[L][x] = <j,j-x; L,0 | j,j-x> as (sign, square)."""
    tj = d - 1
    return [[racah_cg(tj, tj - 2 * x, 2 * L, 0, tj, tj - 2 * x) for x in range(d)]
            for L in range(d)]


def q_table(d):
    """Q[L][x] from the three-term recurrence of the specification."""
    N, u = d - 1, u_list(d)
    Q = []
    for L in range(d):
        lam, row = L * (L + 1), [fmpq(1)]
        for x in range(N):
            back = u[x - 1] * (row[x] - row[x - 1]) if x else 0
            row.append(row[x] - (lam * row[x] - back) / u[x])
        Q.append(row)
    return Q


def u_list(d):
    return [(x + 1) * (d - 1 - x) for x in range(d)]     # u[N] = 0


def b_list(d):
    b = [fmpq(1)]
    for i in range(1, d):
        b.append(b[-1] * fmpq(d - i, d + i))
    return b


def kappa_spec(d, L):
    return 1 / (arb(d * d - L * L).sqrt() + arb(d * d - (L + 1) ** 2).sqrt())


def g_from_cg(C):
    d, g = len(C), []
    for x in range(d):
        s = arb(0)
        for L in range(d):
            sg, sq = C[L][x]
            if sg:
                s += (2 * L + 1) * sg * arb(sq).sqrt()
        g.append((-1) ** x * s / d)
    return g


def e_from_def(Q, b, kappa=kappa_spec):
    d = len(Q)
    w = [(2 * L + 1) * arb(b[L]).sqrt() * kappa(d, L) for L in range(d)]
    return [(-1) ** x * sum((w[L] * arb(Q[L][x]) for L in range(d)), arb(0)) / d
            for x in range(d)]


# ---------------------------------------------------------------- exact checks
def chk_link(C, Q, b):
    """CG = beta_L Q_L(x): equality of signs and of squares."""
    d = len(C)
    return first(f"d={d} L={L} x={x}: CG=({C[L][x][0]}, {C[L][x][1]}), "
                 f"beta*Q=({(Q[L][x] > 0) - (Q[L][x] < 0)}, {b[L] * Q[L][x] ** 2})"
                 for L in range(d) for x in range(d)
                 if C[L][x][0] != (Q[L][x] > 0) - (Q[L][x] < 0)
                 or C[L][x][1] != b[L] * Q[L][x] ** 2)


def chk_I1(Q):
    d, u = len(Q), u_list(len(Q))
    N = d - 1
    return first(f"d={d} L={L}" for L in range(d)
                 if u[N - 1] * (Q[L][N] - Q[L][N - 1]) != L * (L + 1) * Q[L][N])


def chk_I2(Q, b):
    d = len(Q)
    for L in range(d):
        s = sum((v * v for v in Q[L]), fmpq(0))
        if s != fmpq(d, 2 * L + 1) / b[L]:
            return f"d={d} L={L}: sum={s}, claimed={fmpq(d, 2 * L + 1) / b[L]}"


def chk_I3(d, w=1):
    """T Theta_d = Theta_{d-1} T on all unit vectors (T: d values -> d-1 values)."""
    def theta(n, p):
        u = u_list(n)
        return [(u[x] * (p[x] - p[x + 1]) if x < n - 1 else 0)
                + (u[x - 1] * (p[x] - p[x - 1]) if x else 0) for x in range(n)]

    def T(p):
        return [(d - 1 - x) * p[x] + (x + w) * p[x + 1] for x in range(d - 1)]
    for i in range(d):
        p = [int(i == x) for x in range(d)]
        if T(theta(d, p)) != theta(d - 1, T(p)):
            return f"d={d} column {i}"


def chk_H(Q, down=-1):
    d = len(Q)
    D = [[r[x] - r[x + 1] for x in range(d - 1)] for r in Q]
    for L in range(d):
        for x in range(d - 1):
            lhs = (2 * L + 1) * (Q[L][x] + Q[L][x + 1])
            rhs = fmpq(0)
            if L + 1 < d:
                rhs += (d - L - 1) * D[L + 1][x]
            if L:
                rhs += down * (d + L) * D[L - 1][x]
            if lhs != rhs:
                return f"d={d} L={L} x={x}: lhs={lhs}, rhs={rhs}"


def chk_K1(d, vshift=0):
    for L in range(d):
        A, B = d * d - L * L, d * d - (L + 1) ** 2
        v = d * d - L * (L + 1) + vshift
        if not (A + B == 2 * v - 1 and A * B == v * v - d * d
                and v - d == (d - L - 1) * (d + L) and v + d == (d - L) * (d + L + 1)):
            return f"d={d} L={L}"


def chk_kappa_exact(d, four=4):
    """kappa(lambda_L)^2 = kappa_L^2 exactly, in Z[s]/(s^2 - AB), s = sqrt(AB).
    With v = d^2 - lambda_L: r^2 = 2v - 2s, so the claim is
    r^2 (A + B + 2s) = 4d^2 - r^2.  Both kappas are positive."""
    for L in range(d):
        A, B = d * d - L * L, d * d - (L + 1) ** 2
        lam = L * (L + 1)
        P, M = d * (d + 1) - lam, d * (d - 1) - lam
        if P * M != A * B:                       # same radical s in both
            return f"d={d} L={L}: radicals differ"
        r2, k = (P + M, -2), (A + B, 2)          # pairs (a, b) = a + b s
        lhs = (r2[0] * k[0] + r2[1] * k[1] * A * B, r2[0] * k[1] + r2[1] * k[0])
        if lhs != (four * d * d - r2[0], -r2[1]):
            return f"d={d} L={L}"


def chk_C4_exact(d, b):
    """With H, g(x)-g(x+1) = e(x)+e(x+1) is equivalent to
    beta_{L-1}(d-L) - beta_{L+1}(d+L+1) = (2L+1) beta_L kappa_L (1 <= L <= N),
    i.e. to beta_{L-1}(d-L) = beta_L sqrt A, beta_{L+1}(d+L+1) = beta_L sqrt B
    and A - B = 2L+1; squares are compared exactly."""
    for L in range(1, d):
        A, B = d * d - L * L, d * d - (L + 1) ** 2
        up = b[L + 1] if L + 1 < d else 0        # B = 0 at L = N
        if (b[L - 1] * (d - L) ** 2 != b[L] * A
                or up * (d + L + 1) ** 2 != b[L] * B or A - B != 2 * L + 1):
            return f"d={d} L={L}"


def chk_I5(Q, flip=False):
    """Bernstein form of Q_L against P_L(1-2s) = sum_k (-1)^k C(L,k)C(L+k,k)s^k."""
    d, N = len(Q), len(Q) - 1
    s, t = fmpq_poly([0, 1]), fmpq_poly([1, -1])
    basis = [math.comb(N, x) * s ** x * t ** (N - x) for x in range(d)]
    for L in range(d):
        lhs = sum((Q[L][x] * basis[x] for x in range(d)), fmpq_poly([0]))
        rhs = fmpq_poly([(1 if flip else (-1) ** k) * math.comb(L, k) * math.comb(L + k, k)
                         for k in range(L + 1)])
        if lhs != rhs:
            return f"d={d} L={L}"


def chk_L1(d, b, off=1):
    for L in range(d):
        prod = fmpq(1)
        for K in range(d, d + 12):
            prod *= 1 - fmpq(L * (L + 1), K * (K + 1))
            rhs = b[L] * fmpq(fact(K - L) * fact(K + L + off), fact(K) * fact(K + 1))
            if prod != rhs:
                return f"d={d} L={L} K={K}: product={prod}, closed form={rhs}"


# ---------------------------------------------------------------- ball checks
def chk_C1(g):
    return first(filter(None, (sign_fail(v, f"d={len(g)} x={x}") for x, v in enumerate(g))))


def chk_C2(g):
    d = len(g)
    return first(filter(None, (sign_fail((d - 1 - x) * g[x] - (x + 1) * g[x + 1],
                                         f"d={d} x={x}") for x in range(d - 1))))


def chk_C3(g):
    return first(filter(None, (sign_fail(g[x] - g[x + 1], f"d={len(g)} x={x}")
                               for x in range(len(g) - 1))))


def chk_C4_id(g, e):
    tol = arb(2) ** -64
    for x in range(len(g) - 1):
        r = g[x] - g[x + 1] - e[x] - e[x + 1]
        if not r.contains(0):
            return f"d={len(g)} x={x}: certified non-zero residual {r.str(12)}"
        if not r.rad() < tol:
            return f"d={len(g)} x={x}: undecided, radius {r.rad().str(5)}"


def adaptive(test, start=PREC_START, top=PREC_MAX):
    """Run test() at growing precision until no outcome is 'undecided'."""
    ctx.prec = start
    while True:
        res = test()
        if not any(r and "undecided" in r for r in res[0].values()) or ctx.prec >= top:
            return (*res, ctx.prec)
        ctx.prec *= 2


def chk_iv(C, g):
    """C1 and C3 again with mpmath intervals (no ball arithmetic), and overlap
    of the intervals with the balls g."""
    from mpmath import iv
    iv.prec, d, h = 320, len(C), []
    for x in range(d):
        s = iv.mpf(0)
        for L in range(d):
            sg, q = C[L][x]
            s += (2 * L + 1) * sg * iv.sqrt(iv.mpf(int(q.p)) / iv.mpf(int(q.q)))
        h.append((-1) ** x * s / d)
    for x in range(d):
        if not h[x].a > 0 or (x and not h[x - 1].a > h[x].b):
            return f"d={d} x={x}: {h[x]}"
        if abs(float(h[x].mid) / float(g[x]) - 1) > 1e-14:
            return f"d={d} x={x}: interval and ball differ"


# ---------------------------------------------------------------- K2
def ser_mul(p, q):
    return [sum((p[i] * q[n - i] for i in range(n + 1)), arb(0)) for n in range(len(p))]


def ser_sqrt_linear(a, n):
    """Taylor coefficients of sqrt(a - t) at t = 0."""
    c = [arb(a).sqrt()]
    for k in range(1, n):
        c.append(c[-1] * (2 * k - 3) / (2 * k * a))
    return c


def ser_invsqrt(w):
    """w^(-1/2) from w y' = -w' y / 2."""
    y = [1 / w[0].sqrt()]
    for n in range(1, len(w)):
        s = sum(((k - 2 * n) * w[k] * y[n - k] for k in range(1, n + 1)), arb(0))
        y.append(s / (2 * n * w[0]))
    return y


def kappa_series(d, n=K2_TERMS):
    p, m = ser_sqrt_linear(d * (d + 1), n), ser_sqrt_linear(d * (d - 1), n)
    r = [x - y for x, y in zip(p, m)]
    w = [-v for v in ser_mul(r, r)]
    w[0] += 4 * d * d
    return ser_mul(r, ser_invsqrt(w))


def chk_K2(d, kappa=kappa_spec, coeffs=None):
    """L = 0 is the equality case (lambda = 0): there only agreement is asked."""
    c = coeffs or kappa_series(d)
    out = {"K2 coefficients > 0": first(filter(None, (
        sign_fail(v, f"d={d} n={n}") for n, v in enumerate(c))))}
    below = close = None
    for L in range(d):
        lam, s, pw, k = L * (L + 1), arb(0), arb(1), kappa(d, L)
        for n, v in enumerate(c):
            s, pw = s + v * pw, pw * lam
            if L and not below:
                below = sign_fail(k - s, f"d={d} L={L} n={n}")
        if 4 * lam <= d * (d - 1) and not close:
            close = sign_fail(arb(10) ** -30 - abs(k - s), f"d={d} L={L}")
    out["K2 partial sums < kappa_L (L>=1)"], out["K2 agreement 1e-30"] = below, close
    return out


# ---------------------------------------------------------------- per dimension
def run_d(d):
    t0 = time.time()
    C, Q, b = cg_table(d), q_table(d), b_list(d)
    res = {"CG = beta Q": chk_link(C, Q, b), "I1": chk_I1(Q), "I2": chk_I2(Q, b),
           "I3": chk_I3(d), "H": chk_H(Q), "K1": chk_K1(d),
           "kappa(lambda_L)=kappa_L exact": chk_kappa_exact(d),
           "C4 identity exact": chk_C4_exact(d, b)}

    def balls():
        g, e = g_from_cg(C), e_from_def(Q, b)
        return ({"C1": chk_C1(g), "C2": chk_C2(g), "C3": chk_C3(g),
                 "C4 e>0": chk_C1(e), "C4 identity": chk_C4_id(g, e)}, g, e)
    out, g, e, prec = adaptive(balls)
    res.update(out)
    ctx.prec = REPORT_PREC                   # values reported and compared
    g, e = g_from_cg(C), e_from_def(Q, b)
    if d <= D_IV:
        res["C1, C3 with mpmath intervals"] = chk_iv(C, g)
    ratios = [float((g[x + 1] / g[x]).upper()) for x in range(d - 1)]
    val = {"g0": g[0], "g1": g[1], "gN": g[-1], "e0": e[0], "eN": e[-1]}
    val = {k: v.str(20, radius=False) for k, v in val.items()}
    val.update(ratio=max(ratios), ratio_x=ratios.index(max(ratios)),
               emin=min(float(v.lower()) for v in e))
    if d <= D_I5_L1:
        res["I5"], res["L1"] = chk_I5(Q), chk_L1(d, b)
    if d <= D_K2:
        res.update(adaptive(lambda: (chk_K2(d),), start=1024)[0])
    return d, res, val, prec, time.time() - t0


def sympy_cross():
    """Racah routine against sympy for all <j,m;L,M|j,m+M>, d <= 6."""
    from sympy import Rational, sign
    from sympy.physics.quantum.cg import CG
    n = 0
    for d in range(2, D_SYMPY + 1):
        tj = d - 1
        for L in range(d):
            for tm in range(-tj, tj + 1, 2):
                for M in range(-L, L + 1):
                    if abs(tm + 2 * M) > tj:
                        continue
                    h = Rational(1, 2)
                    ref = CG(tj * h, tm * h, L, M, tj * h, tm * h + M).doit()
                    sg, sq = racah_cg(tj, tm, 2 * L, 2 * M, tj, tm + 2 * M)
                    if sign(ref) != sg or ref ** 2 != Rational(int(sq.p), int(sq.q)):
                        return f"d={d} L={L} 2m={tm} M={M}", n
                    n += 1
    return None, n


def compare(rows, cert, tol=1e-12):
    """Relative comparison of the reported values with the certificate rows."""
    keys = {"g0": "g0", "g1": "g1", "gN": "g_last", "e0": "e0", "eN": "e_last",
            "ratio": "max_ratio"}
    ref, worst, n, same = {r["d"]: r for r in cert["rows"]}, (0.0, 0, ""), 0, 0
    for d, v in rows:
        if d not in ref:
            return f"d={d} missing in the certificate", worst, n
        if v["ratio_x"] != ref[d]["max_ratio_at_x"]:
            return f"d={d}: position of the largest ratio differs", worst, n
        for k, c in keys.items():
            mine, theirs = float(v[k]), float(ref[d][c])
            rel = abs(mine - theirs) / abs(mine)
            same += mine == theirs
            worst, n = max(worst, (rel, d, k), key=lambda t: t[0]), n + 1
            if not rel <= tol:
                return f"d={d} {k}: {mine!r} against {theirs!r}", worst, n
    return None, worst + (same,), n


def find_certificate(path=None):
    rel = ("certificate.json", "../certificate.json", "../../certificate/certificate.json",
           "../../02_lavorazione/2026-12-24_certificato_v01/certificate.json")
    for p in [path] if path else [os.path.join(HERE, q) for q in rel]:
        if os.path.exists(p):
            with open(p, encoding="utf-8") as f:
                return json.load(f)
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dmax", type=int, default=200)
    ap.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    ap.add_argument("--certificate", help="certificate.json to compare with")
    a = ap.parse_args()
    t0 = time.time()
    fail, n = sympy_cross()
    print(f"Racah formula vs sympy, d<={D_SYMPY}: "
          f"{'FAIL ' + fail if fail else 'PASS'} ({n} coefficients)")
    with mp.Pool(a.jobs) as pool:
        rows = sorted(pool.imap_unordered(run_d, range(a.dmax, 1, -1)))
    names = list(dict.fromkeys(k for r in rows for k in r[1]))
    bad = bool(fail)
    for k in names:
        ds = [r[0] for r in rows if k in r[1]]
        f = [r[1][k] for r in rows if r[1].get(k)]
        bad |= bool(f)
        print(f"{k:36s} d={min(ds)}..{max(ds)}  "
              + (f"FAIL in {len(f)} dimensions, first: {f[0]}" if f else "PASS"))
    print(f"\nprecision used (bits): {sorted({r[3] for r in rows})}")
    print(f"smallest e(x) lower bound: {min((r[2]['emin'], r[0]) for r in rows)} (value, d)")
    print(f"largest g(x+1)/g(x): {max((r[2]['ratio'], r[0], r[2]['ratio_x']) for r in rows)} "
          "(upper bound, d, x)")
    print("\n  d  g(0)                   g(1)                   g(N)                   "
          "e(0)                   e(N)                   max ratio (x)")
    for d, _, v, _, _ in rows:
        print(f"{d:3d}  " + " ".join(f"{v[k]:22s}" for k in ("g0", "g1", "gN", "e0", "eN"))
              + f" {v['ratio']:.15f} ({v['ratio_x']})")
    cert = find_certificate(a.certificate)
    if cert is None:
        print("\ncomparison with certificate.json: NOT DONE (file not found)")
        bad = True
    else:
        f, worst, n = compare([(r[0], r[2]) for r in rows], cert)
        bad |= bool(f)
        print(f"\ncomparison with certificate.json, relative tolerance 1e-12: "
              f"{'FAIL ' + f if f else 'PASS'}")
        if not f:
            print(f"  {n} values in {len(rows)} rows, {worst[3]} identical as doubles, "
                  f"largest relative difference {worst[0]:.1e}")
    print(f"run time {time.time() - t0:.0f} s wall, {sum(r[4] for r in rows):.0f} s CPU")
    print("OVERALL: " + ("FAIL" if bad else "PASS"))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
