"""PC-14342 -- checks behind the proof that the eigenvalues of the spherical Wigner kernel
    Delta_{j,m} = sum_{L=0}^{2j} (2L+1)/(2j+1) <j,m;L,0|j,m>
alternate in sign and strictly decrease in modulus as m decreases.

Notation: d = 2j+1, N = 2j, x = j-m = 0..N, lambda_L = L(L+1),
  b_L = prod_{i=1}^L (d-i)/(d+i), beta_L = sqrt(b_L), Q_L = Hahn polynomial with Q_L(0) = 1,
  Delta(x) = (1/d) sum_L (2L+1) beta_L Q_L(x),              g(x) = (-1)^x Delta(x),
  e(x)     = (-1)^x (1/d) sum_L (2L+1) beta_L kappa_L Q_L(x),
  kappa_L  = 1/(sqrt(d^2-L^2) + sqrt(d^2-(L+1)^2)).

Exact checks (rational arithmetic), for every d in the range:
  I1  Theta Q_L = lambda_L Q_L, (Theta p)(x) = u_x (p(x)-p(x+1)) + u_{x-1} (p(x)-p(x-1)), u_x = (x+1)(N-x)
  I2  sum_x Q_L(x)^2 = d / ((2L+1) b_L)
  I3  T Theta_d = Theta_{d-1} T for (T p)(x) = (N-x) p(x) + (x+1) p(x+1)          (remark of the note)
  H   (2L+1)[Q_L(x)+Q_L(x+1)] = (d-L-1)[Q_{L+1}(x)-Q_{L+1}(x+1)] - (d+L)[Q_{L-1}(x)-Q_{L-1}(x+1)]
  K1  A+B = 2v-1, AB = v^2-d^2, A-B = 2L+1, v-d = (d-L-1)(d+L), v+d = (d-L)(d+L+1),
      b_{L-1} (d-L)^2 = b_L A, b_{L+1} (d+L+1)^2 = b_L B
      for A = d^2-L^2, B = d^2-(L+1)^2, v = d^2-lambda_L   (H and K1 give the identity of C4 exactly)
Certified checks (ball arithmetic, Arb), for every d in the range:
  C1  g(x) > 0                                   (theorem 1)
  C2  (N-x) g(x) > (x+1) g(x+1)                  (remark)
  C3  g(x) > g(x+1)                              (theorem 2)
  C4  e(x) > 0 and g(x)-g(x+1) = e(x)+e(x+1)     (the identity that proves theorem 2)
  C5  g(x+1) < sqrt((d-1)/(d+1)) g(x)            (corollary)
Checks on a smaller range:
  I4  <j,m;L,0|j,m> = beta_L Q_L(x) against sympy's Clebsch-Gordan coefficients (exact)
  I5  sum_x Q_L(x) C(N,x) s^x (1-s)^(N-x) = P_L(1-2s) as polynomials (exact)
  L1  prod_{k=d}^{K} (1 - lambda_L/lambda_k) = b_L (K-L)!(K+L+1)!/(K!(K+1)!) (exact)
  K2  the Taylor coefficients of kappa(lambda) = r/sqrt(4d^2-r^2), r = sqrt(d(d+1)-lambda) - sqrt(d(d-1)-lambda),
      are positive up to a given order; the partial sums do not exceed kappa_L and reproduce it (balls)

Usage: python verify.py DMAX [--dmin 2] [--small 24] [--cg 8] [--out certificate.json]
"""
import argparse
import json
import sys
import time
from math import comb, factorial

from flint import arb, ctx, fmpq, fmpq_poly


def u(d, x):
    return (x + 1) * (d - 1 - x) if 0 <= x <= d - 2 else 0


def hahn_table(d):
    """Q[L][x] from rows 0..d-2 of the eigen-equation; the last row is checked (I1)."""
    Q, ok = [], True
    for L in range(d):
        lam = L * (L + 1)
        q = [fmpq(1)]
        for x in range(d - 1):
            prev = q[x - 1] if x >= 1 else fmpq(0)
            q.append(q[x] - (lam * q[x] - u(d, x - 1) * (q[x] - prev)) / u(d, x))
        last = d - 1
        prev = q[last - 1] if last >= 1 else fmpq(0)
        ok &= u(d, last - 1) * (q[last] - prev) == lam * q[last]
        Q.append(q)
    return Q, ok


def b_list(d):
    b = [fmpq(1)]
    for i in range(1, d):
        b.append(b[-1] * fmpq(d - i, d + i))
    return b


def check_norms(d, Q, b):
    return all(sum((q * q for q in Q[L]), fmpq(0)) == fmpq(d) / ((2 * L + 1) * b[L]) for L in range(d))


def check_intertwining(d):
    def theta(n):
        M = [[0] * n for _ in range(n)]
        for x in range(n):
            M[x][x] = u(n, x) + u(n, x - 1)
            if x + 1 < n:
                M[x][x + 1] = M[x + 1][x] = -u(n, x)
        return M
    Td, Te = theta(d), theta(d - 1)
    T = [[0] * d for _ in range(d - 1)]
    for x in range(d - 1):
        T[x][x], T[x][x + 1] = d - 1 - x, x + 1
    left = [[sum(T[r][k] * Td[k][c] for k in range(d)) for c in range(d)] for r in range(d - 1)]
    right = [[sum(Te[r][k] * T[k][c] for k in range(d - 1)) for c in range(d)] for r in range(d - 1)]
    return left == right


def check_H(d, Q):
    N = d - 1
    for L in range(d):
        for x in range(N):
            lhs = (2 * L + 1) * (Q[L][x] + Q[L][x + 1])
            up = (d - L - 1) * (Q[L + 1][x] - Q[L + 1][x + 1]) if L + 1 <= N else fmpq(0)
            dn = (d + L) * (Q[L - 1][x] - Q[L - 1][x + 1]) if L >= 1 else fmpq(0)
            if lhs != up - dn:
                return False
    return True


def check_K1(d):
    b = b_list(d)
    for L in range(d):
        A, B, v = d * d - L * L, d * d - (L + 1) ** 2, d * d - L * (L + 1)
        if not (A + B == 2 * v - 1 and A * B == v * v - d * d and A - B == 2 * L + 1
                and v - d == (d - L - 1) * (d + L) and v + d == (d - L) * (d + L + 1)):
            return False
        if L >= 1 and b[L - 1] * (d - L) ** 2 != b[L] * A:
            return False
        if L <= d - 2 and b[L + 1] * (d + L + 1) ** 2 != b[L] * B:
            return False
    return True


def kernels(d, Q, b, prec):
    ctx.prec = prec
    beta = [arb(v.p).sqrt() / arb(v.q).sqrt() for v in b]
    kap = [1 / (arb(d * d - L * L).sqrt() + arb(d * d - (L + 1) ** 2).sqrt()) for L in range(d)]
    g, e = [], []
    for x in range(d):
        s, t = arb(0), arb(0)
        for L in range(d):
            term = (2 * L + 1) * beta[L] * arb(Q[L][x].p) / arb(Q[L][x].q)
            s += term
            t += term * kap[L]
        sign = 1 if x % 2 == 0 else -1
        g.append(sign * s / d)
        e.append(sign * t / d)
    return g, e


def check_d(d):
    N = d - 1
    Q, i1 = hahn_table(d)
    b = b_list(d)
    row = {'d': d, 'I1': i1, 'I2': check_norms(d, Q, b), 'I3': check_intertwining(d) if d >= 3 else True,
           'H': check_H(d, Q), 'K1': check_K1(d)}
    prec = 4 * d + 192
    while True:
        g, e = kernels(d, Q, b, prec)
        res = [g[x] - g[x + 1] - e[x] - e[x + 1] for x in range(N)]
        tests = {
            'C1': [v for v in g],
            'C2': [(N - x) * g[x] - (x + 1) * g[x + 1] for x in range(N)],
            'C3': [g[x] - g[x + 1] for x in range(N)],
            'C4e': [v for v in e],
            'C5': [(arb(d - 1) / arb(d + 1)).sqrt() * g[x] - g[x + 1] for x in range(N)],
        }
        decided = all(all((v > 0) or (v < 0) for v in vals) for vals in tests.values())
        tight = all(float(r.rad()) < 2.0 ** -64 for r in res)
        if (decided and tight) or prec > 64 * d + 8192:
            break
        prec *= 2
    row.update({k: all(v > 0 for v in vals) for k, vals in tests.items()})
    row['C4'] = row.pop('C4e') and tight and all(r.contains(0) for r in res)
    ratio = [float((g[x + 1] / g[x]).upper()) for x in range(N)]
    row.update({'prec': prec, 'max_ratio': max(ratio), 'max_ratio_at_x': ratio.index(max(ratio)),
                'g0': float(g[0].mid()), 'g1': float(g[1].mid()), 'g_last': float(g[N].mid()),
                'e0': float(e[0].mid()), 'e_last': float(e[N].mid())})
    return row


def check_cg(dmax):
    from sympy import Rational, simplify, sqrt
    from sympy.physics.quantum.cg import CG
    for d in range(2, dmax + 1):
        Q, _ = hahn_table(d)
        b = b_list(d)
        j = Rational(d - 1, 2)
        for L in range(d):
            for x in range(d):
                ours = sqrt(Rational(int(b[L].p), int(b[L].q))) * Rational(int(Q[L][x].p), int(Q[L][x].q))
                if simplify(CG(j, j - x, L, 0, j, j - x).doit() - ours) != 0:
                    return False
    return True


def check_bernstein(dmax):
    s, one_minus_s, zeta = fmpq_poly([0, 1]), fmpq_poly([1, -1]), fmpq_poly([1, -2])
    for d in range(2, dmax + 1):
        N = d - 1
        Q, _ = hahn_table(d)
        B = [comb(N, x) * s ** x * one_minus_s ** (N - x) for x in range(d)]
        P = [fmpq_poly([1]), zeta]
        for L in range(1, N):
            P.append(((2 * L + 1) * zeta * P[L] - L * P[L - 1]) / (L + 1))
        for L in range(d):
            acc = fmpq_poly([0])
            for x in range(d):
                acc += Q[L][x] * B[x]
            if acc != P[L]:
                return False
    return True


def check_product(dmax, extra=12):
    for d in range(2, dmax + 1):
        b = b_list(d)
        for L in range(d):
            lam, prod = L * (L + 1), fmpq(1)
            for K in range(d, d + extra):
                prod *= 1 - fmpq(lam, K * (K + 1))
                rhs = b[L] * fmpq(factorial(K - L) * factorial(K + L + 1), factorial(K) * factorial(K + 1))
                if prod != rhs:
                    return False
    return True


def ser_mul(a, c):
    n = len(a)
    return [sum((a[i] * c[k - i] for i in range(k + 1)), arb(0)) for k in range(n)]


def ser_sqrt(a):
    s = [a[0].sqrt()]
    for n in range(1, len(a)):
        s.append((a[n] - sum((s[i] * s[n - i] for i in range(1, n)), arb(0))) / (2 * s[0]))
    return s


def ser_inv(a):
    t = [1 / a[0]]
    for n in range(1, len(a)):
        t.append(-sum((a[i] * t[n - i] for i in range(1, n + 1)), arb(0)) / a[0])
    return t


def check_kappa_series(dmax, order=64):
    ctx.prec = 512
    worst = 0.0
    for d in range(2, dmax + 1):
        zero = [arb(0)] * (order - 2)
        sq_q = ser_sqrt([arb(d * (d + 1)), arb(-1)] + zero)
        sq_p = ser_sqrt([arb(d * (d - 1)), arb(-1)] + zero)
        r = [a - c for a, c in zip(sq_q, sq_p)]
        r2 = ser_mul(r, r)
        den = ser_sqrt([arb(4 * d * d) - r2[0]] + [-v for v in r2[1:]])
        kap = ser_mul(r, ser_inv(den))
        if not all(v > 0 for v in kap):
            return False, worst
        R = d * (d - 1)
        for L in range(d):
            lam = L * (L + 1)
            exact = 1 / (arb(d * d - L * L).sqrt() + arb(d * d - (L + 1) ** 2).sqrt())
            partial = sum((kap[n] * arb(lam) ** n for n in range(order)), arb(0))
            if not partial < exact + arb(2) ** -400:
                return False, worst
            if 4 * lam <= R:
                gap = float((exact - partial).abs_upper())
                worst = max(worst, gap)
                if gap > 1e-30:
                    return False, worst
    return True, worst


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('dmax', type=int)
    ap.add_argument('--dmin', type=int, default=2)
    ap.add_argument('--small', type=int, default=24, help='largest d for I5, L1, K2')
    ap.add_argument('--cg', type=int, default=8, help='largest d for I4')
    ap.add_argument('--out', default=None)
    args = ap.parse_args()
    t0, ok, glob = time.time(), True, {}
    for name, fn, top in (('I4', check_cg, args.cg), ('I5', check_bernstein, args.small), ('L1', check_product, args.small)):
        if top >= 2:
            glob[name] = fn(top)
            print(f'{name} for d = 2..{top}: {"PASS" if glob[name] else "FAIL"}', flush=True)
            ok &= glob[name]
    if args.small >= 2:
        glob['K2'], worst = check_kappa_series(args.small)
        print(f'K2 for d = 2..{args.small} (64 Taylor coefficients, largest gap {worst:.1e}): '
              f'{"PASS" if glob["K2"] else "FAIL"}', flush=True)
        ok &= glob['K2']
    rows, keys = [], ('I1', 'I2', 'I3', 'H', 'K1', 'C1', 'C2', 'C3', 'C4', 'C5')
    for d in range(args.dmin, args.dmax + 1):
        r = check_d(d)
        rows.append(r)
        good = all(r[k] for k in keys)
        ok &= good
        if not good or d <= 5 or d % 25 == 0 or d == args.dmax:
            print(f"d={d:4d} 2j={d - 1:4d}: " + ' '.join(f'{k} {"ok" if r[k] else "FAIL"}' for k in keys)
                  + f" | max |D(x+1)/D(x)| = {r['max_ratio']:.6f} at x={r['max_ratio_at_x']} | {time.time() - t0:.0f}s",
                  flush=True)
    result = 'ALL PASS' if ok else 'FAILED'
    print(f'RESULT for d = {args.dmin}..{args.dmax}: {result}')
    if args.out:
        json.dump({'problem': 'PC-14342', 'range_d': [args.dmin, args.dmax], 'small_range': args.small,
                   'cg_range': args.cg, 'global_checks': glob, 'result': result, 'rows': rows},
                  open(args.out, 'w'), indent=0)
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
