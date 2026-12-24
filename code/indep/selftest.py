"""Negative controls: every check must reject a deliberately wrong input.

Each control is run for d = 2..16.  It counts as REJECTED if the check fails for
at least one d; the first such d, the number of rejecting d and the reason are
printed.  The 'blind spots' are wrong inputs that pass unnoticed: they document
what a check cannot see.  Exit code 0 only if all baselines pass and every
ordinary control is rejected.
"""
import copy
import sys

from check_independent import (
    K2_TERMS, adaptive, arb, b_list, cg_table, chk_C1, chk_C2, chk_C3, chk_C4_exact,
    chk_C4_id, chk_H, chk_I1, chk_I2, chk_I3, chk_I5, chk_K1, chk_K2, chk_L1,
    chk_kappa_exact, chk_link, compare, ctx, e_from_def, find_certificate, fmpq,
    g_from_cg, kappa_series, kappa_spec, q_table, run_d)

DS = range(2, 17)
ctx.prec = 1024
DATA = {d: (cg_table(d), q_table(d), b_list(d)) for d in DS}


def ball(test):                       # adaptive precision for one check
    return adaptive(lambda: ({"r": test()},), top=2048)[0]["r"]


def g_weight(Q, w):                   # g with arbitrary weights w(L)
    d = len(Q)
    return [(-1) ** x * sum((w(L) * arb(Q[L][x]) for L in range(d)), arb(0)) / d
            for x in range(d)]


def g_power(d, num, den):             # beta_L -> b_L^(num/den)
    _, Q, b = DATA[d]
    return g_weight(Q, lambda L: (2 * L + 1) * (arb(b[L]) ** arb(fmpq(num, den))))


def bad_Q(d, L, x):                   # one value off by one part in 10^30
    Q = copy.deepcopy(DATA[d][1])
    Q[L][x] *= 1 + fmpq(1, 10 ** 30)
    return Q


def bad_CG(d, x=None):                # one sign flipped, L = N, x = N by default
    x = d - 1 if x is None else x
    C = copy.deepcopy(DATA[d][0])
    s, sq = C[d - 1][x]
    C[d - 1][x] = (-s, sq)
    return C


def c4(kappa):
    return lambda d: ball(lambda: chk_C4_id(
        g_from_cg(DATA[d][0]), e_from_def(*DATA[d][1:], kappa=kappa)))


def k2(part, **kw):
    def run(d):
        ctx.prec = 1024
        arg = {k: (v(d) if k == "coeffs" else v) for k, v in kw.items()}
        return next(r for k, r in chk_K2(d, **arg).items() if part in k)
    return run


def sq(b):
    return [v * v for v in b]


def alternating(d):
    return [(-1) ** n * v for n, v in enumerate(kappa_series(d, K2_TERMS))]


def k_2d(d, L):
    return arb(1) / (2 * d)


def k_oneroot(d, L):
    return 1 / (2 * arb(d * d - L * L).sqrt())


def k_rel20(d, L):
    return kappa_spec(d, L) * (1 + arb(10) ** -20)


def k_low25(d, L):
    return kappa_spec(d, L) * (1 - arb(10) ** -25)


BASE = [
    ("link CG = beta Q", lambda d: chk_link(*DATA[d])),
    ("I1", lambda d: chk_I1(DATA[d][1])),
    ("I2", lambda d: chk_I2(*DATA[d][1:])),
    ("I3", chk_I3), ("H", lambda d: chk_H(DATA[d][1])), ("K1", chk_K1),
    ("kappa exact", chk_kappa_exact), ("C4 exact", lambda d: chk_C4_exact(d, DATA[d][2])),
    ("C1", lambda d: ball(lambda: chk_C1(g_from_cg(DATA[d][0])))),
    ("C2", lambda d: ball(lambda: chk_C2(g_from_cg(DATA[d][0])))),
    ("C3", lambda d: ball(lambda: chk_C3(g_from_cg(DATA[d][0])))),
    ("C3 through g_power(1/2)", lambda d: ball(lambda: chk_C3(g_power(d, 1, 2)))),
    ("C4 identity", c4(kappa_spec)),
    ("I5", lambda d: chk_I5(DATA[d][1])), ("L1", lambda d: chk_L1(d, DATA[d][2])),
    ("K2 coefficients", k2("coefficients")), ("K2 below", k2("partial")),
    ("K2 agreement", k2("agreement")),
]

CONTROLS = [
    ("C4 identity: kappa_L -> 1/(2d)", c4(k_2d)),
    ("C4 identity: kappa_L -> 1/(2 sqrt(d^2-L^2))", c4(k_oneroot)),
    ("C4 identity: kappa_L (1 + 1e-20)", c4(k_rel20)),
    ("C4 identity: one CG sign flipped", lambda d: ball(lambda: chk_C4_id(
        g_from_cg(bad_CG(d)), e_from_def(*DATA[d][1:])))),
    ("C4 exact: beta_L -> b_L", lambda d: chk_C4_exact(d, sq(DATA[d][2]))),
    ("C3: beta_L -> b_L (exponent 1)", lambda d: ball(lambda: chk_C3(g_power(d, 1, 1)))),
    ("C3: beta_L -> 1 (exponent 0)", lambda d: ball(lambda: chk_C3(g_power(d, 0, 1)))),
    ("C3: exponent 9/20 instead of 1/2", lambda d: ball(lambda: chk_C3(g_power(d, 9, 20)))),
    ("C3: weight 2L+2 instead of 2L+1", lambda d: ball(lambda: chk_C3(g_weight(
        DATA[d][1], lambda L: (2 * L + 2) * arb(DATA[d][2][L]).sqrt())))),
    ("C1: factor (-1)^x omitted", lambda d: ball(lambda: chk_C1(
        [(-1) ** x * v for x, v in enumerate(g_from_cg(DATA[d][0]))]))),
    ("C1: top rank L = N omitted", lambda d: ball(lambda: chk_C1(g_weight(
        DATA[d][1], lambda L: (2 * L + 1) * arb(DATA[d][2][L]).sqrt() * (L < d - 1))))),
    ("C2: beta_L -> b_L", lambda d: ball(lambda: chk_C2(g_power(d, 1, 1)))),
    ("C2: one CG sign flipped (L=N, x=N-1)", lambda d: ball(lambda: chk_C2(
        g_from_cg(bad_CG(d, d - 2))))),
    ("C2: weight 2L+2 instead of 2L+1", lambda d: ball(lambda: chk_C2(g_weight(
        DATA[d][1], lambda L: (2 * L + 2) * arb(DATA[d][2][L]).sqrt())))),
    ("link: one CG sign flipped", lambda d: chk_link(bad_CG(d), *DATA[d][1:])),
    ("link: beta_L -> b_L", lambda d: chk_link(*DATA[d][:2], sq(DATA[d][2]))),
    ("link: one Q value off by 1e-30", lambda d: chk_link(
        DATA[d][0], bad_Q(d, d - 1, d - 1), DATA[d][2])),
    ("I1: one Q value off by 1e-30", lambda d: chk_I1(bad_Q(d, 1, d - 1))),
    ("I2: one Q value off by 1e-30", lambda d: chk_I2(bad_Q(d, 1, d - 1), DATA[d][2])),
    ("H: one Q value off by 1e-30", lambda d: chk_H(bad_Q(d, 1, 0))),
    ("H: sign of the Q_{L-1} term flipped", lambda d: chk_H(DATA[d][1], down=1)),
    ("I3: (x+1) -> (x+2) in T", lambda d: chk_I3(d, w=2)),
    ("K1: v -> v + 1", lambda d: chk_K1(d, vshift=1)),
    ("kappa exact: 4d^2 -> 5d^2", lambda d: chk_kappa_exact(d, four=5)),
    ("I5: P_L(1+2s)", lambda d: chk_I5(DATA[d][1], flip=True)),
    ("L1: (K+L+1)! -> (K+L)!", lambda d: chk_L1(d, DATA[d][2], off=0)),
    ("K2 coefficients: kappa(-lambda)", k2("coefficients", coeffs=alternating)),
    ("K2 below: kappa_L (1 - 1e-25)", k2("partial", kappa=k_low25)),
    ("K2 agreement: kappa_L (1 - 1e-25)", k2("agreement", kappa=k_low25)),
]

BLIND = [
    ("C3: exponent 3/4 instead of 1/2", lambda d: ball(lambda: chk_C3(g_power(d, 3, 4)))),
    ("C1: beta_L -> 1 (exponent 0)", lambda d: ball(lambda: chk_C1(g_power(d, 0, 1)))),
    # the next three were first written as ordinary controls and were NOT rejected
    ("C2: beta_L -> 1 (exponent 0)", lambda d: ball(lambda: chk_C2(g_power(d, 0, 1)))),
    ("C2: one CG sign flipped (L=N, x=N)", lambda d: ball(lambda: chk_C2(
        g_from_cg(bad_CG(d))))),
    ("C2: top rank L = N omitted (T Q_N = 0 exactly)", lambda d: ball(lambda: chk_C2(g_weight(
        DATA[d][1], lambda L: (2 * L + 1) * arb(DATA[d][2][L]).sqrt() * (L < d - 1))))),
]


def report(name, f):
    hits = [(d, r) for d in DS for r in [f(d)] if r]
    if not hits:
        print(f"  NOT REJECTED  {name}")
        return False
    r = hits[0][1]
    print(f"  REJECTED      {name}: {len(hits)}/{len(DS)} d; "
          f"{r if len(r) < 110 else r[:107] + '...'}")
    return True


def main():
    ok = True
    print("Baselines (unmodified input, must pass)")
    for name, f in BASE:
        r = next((v for v in map(f, DS) if v), None)
        print(f"  {'FAIL ' + r if r else 'PASS'}  {name}")
        ok &= not r
    print("Negative controls (must be rejected)")
    n = sum(report(*c) for c in CONTROLS)

    rows, cert = [(d, run_d(d)[2]) for d in DS], find_certificate()
    total = len(CONTROLS)
    if cert is None:
        print("  certificate controls not run: file not found")
        ok = False
    else:
        r = compare(rows, cert)[0]
        print(f"  baseline of the comparison: {'FAIL ' + r if r else 'PASS'}")
        ok &= not r
        for k in ("g0", "g_last", "e_last", "max_ratio"):
            c = copy.deepcopy(cert)
            c["rows"][5][k] *= 1 + 1e-11
            n += report(f"certificate: {k} off by 1e-11 at d=7",
                        lambda d: compare(rows, c)[0] if d == 7 else None)
            total += 1
    print("Blind spots (wrong inputs that the check does NOT reject; the three C2 ones were\n"
          "first written as ordinary controls and were found not to be rejected)")
    blind = sum(not report(*c) for c in BLIND)
    print("Exact statement behind 'beta_L -> b_L': (1/d) sum (2L+1) b_L Q_L(x) = 1 if x=0 else 0")
    exact = all(sum(((2 * L + 1) * b[L] * Q[L][x] for L in range(d)), fmpq(0)) == d * (x == 0)
                for d, (_, Q, b) in DATA.items() for x in range(d))
    print(f"  {'PASS' if exact else 'FAIL'}  d={DS[0]}..{DS[-1]}: so C3 is exactly false "
          "(0 > 0) for every d >= 3 there, and holds at d = 2")
    ok &= exact and n == total
    print(f"{n} of {total} ordinary controls rejected; {blind} further wrong inputs not "
          f"rejected (listed as blind spots)\nOVERALL: {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
