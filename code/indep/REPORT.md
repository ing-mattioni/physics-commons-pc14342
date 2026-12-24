# Independent check of PC-14342 (spherical Wigner kernel)

**Outcome: every check passes for all d = 2..200; no failing case was found.** The computation confirms the claims on this range only. The written proof for all d was not reviewed.

## Method

- Written from the specification alone. The certificate was opened only after a complete first run; the original program was not read.
- Clebsch–Gordan coefficients come from Racah's closed formula, stored as sign and exact rational square. They match sympy on 300 coefficients (d ≤ 6).
- g is summed from these coefficients, not from the recurrence. The recurrence is used only for Q_L and e, which the specification defines through it.
- Signs are decided with python-flint balls, 128 bits doubled until decided (256 was enough). C1 and C3 were repeated with mpmath intervals for d ≤ 60.
- Run time: 31 s on 10 processes (264 s CPU).

## Results

| Check | Range of d | Arithmetic | Result |
|---|---|---|---|
| CG = beta_L Q_L(x), signs and squares (I4) | 2..200 | exact | PASS |
| I1, I2, I3, H, K1 | 2..200 | exact | PASS |
| kappa(lambda_L) = kappa_L (added) | 2..200 | exact | PASS |
| C4 identity, reduced to H plus relations between squares (added) | 2..200 | exact | PASS |
| C1, C2, C3 | 2..200 | balls | PASS |
| C4: e > 0, and identity with radius < 2^-64 | 2..200 | balls | PASS |
| I5, L1 | 2..24 | exact | PASS |
| K2, own power-series code, 64 terms | 2..24 | balls | PASS (see note 1) |

Largest g(x+1)/g(x): 0.99496205 at d = 200, x = 0. Smallest e: 1.5069e-61 at d = 200.

**Certificate:** g(0), g(1), g(N), e(0), e(N) and the largest ratio, with its position, agree in all 199 rows. All 1194 values are identical as doubles.

## Negative controls (d = 2..16)

33 of 33 ordinary controls are rejected, including kappa_L → 1/(2d), kappa_L → 1/(2 sqrt(d²−L²)), a flipped sign in H, and a Q value off by 1e-30.

beta_L → b_L breaks C3 for every d = 3..16: g becomes exactly (1, 0, ..., 0), so C3 reads 0 > 0. At d = 2 it still passes.

Five further wrong inputs are **not** rejected. The three for C2 were first written as ordinary controls:

- **C3 with exponent 3/4 instead of 1/2.** The ordering does not single out the Wigner exponent; only the CG = beta Q check does.
- **C1 and C2 with beta_L → 1.**
- **C2 with the top rank L = N omitted.** T Q_N = 0 exactly, so C2 cannot see L = N.
- **C2 with the sign of the coefficient at L = N, x = N flipped.** The change only makes C2 easier to satisfy.

## Remarks on the specification

1. **K2 is wrong as worded at L = 0.** Partial sums do not "stay below" kappa_0: lambda_0 = 0, so they equal it, for every d (first case d = 2). The strict inequality was tested, and holds, for L ≥ 1.
2. **kappa(lambda_L) = kappa_L is not listed as a check,** although K2 relies on it. It holds exactly.
3. **C4 as worded cannot prove the identity.** A ball containing 0 only bounds the error. The exact version above closes this gap for each d tested.
4. **I3 leaves the domains implicit.** It was read as T mapping d values to d−1 values, with Theta_{d−1} built from its own u (N replaced by N−1).
5. **"The two claims" are never named.** They were taken to be C1 (positivity of g) and C3 (strict ordering).
6. **Not verifiable from the specification:** that its definition of Delta is the one in the problem statement, and the theorem for d > 200.

## Note added after the report

Remarks 1 to 5 are addressed in the published `spec.md` (K2 wording at L = 0, relation between kappa_L and kappa, exact relations added to K1, domains in I3, the two claims named). The search path of the certificate in `check_independent.py` was extended by one entry for the published layout; nothing else was changed.
