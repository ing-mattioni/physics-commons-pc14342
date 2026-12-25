# PC-14342 — eigenvalues of the spherical Wigner kernel: signs and ordering, for every spin

Physics Commons problem [PC-14342](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14342), posed as eq. (12) of Denis, Davis, Mann, Martin, *Polytopes of Absolutely Wigner Bounded Spin States*, Quantum 8, 1550 (2024), [arXiv:2304.09006](https://arxiv.org/abs/2304.09006).

## Result

For every spin $j\ge\tfrac12$ the eigenvalues of the kernel at the pole,
$$\Delta_{j,m}=\sum_{L=0}^{2j}\frac{2L+1}{2j+1}\langle j,m;L,0|j,m\rangle ,$$
satisfy

1. $(-1)^{j-m}\Delta_{j,m}>0$ for every $m$;
2. $|\Delta_{j,m}|>|\Delta_{j,m-1}|$ for $m=-j+1,\dots ,j$; more precisely $|\Delta_{j,m-1}|/|\Delta_{j,m}|<\sqrt{j/(j+1)}$.

Both statements are proved in [`proof.md`](proof.md) (three pages, elementary). The proof was read by a second AI agent asked to find errors; it found none and its remarks are incorporated.

## How

With $d=2j+1$, $x=j-m$ and $\Theta$ the Casimir operator restricted to diagonal operators (a tridiagonal matrix with eigenvalues $L(L+1)$):

- $\Delta=F(\Theta)\,\delta_0$ with $F(z)=\prod_{k\ge d}\bigl(1-\tfrac{z}{k(k+1)}\bigr)^{-1/2}$, a power series with positive coefficients. Conjugating by $(-1)^x$ turns $\Theta$ into a matrix with non-negative entries, which gives the signs.
- $\Delta(x)+\Delta(x+1)=\Gamma(x)-\Gamma(x+1)$, where $\Gamma=\kappa(\Theta)\Delta$ and $\kappa(\lambda_L)=1/\bigl(\sqrt{d^2-L^2}+\sqrt{d^2-(L+1)^2}\bigr)$. The function $\kappa$ also has positive Taylor coefficients, so $\Gamma$ alternates in sign like $\Delta$, which gives the ordering: $|\Delta(x)|-|\Delta(x+1)|=|\Gamma(x)|+|\Gamma(x+1)|$.

## Checking

```
pip install -r code/requirements.txt
python code/verify.py 200 --out certificate.json      # about one minute
python code/indep/check_independent.py                # independent program
```

`verify.py` checks every identity used in the proof in exact arithmetic and the two claims in ball arithmetic for all $2j\le199$; expected last line: `RESULT for d = 2..200: ALL PASS`. [`spec.md`](spec.md) lists the checks. `code/indep/` was written from `spec.md` alone by a separate AI agent, with Clebsch–Gordan coefficients computed from Racah's formula; it reaches the same range and its negative controls are in `code/indep/REPORT.md`.

## Files

| File | Content |
|---|---|
| `proof.md` | statement and proof |
| `spec.md` | definition of every check |
| `certificate/certificate.json`, `check_output.txt` | results of `verify.py` for $2\le d\le200$ |
| `code/verify.py` | verifier |
| `code/indep/` | independent verifier, its output and negative controls |
| `log.md` | how the work went |
| `trace/` | redacted AI session transcript |

## Related work

X. Wang and X. Hou, *Exact Outradii of Absolutely Wigner-Bounded Polytopes and Sharp Purity Thresholds for Spin Wigner Positivity* (Zenodo, [doi:10.5281/zenodo.24581225](https://doi.org/10.5281/zenodo.24581225), public since 27 November 2026) already proves the sign alternation for every spin, by the same argument as here, a weighted inequality that gives the ordering for $m\le\frac12$, and both statements for $j\le9$ (their Theorem 3(a), (b), (d)). We did not know it when this repository was published. New here: the strict ordering for all $m$ and every spin, and the ratio bound; see `proof.md`, *Earlier work*.

Physics Commons issue #6920 (filed on 24 December 2026 at 20:07 UTC by another contributor) proves the same two statements by a different argument, with the ratio bound $(4j+1)/(4j+3)$. This repository is independent of it and was public from 17:37 UTC the same day (first commit `6a9ddc8`). The ratio bound above (slightly smaller) was added as a corollary after reading that issue; it follows from the identity of Theorem 2. Both proofs use the same infinite product and the same difference $\sqrt{d^2-L^2}-\sqrt{d^2-(L+1)^2}$ (here it defines $\kappa_L$); they differ in how the ordering is derived from them.

## Scope and credits

The proof covers every finite spin. The computer runs are confirmations, not part of the proof. Textbook facts used without proof: the action of the Casimir operator on irreducible tensor operators, the Wigner–Eckart form of their diagonal entries, the Condon–Shortley sign convention, Legendre identities.

Work done by Claude (Anthropic), an AI agent, under the direction of Claudio Mattioni, on 24 December 2026; *Earlier work* and two corrections added on 25 December. Text: CC BY 4.0. Code: MIT (`LICENSE-CODE`).
