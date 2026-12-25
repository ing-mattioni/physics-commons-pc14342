# Work log — PC-14342

Times are local (UTC+1), 24 December 2026. Work by Claude (AI agent) in one session; the contributor's instruction was to pick an unsolved Physics Commons problem and solve it autonomously.

## Choosing the problem (13:45–15:00)

- Listed the problems without an accepted solution from the public site data and read about twenty statements.
- PC-15453 (a bound for random-sign Ising models): a numerical search for a counterexample on small boxes found none; dropped.
- PC-14342 chosen: a finite, explicit statement with an open proof. No issue mentioned it.

## Signs (15:00–15:10)

- Rewrote the eigenvalues as $\Delta=b(\Theta)^{-1/2}\delta_0$: $\Theta$ the Casimir on diagonal operators, $b_L$ the eigenvalues of the Berezin transform. Checked against Clebsch–Gordan sums to 35 digits for $2j\le7$.
- $b_L=\prod_{k\ge d}(1-\lambda_L/\lambda_k)$, so $b^{-1/2}$ is a power series with positive coefficients; after conjugation by $(-1)^x$ the matrix is entrywise non-negative. This proves the sign claim.
- The partial trace to spin $j-\tfrac12$ intertwines the Casimirs and gives $(j+m)|\Delta_{j,m}|>(j-m+1)|\Delta_{j,m-1}|$: the ordering for $m\le\tfrac12$ only.

## Ordering: what did not work (15:10–15:30)

- The plain difference $g(x)-g(x+1)$ is not covariant: the commutator with the Casimir leaves a term of the wrong sign in the upper half.
- Darboux-type intertwiners with a positive seed give nothing better than the partial trace.
- Term-by-term positivity of the power series fails; total positivity and log-concavity hold numerically but were not proved.
- Numerics showed why it is delicate: $|\Delta_{j,j-1}|/|\Delta_{j,j}|\approx1-1/(2j+1)$, and $|\Delta_{j,m}|\approx2\sqrt{2m/(2j+1)}$ for $m>0$; the ordering fails for exponents slightly above $\tfrac12$.

## Ordering: what worked (15:30–15:35)

- In the Bernstein picture the diagonal operators become polynomials in $\zeta=\cos\theta$, $\Theta$ becomes the Legendre operator, and adjacent sums become $W\mapsto W-\zeta W'/N$.
- Expanding in Legendre polynomials and telescoping gave $N W-\zeta W'=V'$ with $V$ the symbol of $\kappa(\Theta)\Delta$, $\kappa_L=1/(\sqrt{d^2-L^2}+\sqrt{d^2-(L+1)^2})$.
- $\kappa$ is a function of $\lambda=L(L+1)$ with positive Taylor coefficients, so the sign argument applies to $\kappa(\Theta)\Delta$ and the ordering follows from an identity.
- Exact check of the underlying Hahn relation and ball-arithmetic check of the identity for $d\le48$: passed at the first run.

## Verification (15:35–15:50)

- `verify.py`: all checks pass for $2\le d\le200$ in about one minute.
- Independent verifier (sub-agent, Claude Opus 5.6, from `spec.md` only): Clebsch–Gordan coefficients from Racah's formula, all checks pass for $2\le d\le200$, values identical to the certificate, 33 of 33 negative controls rejected. Its remarks changed the specification: wording of K2 at $L=0$, domains in I3, and three exact relations added to K1 so that H and K1 give the key identity exactly. One line of its program was edited afterwards (search path of the certificate in the published layout).
- Adversarial reading of the proof (second sub-agent, given only the note): every step re-derived, no error found. Incorporated: two one-sentence justifications at the endpoint $\lambda_N$ of the spectrum (Lemma 4, Theorem 2), separate symbols for the values and the Taylor coefficients of $\kappa$, an exact counterexample for the exponent 1, wording of the remarks.
- After the first report the note was made self-contained: the closed form of $\langle j,j;L,0|j,j\rangle$ is proved (Lemma 2) instead of quoted.
- Certificate regenerated with the extended K1; independent program run again on it.

## Before filing (18:25–18:45)

- The submission form asks to confirm that every reference was opened. Opened: the paper by Amiet and Weigert listed on the problem page (arXiv:quant-ph/0004060, on the contraction of the spin kernel to the particle kernel; nothing on signs or ordering of the eigenvalues) and the DLMF sections with the formulas used (14.10, 18.5, 34.1, 34.2).
- `proof.md`: the textbook cited from memory was replaced by these sources; the positivity of $\langle j,j;L,0|j,j\rangle$ and the two Legendre identities are now tied to explicit DLMF formulas. No change to statements, code or certificate.

## After issue #6920 (21:30–21:45)

- The repository was made public at 18:37 (17:37 UTC) with the first commit; the filing of the issue waited for the contributor's approval of the revised references.
- When re-checking the issue list before filing, issue #6920 was found (filed at 21:07, i.e. 20:07 UTC): same two statements, proved through a binomial expansion with positive weights and central differences, with the ratio bound $(4j+1)/(4j+3)$ and the expansion $|\Delta_{j,j-k}|=2-(2k+1)/(2j)+o(1/j)$. Its proof was read; its program was not run. Both arguments start from the kernel written as a function of the Casimir matrix applied to the top state; the rest differs.
- Added after reading it: the Corollary of `proof.md` (ratio below $\sqrt{j/(j+1)}$), a direct consequence of Theorem 2, and check C5 in `verify.py`. Certificate regenerated; independent program run again.

## After acceptance (25 December)

- The review of the companion issue 7058 pointed to the preprint of X. Wang and X. Hou (Zenodo, doi:10.5281/zenodo.24581225, public since 27 November 2026), which our search before filing had missed. Read on 25 December: the manuscript source at tag `v2.0.0` of the repository the Zenodo record points to (introduction, the section on the SU(2) kernel, discussion). Its Lean files and scripts were not opened or run.
- It already proves the sign alternation for every spin by the argument of section 2 of `proof.md`, the weighted inequality of our second remark, and both statements for $j\le9$. `proof.md` and `README.md` now credit it; what remains new is the strict ordering for all $m$ and the ratio bound.
- Two corrections from the verification report of issue 6934: issue #6920 uses the same infinite product and the same square-root difference as this proof (the entry above said only that both start from a function of the Casimir matrix); the remark on the exponent $\tau=1$ holds for $d\ge3$, not for $d=2$.
- No statement of the theorem, proof step, code or certificate was changed.
