# Sign alternation and strict ordering of the eigenvalues of the spherical Wigner kernel

Physics Commons PC-14342. Source of the conjecture: Denis, Davis, Mann, Martin, *Polytopes of Absolutely Wigner Bounded Spin States*, Quantum 8, 1550 (2024), eq. (12).

## Statement

For a spin $j\ge 1/2$ let
$$\Delta_{j,m}=\sum_{L=0}^{2j}\frac{2L+1}{2j+1}\,\langle j,m;L,0\,|\,j,m\rangle ,\qquad m=-j,\dots ,j$$
(Condon–Shortley Clebsch–Gordan coefficients).

**Theorem.** For every $j$:

1. $(-1)^{j-m}\Delta_{j,m}>0$ for every $m$;
2. $|\Delta_{j,m}|>|\Delta_{j,m-1}|$ for $m=-j+1,\dots ,j$.

In particular the $2j+1$ eigenvalues are non-zero and pairwise distinct, $\Delta_{j,j}$ is the largest and $\Delta_{j,j-1}$ the smallest.

## Earlier work

The preprint [WH] of X. Wang and X. Hou (public since 27 November 2026), which we did not know when this note was written, already contains:

- claim 1 for every spin, by the same argument as section 2 below: the infinite product and a non-negative tridiagonal matrix ([WH], Theorem 3(a));
- the weighted inequality of the second remark of section 4, hence claim 2 for $m\le\frac12$ ([WH], Theorem 3(b));
- both claims for $j\le9$ ([WH], Theorem 3(d)).

New here: claim 2 for all $m$ and every spin (section 3) and the ratio bound. Claims 1 and 2 give the inequality $\Delta_{j,j-1}\le\Delta_{j,m}\le\Delta_{j,j}$, which [WH] leaves open for $j\ge\frac{19}{2}$. Of [WH] we read the manuscript, where the proofs are sketches backed by a Lean formalisation; we did not check that formalisation.

## 0. Notation

$d=2j+1$, $N=2j$, $x=j-m\in\{0,\dots ,N\}$, $\lambda_L=L(L+1)$,
$$b_L=\prod_{i=1}^{L}\frac{d-i}{d+i},\qquad \beta_L=\sqrt{b_L}\quad (0\le L\le N),\qquad \beta_L=0\ \text{ for } L<0 \text{ or } L>N .$$
Vectors are functions on $\{0,\dots ,N\}$; $\delta_0$ is the indicator of $x=0$; $S=\mathrm{diag}((-1)^x)$. We write $\Delta(x)=\Delta_{j,j-x}$ and $g(x)=(-1)^x\Delta(x)$. The claims are $g(x)>0$ and $g(x)>g(x+1)$.

$\Theta$ is the symmetric tridiagonal matrix
$$(\Theta p)(x)=u_x\,(p(x)-p(x+1))+u_{x-1}\,(p(x)-p(x-1)),\qquad u_x=(x+1)(N-x),\quad u_{-1}=u_N=0 ,$$
and $M=S\Theta S$, i.e. $M_{x,x}=u_x+u_{x-1}$, $M_{x,x+1}=M_{x+1,x}=u_x$: all entries of $M$ are non-negative and those next to the diagonal are positive.

$P_L$ are the Legendre polynomials, $P_{-1}=0$; a prime on $P_L$, $W$, $V$, $r$ is a derivative.

## 1. The kernel as a function of $\Theta$

**Fact 1.** For a diagonal operator $A=\sum_m p(j-m)\,|j,m\rangle\langle j,m|$ one has $\sum_a[J_a,[J_a,A]]=\mathrm{diag}(\Theta p)$ (direct computation with $J_\pm$: the coefficients are $(j+m)(j-m+1)=u_x$ and $(j-m)(j+m+1)=u_{x-1}$). The zero components $T_{L0}$ of the orthonormal irreducible tensor operators are diagonal, $\langle j,m|T_{L0}|j,m\rangle=\sqrt{\tfrac{2L+1}{d}}\langle j,m;L,0|j,m\rangle$ (Wigner–Eckart), and satisfy $\sum_a[J_a,[J_a,T_{L0}]]=\lambda_L T_{L0}$. Hence
$$t_L(x)=\sqrt{\tfrac{2L+1}{d}}\,\langle j,j-x;L,0\,|\,j,j-x\rangle ,\qquad L=0,\dots ,N,$$
is an orthonormal eigenbasis of $\Theta$ with $\Theta t_L=\lambda_L t_L$.

The first entry of an eigenvector of a tridiagonal matrix with non-zero entries next to the diagonal cannot vanish, and $\langle j,j;L,0|j,j\rangle\ge0$: in the explicit formula for the Clebsch–Gordan coefficients [DLMF (34.1.1), (34.2.4)] the sum reduces to its term $s=0$ when $m_1=j_1$, and the two sign factors cancel. So $t_L(0)>0$ and we put $Q_L=t_L/t_L(0)$, $Q_L(0)=1$ ($Q_L$ is a Hahn polynomial).

**Lemma 1 (Bernstein–Legendre).** With $B_x(s)=\binom Nx s^x(1-s)^{N-x}$,
$$\sum_{x=0}^{N}Q_L(x)\,B_x(s)=P_L(1-2s).$$

*Proof.* Let $\mathcal L=-\frac{d}{ds}\,s(1-s)\frac{d}{ds}$ (the Legendre operator in $\zeta=1-2s$). From $s(1-s)B_x'=(x-Ns)B_x$ one gets
$\mathcal L B_x=u_x(B_x-B_{x+1})+u_{x-1}(B_x-B_{x-1})$; since $\Theta$ is symmetric, the map $\mathcal B:p\mapsto\sum_xp(x)B_x$ satisfies $\mathcal B\Theta=\mathcal L\mathcal B$. So $\mathcal BQ_L$ is a polynomial eigenfunction of $\mathcal L$ with eigenvalue $\lambda_L$, i.e. a multiple of $P_L(1-2s)$, and $(\mathcal BQ_L)(0)=Q_L(0)=1=P_L(1)$. $\square$

**Lemma 2 (stretched coefficient).** $\langle j,j;L,0|j,j\rangle=\beta_L$, i.e. $t_L(0)^2=(2L+1)\,b_L/d$ and $\sum_xQ_L(x)^2=\dfrac{d}{(2L+1)\,b_L}$.

*Proof.* Let $c(x)=\int_0^1B_x(s)\,P_L(1-2s)\,ds$. Since $\mathcal L$ is symmetric for $\int_0^1$ on polynomials, $(\Theta c)(x)=\int_0^1(\mathcal LB_x)P_L=\int_0^1B_x\,\mathcal LP_L=\lambda_Lc(x)$, so $c=c(0)\,Q_L$. By Rodrigues' formula [DLMF (18.5.5)] and $L$ integrations by parts, $c(0)=\int_0^1(1-s)^NP_L(1-2s)\,ds=\dfrac{N!^2}{(N-L)!\,(N+L+1)!}=\dfrac{b_L}{d}$. By Lemma 1, $\sum_xQ_L(x)c(x)=\int_0^1P_L(1-2s)^2ds=\frac1{2L+1}$. Hence $\sum_xQ_L(x)^2=\frac{d}{(2L+1)b_L}$, and $t_L(0)=\bigl(\sum_xQ_L(x)^2\bigr)^{-1/2}$. $\square$

Then
$$\Delta=\sum_L\sqrt{\tfrac{2L+1}{d}}\,t_L=\sum_L b_L^{-1/2}\,t_L(0)\,t_L=F(\Theta)\,\delta_0,\qquad F(\lambda_L)=b_L^{-1/2}, \tag{1}$$
and $\Delta(x)=\frac1d\sum_L(2L+1)\beta_L Q_L(x)$.

**Lemma 3.** $b_L=\prod_{k\ge d}\bigl(1-\lambda_L/\lambda_k\bigr)$. Consequently $F(z)=\prod_{k\ge d}(1-z/\lambda_k)^{-1/2}=\sum_n c_nz^n$ with all $c_n>0$ and radius of convergence $\lambda_d=d(d+1)>\lambda_N$.

*Proof.* $1-\lambda_L/\lambda_k=\frac{(k-L)(k+L+1)}{k(k+1)}$, so
$\prod_{k=d}^{n}(1-\lambda_L/\lambda_k)=b_L\cdot\frac{(n-L)!\,(n+L+1)!}{n!\,(n+1)!}\to b_L$ as $n\to\infty$. Moreover $\log F(z)=\sum_{n\ge1}\frac{z^n}{2n}\sum_{k\ge d}\lambda_k^{-n}$ has positive coefficients, hence so does $F$. $\square$

## 2. Signs

**Theorem 1.** $g(x)>0$ for all $x$.

*Proof.* By (1) and Lemma 3, $g=S\,F(\Theta)\,\delta_0=F(M)\,\delta_0=\sum_n c_nM^n\delta_0$; the series converges because the spectrum of $M$ is $\{\lambda_0,\dots ,\lambda_N\}$. Every $(M^n)_{x,0}$ is $\ge0$ and $(M^x)_{x,0}=u_0u_1\cdots u_{x-1}>0$. $\square$

## 3. Ordering

**Proposition (key identity).** Let
$$\kappa_L=\frac{1}{\sqrt{d^2-L^2}+\sqrt{d^2-(L+1)^2}},\qquad \Gamma(x)=\frac1d\sum_{L=0}^{N}(2L+1)\,\beta_L\,\kappa_L\,Q_L(x).$$
Then, for $x=0,\dots ,N-1$,
$$\Delta(x)+\Delta(x+1)=\Gamma(x)-\Gamma(x+1). \tag{2}$$

*Proof.* Let $W=\mathcal B\Delta=\frac1d\sum_L(2L+1)\beta_LP_L(\zeta)$ and $V=\mathcal B\Gamma=\frac1d\sum_L(2L+1)\beta_L\kappa_LP_L(\zeta)$ (Lemma 1). For $p=\sum_xc_xB_x$ the elementary Bernstein relations
$p'(s)=N\sum_x(c_{x+1}-c_x)B^{N-1}_x$ and $p=\sum_x[(1-s)c_x+sc_{x+1}]B^{N-1}_x$ give
$\sum_x(c_x+c_{x+1})B^{N-1}_x=2p+(1-2s)p'(s)/N$. Since the $B^{N-1}_x$ are a basis and $d/ds=-2\,d/d\zeta$, (2) is equivalent to
$$N\,W-\zeta\,W'=V' \qquad(\text{derivatives in }\zeta). \tag{3}$$
Using $\zeta P_L'=LP_L+P_{L-1}'$ and $(2L+1)P_L=P_{L+1}'-P_{L-1}'$ (valid for $L\ge0$ with $P_{-1}=0$; both follow in two lines from the recurrences [DLMF (14.10.3)–(14.10.5)] with $\mu=0$),
$$d\,(NW-\zeta W')=\sum_{L=0}^{N}\beta_L\bigl[(N-L)P_{L+1}'-(N+L+1)P_{L-1}'\bigr]=\frac{d}{d\zeta}\sum_{k=1}^{N+1}\bigl[(d-k)\beta_{k-1}-(d+k+1)\beta_{k+1}\bigr]P_k$$
(the terms with $P_{-1}'=P_0'=0$ drop out). From $b_k=b_{k-1}\frac{d-k}{d+k}$: $(d-k)\beta_{k-1}=\sqrt{d^2-k^2}\,\beta_k$ and $(d+k+1)\beta_{k+1}=\sqrt{d^2-(k+1)^2}\,\beta_k$, so the bracket equals $\beta_k\bigl(\sqrt{d^2-k^2}-\sqrt{d^2-(k+1)^2}\bigr)=(2k+1)\beta_k\kappa_k$ for $1\le k\le N$, and vanishes for $k=N+1$. This is $d\,V'$. $\square$

**Lemma 4.** $\kappa_L=\kappa(\lambda_L)$ for
$$\kappa(\lambda)=\frac{r}{\sqrt{4d^2-r^2}},\qquad r(\lambda)=\sqrt{\lambda_d-\lambda}-\sqrt{\lambda_{d-1}-\lambda},$$
and $\kappa(\lambda)=\sum_nk_n\lambda^n$ with all $k_n>0$, convergent for $|\lambda|\le\lambda_{d-1}=\lambda_N$.

*Proof.* Put $A=d^2-L^2$, $B=d^2-(L+1)^2$, $v=d^2-\lambda_L$. Then $A+B=2v-1$ and $AB=v^2-d^2=(\lambda_d-\lambda_L)(\lambda_{d-1}-\lambda_L)$, so $(\sqrt A+\sqrt B)^2=2v-1+2\sqrt{v^2-d^2}$, while $r^2=2v-2\sqrt{v^2-d^2}=4d^2/(2v+2\sqrt{v^2-d^2})$. Hence $(\sqrt A+\sqrt B)^2=4d^2/r^2-1$, which is the first claim.

For the second: $r'=\dfrac{r}{2\sqrt{(\lambda_d-\lambda)(\lambda_{d-1}-\lambda)}}$, and $(c-\lambda)^{-1/2}$ has positive Taylor coefficients, so $r=r(0)\exp\!\int_0^\lambda\!\frac{dt}{2\sqrt{(\lambda_d-t)(\lambda_{d-1}-t)}}$ has positive coefficients ($r(0)>0$) and radius $\lambda_{d-1}$. So does $r^2$, and $|r(z)^2|\le r(|z|)^2\le r(\lambda_{d-1})^2=2d$ for $|z|<\lambda_{d-1}$. Therefore $\kappa=\frac{r}{2d}\bigl(1-\frac{r^2}{4d^2}\bigr)^{-1/2}$ is analytic in that disc and, being a composition of series with positive coefficients ($r^2/4d^2\le1/(2d)<1$), has positive coefficients. At the endpoint $\lambda_{d-1}$ the terms are non-negative and $\kappa(\lambda)$ increases to the finite value $1/\sqrt{2d-1}=\kappa(\lambda_N)$, so the series converges there to that value (monotone convergence). $\square$

**Theorem 2.** For $x=0,\dots ,N-1$,
$$g(x)-g(x+1)=e(x)+e(x+1),\qquad e=(F\kappa)(M)\,\delta_0,\qquad e(x)>0 .$$

*Proof.* $\Gamma=\sum_L\kappa(\lambda_L)F(\lambda_L)\,t_L(0)\,t_L=(F\kappa)(\Theta)\delta_0$, so $e:=S\Gamma=(F\kappa)(M)\delta_0$. Let $F\kappa=\sum_na_nz^n$; then $a_n\ge c_nk_0>0$. At $\lambda_N$ both series converge absolutely ($F$ because $\lambda_N<\lambda_d$, $\kappa$ by Lemma 4), so their Cauchy product converges there to $F(\lambda_N)\kappa(\lambda_N)$; as $M$ is symmetric with spectrum in $[0,\lambda_N]$, $\sum_na_nM^n$ converges to $(F\kappa)(M)$. As in Theorem 1, $e(x)\ge a_x(M^x)_{x,0}>0$. Multiplying (2) by $(-1)^x$ gives the identity. $\square$

Theorems 1 and 2 are the two claims of the conjecture.

**Corollary (ratio bound).** For $m=-j+1,\dots ,j$,
$$\frac{|\Delta_{j,m-1}|}{|\Delta_{j,m}|}<\sqrt{\frac{d-1}{d+1}}=\sqrt{\frac{j}{j+1}} .$$

*Proof.* $e=\kappa(M)\,g$ and $\kappa(M)=\sum_nk_nM^n$ with $k_n>0$; since $g>0$ and $M$ has positive diagonal, $e(x)>k_0\,g(x)$ for every $x$, where $k_0=\kappa(0)=1/(d+\sqrt{d^2-1})$. Theorem 2 gives $g(x)-g(x+1)>k_0\,(g(x)+g(x+1))$, i.e. $g(x+1)/g(x)<(1-k_0)/(1+k_0)=\sqrt{(d-1)/(d+1)}$. $\square$

## 4. Remarks

- *Identity (2) on the grid.* Term by term in $\beta_L$, (2) is the relation $(2L+1)[Q_L(x)+Q_L(x+1)]=(d-L-1)[Q_{L+1}(x)-Q_{L+1}(x+1)]-(d+L)[Q_{L-1}(x)-Q_{L-1}(x+1)]$ for $0\le x\le N-1$, with $Q_{-1}=0$ and no $Q_{N+1}$ term (its coefficient is 0).
- *Weighted ordering.* $(Tp)(x)=(N-x)p(x)+(x+1)p(x+1)$, $x=0,\dots ,N-1$ (partial trace to spin $j-\tfrac12$) satisfies $T\Theta_d=\Theta_{d-1}T$ (direct computation) and $T\delta_0=N\delta_0$. With the same $F$ (its radius $\lambda_d$ exceeds the spectrum of $\Theta_{d-1}$), $ST\Delta=N\,F(M_{d-1})\delta_0>0$: $(j+m)\,|\Delta_{j,m}|>(j-m+1)\,|\Delta_{j,m-1}|$, stronger than claim 2 for $m\le0$. This inequality is [WH], Theorem 3(b).
- *The exponent $\tfrac12$ matters.* $b_L$ are the eigenvalues of the Berezin transform. For $\Delta^{(\tau)}=b(\Theta)^{-\tau}\delta_0$ the proof of the signs works for every $\tau>0$, the ordering does not: for $\tau=1$, $|\Delta^{(1)}(0)|=d$ and $|\Delta^{(1)}(1)|=d(d-1)/2$, so it fails for every $d\ge3$.
- *Size (numerical observation).* $|\Delta_{j,j-1}|/|\Delta_{j,j}|\approx1-1/(2j+1)$ as $j\to\infty$: the ordering is a finite-size effect, consistent with the planar limit, where the moduli at fixed $j-m$ tend to 2.

## 5. What was checked by computer

`verify.py` (exact rational and ball arithmetic) checks, for every $2j\le199$: the eigen-equation $\Theta Q_L=\lambda_LQ_L$ and Lemma 2; the grid form of identity (2); the algebra of Lemma 4; the two claims; $e>0$ and the identity of Theorem 2; the ratio bound of the Corollary. On smaller ranges: agreement with Clebsch–Gordan coefficients, Lemma 1, Lemma 3, positivity of 64 Taylor coefficients of $\kappa$. An independent program repeats the checks with Clebsch–Gordan coefficients from Racah's formula. See `spec.md`. The proof above does not depend on these runs.

## References

- J. Denis, J. Davis, R. B. Mann, J. Martin, Quantum 8, 1550 (2024), arXiv:2304.09006: the eigenvalues, eq. (8), and the conjecture, eq. (12).
- [WH] X. Wang and X. Hou, *Exact Outradii of Absolutely Wigner-Bounded Polytopes and Sharp Purity Thresholds for Spin Wigner Positivity*, Zenodo, https://doi.org/10.5281/zenodo.24581225 (version 2.0.0, 27 November 2026): Theorem 3. Read: the manuscript source at tag `v2.0.0` of github.com/vexpaer/spin-wigner-purity-bounds, the repository the Zenodo record points to.
- NIST Digital Library of Mathematical Functions (DLMF), https://dlmf.nist.gov/: §14.10 (recurrences of Legendre functions), §18.5 (Rodrigues formulas), §34.1 and §34.2 (Clebsch–Gordan coefficients and $3j$ symbols).

Fact 1 is the textbook description of irreducible tensor operators (Wigner–Eckart theorem); no source is cited for it.

The link between Bernstein coefficients of Legendre polynomials and Hahn (discrete Chebyshev) polynomials in Lemma 1 is classical; it is proved here to keep the note self-contained.
