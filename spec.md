# Verification specification — PC-14342

Everything a checker needs to re-implement the tests without reading `verify.py`.

## Objects

For an integer $d\ge2$ (spin $j=(d-1)/2$), $N=d-1$, $x=0,\dots ,N$ (with $m=j-x$), $L=0,\dots ,N$:

- $\lambda_L=L(L+1)$, $u_x=(x+1)(N-x)$ for $0\le x\le N-1$, $u_{-1}=u_N=0$.
- $b_L=\prod_{i=1}^{L}\frac{d-i}{d+i}$, $\beta_L=\sqrt{b_L}$.
- $Q_L(x)$: the rational numbers defined by $Q_L(0)=1$ and
  $u_x\,(Q_L(x)-Q_L(x+1))+u_{x-1}\,(Q_L(x)-Q_L(x-1))=\lambda_LQ_L(x)$ for $x=0,\dots ,N-1$.
- $\kappa_L=1/\bigl(\sqrt{d^2-L^2}+\sqrt{d^2-(L+1)^2}\bigr)$.
- $\Delta(x)=\frac1d\sum_L(2L+1)\beta_LQ_L(x)$, $g(x)=(-1)^x\Delta(x)$.
- $e(x)=(-1)^x\frac1d\sum_L(2L+1)\beta_L\kappa_LQ_L(x)$.

Claimed link with the problem statement: $\Delta(x)=\Delta_{j,j-x}=\sum_L\frac{2L+1}{2j+1}\langle j,j-x;L,0|j,j-x\rangle$, because $\langle j,j-x;L,0|j,j-x\rangle=\beta_LQ_L(x)$.

Small case for orientation, $d=2$: $\Delta=\bigl(\tfrac{1+\sqrt3}{2},\tfrac{1-\sqrt3}{2}\bigr)$, $e=\bigl(\tfrac{3-\sqrt3}{2},\tfrac{\sqrt3-1}{2}\bigr)$, $g(0)-g(1)=1=e(0)+e(1)$.

## Checks

Exact (rational arithmetic), every $d$ in the range:

| Id | Statement |
|---|---|
| I1 | the equation defining $Q_L$ also holds at $x=N$ |
| I2 | $\sum_xQ_L(x)^2=\dfrac{d}{(2L+1)\,b_L}$ |
| I3 | $T\Theta_d=\Theta_{d-1}T$ as $(d-1)\times d$ matrices: $(Tp)(x)=(N-x)p(x)+(x+1)p(x+1)$ for $x=0,\dots ,N-1$; $\Theta_n$ is the $n\times n$ tridiagonal matrix with diagonal $u_x+u_{x-1}$ and off-diagonal $-u_x$, built with $u_x=(x+1)(n-1-x)$ |
| H | $(2L+1)[Q_L(x)+Q_L(x+1)]=(d-L-1)[Q_{L+1}(x)-Q_{L+1}(x+1)]-(d+L)[Q_{L-1}(x)-Q_{L-1}(x+1)]$ for $0\le L\le N$, $0\le x\le N-1$ (terms with $Q_{-1}$, $Q_{N+1}$ dropped) |
| K1 | with $A=d^2-L^2$, $B=d^2-(L+1)^2$, $v=d^2-\lambda_L$: $A+B=2v-1$, $AB=v^2-d^2$, $A-B=2L+1$, $v-d=(d-L-1)(d+L)$, $v+d=(d-L)(d+L+1)$, $b_{L-1}(d-L)^2=b_LA$ ($L\ge1$), $b_{L+1}(d+L+1)^2=b_LB$ ($L\le N-1$) |

Certified (interval or ball arithmetic; a test passes only if the sign is decided), every $d$ in the range:

| Id | Statement |
|---|---|
| C1 | $g(x)>0$ for all $x$ (first claim of the theorem) |
| C2 | $(N-x)\,g(x)>(x+1)\,g(x+1)$ |
| C3 | $g(x)>g(x+1)$ (second claim of the theorem) |
| C4 | $e(x)>0$ for all $x$, and $g(x)-g(x+1)-e(x)-e(x+1)$ is an interval containing 0 of radius below $2^{-64}$ |
| C5 | $g(x+1)<\sqrt{(d-1)/(d+1)}\;g(x)$ (corollary; not in the independent program) |

Smaller ranges:

| Id | Statement | Range in the certificate |
|---|---|---|
| I4 | $\langle j,j-x;L,0\,|\,j,j-x\rangle=\beta_LQ_L(x)$ exactly, against an independent implementation of Clebsch–Gordan coefficients | $d\le8$ |
| I5 | $\sum_xQ_L(x)\binom Nxs^x(1-s)^{N-x}=P_L(1-2s)$ as polynomials | $d\le24$ |
| L1 | $\prod_{k=d}^{K}\bigl(1-\frac{\lambda_L}{\lambda_k}\bigr)=b_L\frac{(K-L)!\,(K+L+1)!}{K!\,(K+1)!}$ for $K=d,\dots ,d+11$ | $d\le24$ |
| K2 | the first 64 Taylor coefficients at $\lambda=0$ of $\kappa(\lambda)=r/\sqrt{4d^2-r^2}$, $r=\sqrt{d(d+1)-\lambda}-\sqrt{d(d-1)-\lambda}$, are positive; their partial sums at $\lambda_L$ do not exceed $\kappa_L$ (they equal it at $L=0$) and agree with it within $10^{-30}$ when $4\lambda_L\le d(d-1)$ | $d\le24$ |

## Certificate

`certificate.json`: range, global checks, and one row per $d$ with the outcome of every check, the working precision, $\max_x g(x+1)/g(x)$ (upper bound) and its position, and floating-point values of $g(0)$, $g(1)$, $g(N)$, $e(0)$, $e(N)$ for comparison.

Range certified: $2\le d\le200$ (all spins up to $j=199/2$).

## What the computation does not prove

- The theorem for all spins rests on the written proof (`proof.md`). The runs confirm each identity used in it and the two claims on the certified range.
- H and K1 together give the identity of C4 exactly, term by term in $\beta_L$: $(2L+1)\kappa_L=\sqrt A-\sqrt B$, $\sqrt A\,\beta_L=(d-L)\beta_{L-1}$, $\sqrt B\,\beta_L=(d+L+1)\beta_{L+1}$. C4 is the numerical counterpart.
- K1 also gives $\kappa_L=\kappa(\lambda_L)$ for the function $\kappa$ of K2: $(\sqrt A+\sqrt B)^2=2v-1+2\sqrt{v^2-d^2}=4d^2/r^2-1$.
- C1–C3 alone do not single out the kernel (they also pass with some wrong weights, see `code/indep/REPORT.md`). The link with the problem statement is I4: $\langle j,j-x;L,0|j,j-x\rangle=\beta_LQ_L(x)$, checked by the independent program for all $d\le200$ from Racah's formula.
