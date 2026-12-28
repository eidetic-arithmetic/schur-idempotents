# Strict positivity of the corrected shunt cost

Jason Gray and Nick Etz · Research note with AI assistance from OpenAI Codex

Adding a positive constant to the dual metric and subtracting the
corresponding log determinant changes the sign of the pure shunt
cost. The gain is strict, at arbitrary amplitudes and spacings,
even with the Green function of the **variable** unshunted line.
Two terms coupling the shunts to the other variables remain in the
trial. Below we give them exactly.

## An inequality for a grounded Markov covariance

Use a stationary sequence $0<H_i\le1/4$ bounded away from zero and
a bounded nonnegative stationary diagonal $\zeta$. Define $M$ by
$$
 M_{ij}=M_{ji}=\exp(-H_i-\dots-H_{j-1})\quad(i\le j),\qquad
 Z=M^{-1},\quad M'=(Z+\zeta)^{-1},\quad C=\sqrt\zeta M\sqrt\zeta .
$$
Write $\tau$ for the expected central diagonal and $L(x)=x-1-\log x$.
Use the [same-price bare comparison](ray-diagonal.md) at
$t_*\le t\le1.2751590669$, with $h=-\frac12\log q$,
$\omega=\frac12\coth h$, $b=B_{00}$, $g=t-b$, $A=X_0$, $B=Y_0$.
As in [the shared trial](ray-pure.md#the-shared-trial),
$Q_n=e^{nh} A_{0n}$, $(G_0)_n=e^{nh}B_{0n}$, $V=\operatorname{sym}Q$,
$M_0$ has constant step $h$ and $Z_0=M_0^{-1}=\omega Q^*Q$.
For $\alpha>0$ and real $\ell$ put
$$
 W=V+\alpha I,\qquad U=W^{-1},\qquad
 N_0=(G_0-\ell U)W(G_0-\ell U)^*
 =\ell^2 U-(2\ell-1)\operatorname{sym}G_0+\alpha\omega M_0 .
$$

**Theorem.** For each of the triples
$(\alpha,\ell,\delta)=(.08,1.23,.013),(.10,1.25,.031),(.12,1.33,.043)$,
$$
\begin{aligned}
 \mathcal P
 &:=\alpha\omega\{\tau L(I+C)-\mathbb E L(1+\zeta_i/\omega)\}
                  -\tau M'\zeta N_0\zeta\\
 &\ge \delta\,\mathbb E[\zeta_i^2 M'_{ii}]
            +\alpha\omega\,\mathbb E f(\zeta_i),                         \tag{1}\\
 f(x)&=L(1+x)-L(1+x/\omega)-\tfrac12(1-\omega^{-2})\,x^2/(1+x).
\end{aligned}
$$
Here $f$ is strictly positive on $(0,\infty)$, cubic at zero and
asymptotically linear with positive slope. No equation for the
slopes or the shunts is required.

**Proof.** Put $v=\alpha\omega(1-\omega^{-2})/2$. The derivative of
$(1+x)^3 f''(x)$ is $(1-r)^2(1+2r)$ for $r=(1+x)/(\omega+x)$.
The first three Taylor coefficients of $f$ vanish at zero and
$f'(\infty)=(1-\omega^{-1})^2/2$. Apply scalar Jensen in each
diagonal spectral measure of $C$, first to $L(1+x/\omega)$ and then
to $f(x)$. Since $C_{ii}=\zeta_i$ and
$\tau C^2(I+C)^{-1}=\tau M'\zeta M\zeta$, we get
$$
 \mathcal P\ge
 \tau M'\zeta (vM-N_0)\zeta+\alpha\omega\,\mathbb E f(\zeta_i).
$$

Grounding decreases the correlation, so
$0<M'_{ij}\le M_{ij}\sqrt{M'_{ii}M'_{jj}}$.
Indeed start with $M$ and add one diagonal ground at a time.
The Markov identity $K_{ik}K_{kj}=K_{ij}K_{kk}$ for $i\le k\le j$
persists for each covariance $K$ by the rank-one inverse formula.
For a ground increasing at $k$ the derivative of the log correlation
of $i,j$ is
$$
 -K_{ik}K_{kj}/K_{ij}+\tfrac12(K_{ik}^2/K_{ii}+K_{jk}^2/K_{jj})\le0.
$$
For $k$ between the endpoints use Cauchy on both squares.
Outside, the first quotient equals the larger of the two squares
with their denominators, by the Markov identity. Pass to the limit
by strong convergence of the inverses, uniformly bounded by $\|M\|$.
Positivity also follows by the geometric expansion for the inverse
of the irreducible tridiagonal $Z+\zeta$ with negative off-diagonals.

Consequently a displacement $n\ge1$ can cost at most
$c_n\,\mathbb E[\zeta_i^2 M'_{ii}]$ by Cauchy and stationarity, where
$$
 c_n=\max_{e^{-n/4}\le r\le1} r(N_{0,n}-vr)_+ .
$$
The two orientations give the sufficient scalar condition
$$
                  v-N_{0,0}-2\sum_{n\ge1}c_n\ge\delta.                   \tag{2}
$$
It is verified [below](#the-bare-coefficients), proving (1).

## Where the cost occurs

Now assume the [stationary profile equations](ray-charge.md), with
$R_i=\sum_{j<i}1/w_j$, $H_i=\frac12\log(R_{i+1}/R_i)$,
$\zeta_i=R_i z_i$, $d_i=R_i p_i$, $d_i^-=d_i-\zeta_i$,
$G=R^{-1/2}YR^{1/2}$. In particular $d^-$ is bounded away from
zero by the [edge shares](ray-shares.md), $G^*(Z+\zeta)G=RP$,
and $\zeta_i Y_{ii}=t\zeta_i$.
For bounded stationary real trials $F$ set
$$
\begin{aligned}
 \mathcal B(Z,d,F)={}&2\tau F G^*-\tau Z^{-1} F U F^*
      -t\mathbb E d_i-2\alpha\omega\,\tau A(Y-B)\\
 &-\alpha\omega\{1+\tau\log Z-\tau\log Z_0+\mathbb E L(d_i/\omega)\}.
\end{aligned}
$$
Keep $Y,G$ fixed when changing the three displayed arguments.
Write $\widehat G=M F U$, $N=(\widehat G-\ell U)W(\widehat G-\ell U)^*$,
$K=\zeta-\zeta M'\zeta\succeq0$, $D=A^{1/2}YA^{1/2}$. Then
$$
\begin{aligned}
 0 &\ge \mathcal B(Z+\zeta,d,F+\ell\zeta)+2\alpha\omega\,\tau L(D)\\
   &= \mathcal B(Z,d^-,F)+2\alpha\omega\,\tau L(D)
       +(2\ell-1)g\,\mathbb E\zeta_i+\mathcal P\\
   &\quad+\tau K(N-N_0)
       +\alpha\omega\,\mathbb E\log\frac{1+\zeta_i/d_i^-}{1+\zeta_i/\omega}.
                                                                         \tag{3}
\end{aligned}
$$
In particular $F=Z_0G_0 W$ at the bare reference gives equality
there. The last line is the full mixed correction to (1).

**Derivation.** The [finite-window determinant identity](ray-cuts.md#the-two-evaluations-of-the-determinant)
gives
$$
 2\tau\log D=\mathbb E\log(d_i/\omega)-\tau\log(Z+\zeta)+\tau\log Z_0 .
$$
Indeed congruence by $\sqrt R$ in each window adds the same
$\sum\log R_i$ to the two log determinants. Compressions of $Z+\zeta$
are uniformly positive and bounded, so normalized expected log
determinants converge by polynomial approximation. Trace logs of
positive congruences add by differentiation on the positive cone
and cyclicity. Also
$$
 \tau\log(Z+\zeta)-\tau\log Z=\tau\log(I+C),\qquad
 \tau\log Z=\mathbb E\log(\tfrac12\coth H_i+\tfrac12).
$$
For the second equality use $\det M_I=\prod_{i,i+1\in I}(1-e^{-2H_i})$
on finite intervals and the same approximation. The first line of
(3) follows by completing the square at $G$ with metric $Z+\zeta,W$,
whose cost is $(t+\alpha)\mathbb E d_i$, and substituting the
determinant identity. Explicitly, with $Z'=Z+\zeta$,
$$
 1+\tau\log Z'-\tau\log Z_0+\mathbb E L(d_i/\omega)
      +2\tau A(Y-B)-2\tau L(D)=\mathbb E d_i/\omega .
$$
The constant $1$ in the braces normalizes the bare value to zero.
It was missing in the first version and cancels in the increment.

For the change of trial use $M'=M-MKM$, $M'\zeta=MK$. They give
$$
 \tau M'(F+\ell\zeta)U(F+\ell\zeta)^*-\tau MFUF^*
             =\ell^2\tau\zeta U-\tau K N .
$$
Insert $K=\zeta-\zeta M'\zeta$ in $\tau K N_0$ and use
$N_{0,0}=\ell^2 U_0-(2\ell-1)b+\alpha\omega$. The two log changes
now give (3). This argument needs neither a ceiling for inactive
prices nor an entrance condition.

The open sign in (3) involves the unshunted trial and the last line
together. In particular the positive term
$\tau K(\widehat G-G_0)W(\widehat G-G_0)^*$ inside the last line can
be retained when estimating its cross term. Dropping the whole
last line would require a separate justification.

## The bare coefficients

Run `python3 -B ray-shunt-entropy.py` in this folder.
The [scalar checker](ray-shunt-entropy.py) gives lower bounds in
millionths $13534,31056,43738$ for (2). Here are details making its
rounding and truncation reproducible.

Cover $s=\sqrt q$ by $40$ cells of width $.0001$ in $[.873,.877]$
and use $1.275\le t\le1.27516$. For $n\ge1$,
$$
 -V_n=\frac{t(1-s^2)^2s^{3n-2}(1+s^{2n})}
                 {2(1-s^{4n-2})(1-s^{4n+2})},\quad
 (\operatorname{sym} G_0)_n=\frac{t(s^n+s^{-n})}4
                  \sum_{j\ge n}\frac{s^{2j}(1-s^2)}{1-s^{4j+2}} .
$$
The second formula includes $n=0$. Each summand increases in $s$
as $\sinh h/\sinh((2j+1)h)$. The first coefficient also increases
since it equals
$t\cosh(nh)\sinh^2 h/(\sinh((2n-1)h)\sinh((2n+1)h))$.
To see monotonicity divide the last hyperbolic sine by $\cosh(nh)$
using the addition formula at $(n+1)h+nh$, then divide by $\sinh h$.
Round the first coefficients up at the upper endpoint and the
summands in the second down at the lower endpoint, with the smaller
cosh multiplier. Use units of $10^{-15}$. Omit the positive tail
of the second sum. For $n\ge120$, $-V_n\le2(.68)^n$.

Fold the upper bounds for the off-diagonal magnitudes onto a circle
of length $128$. The total omitted mass is below one rounding unit.
A nonnegative vector dominating the unit source after multiplication
by the lower comparison matrix, even after subtracting this unit
times the largest entry, bounds the periodized $U$ from above by
inverse positivity. The code tests this supersolution with integers.
Floating point only selects the vector. All coefficients of $U$ are
nonnegative, so each periodized coefficient bounds the corresponding
infinite one.

Finally $U_n\le U_0\rho^n$ for $n>0$, $\rho=.9$. The checker verifies
$W_0+\sum_{n>0}W_n(\rho^n+\rho^{-n})>0$ including the geometric
tail. Thus $U_0\rho^{|n|}$ is a supersolution away from the origin
by the signs of $W_n$. Apply inverse positivity on that complement.
This gives $N_{0,n}\le5\rho^n$. At $n\ge64$ use
$c_n\le25\rho^{2n}/(4v)$. At smaller displacements maximize the
quadratic with lower endpoint relaxed to $.778^n$.
