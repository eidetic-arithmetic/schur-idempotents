# A positive form for the cubic comparison

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Take a stationary law of [whole-line profiles](ray-rigidity.md#two-sided-profiles)
at fixed price $t_*\le t\le1.2751590669$. Use the actual column Gram
$X$, the bare Gram $A$ at the same price, $B=A^{-1}$, $E=X-A$,
$g=t-B_{00}\ge0$, and the expected diagonal trace $\tau$. Put
$$
 R_i=\sum_{k<i}w_k^{-1},\quad D=PR,\quad
 {\cal T}H=R^{-1/2}HR^{1/2},\quad
 Z={\cal T}(EB),\quad C=\operatorname{sym}{\cal T}X .
$$
For symmetric tests $F$ put
$$
 {\cal Q}(F)=2\tau P F B E+\tau P E B F B E
             =\tau F(BLB-P),\qquad F_0=\tfrac12(RE+ER).
$$
The second summand in $\mathcal Q$ is the cubic term in
[the corrected transport](ray-shunt-lift.md). The choice of $F_0$
allows an exact cancellation at full amplitude.

## The positive form

**Theorem.** Without any smallness or entrance assumption,
$$
 \boxed{\displaystyle
 {\cal Q}(F_0)=\tau D E B E+\tau D Z C Z^*,\qquad C\succeq\kappa I }
                                                                    \tag{1}
$$
for some $\kappa>0$ depending only on the uniform comparison and
decay bounds. In particular the cubic at $F_0$ can consume at most
one of the two parts of the symmetrized quadratic term. The full
expression controls the weighted square of every entry of $E$.
This assertion also holds without the price equalities under the same slope bound, with $A$
still the indicated bare reference.

**Proof.** First $X\mathbf1\ge0$ and $XR\mathbf1\ge0$ entrywise.
Indeed $L\mathbf1=z$ and $LR\mathbf1=Rz$ hold as equations on
vectors, since the unshunted current is constant. Both inequalities
for $L$ persist on principal windows by the off-diagonal signs.
Writing $G_s=(L+s^2P^{-1})^{-1}$ on such a window, apply
$$
 X=\int_0^\infty P^{-1}G_s L\,\frac{2\,ds}{\pi}
$$
to each vector and use positivity of the Green entries. Pass to
the limit first on fixed partial sums of the negative off-diagonal
entries of $X$, then enlarge the sums.
We get strictness directly through the quadratic form. For real finitely supported $f$ and
$u_i=f_i/\sqrt{R_i}$ one has
$$
 f^*Cf=
 \frac12\sum_{i<j}(-X_{ij})(R_i+R_j)(u_i-u_j)^2
 +\frac12\sum_i\big[R_i(X\mathbf1)_i+(XR\mathbf1)_i\big]u_i^2 .
$$
The first sum alone has a uniform gap. In fact $-X_{i,i+1}$ is
uniformly bounded below, either by the adjacent price estimate or
directly by integrating over $p_i\le s\le2p_i$. On this interval
$(G_s)_{i,i+1}\gtrsim1/p_i$ by inverting the two-site principal
block, and the integrand for $-X_{i,i+1}$ is
$s^2(G_s)_{i,i+1}/(p_i p_{i+1})$. By $R_i\asymp1/p_i$ and
$R_{i+1}-R_i=1/w_i$, we have $\sigma=\sup_i\sqrt{R_i/R_{i+1}}<1$,
uniformly over the family. Thus
$$
 \sum_i R_i(u_i-u_{i+1})^2
 =\sum_i(f_i-\sqrt{R_i/R_{i+1}}f_{i+1})^2
 \ge(1-\sigma)^2\|f\|_2^2 .
$$
This proves the claim with
$\kappa=\frac12(1-\sigma)^2\inf_i(-X_{i,i+1})$,
taking uniform extrema.

Finally the quadratic term expands into
$\tau D E B E+\tau P E\operatorname{sym}(R B) E$.
In the cubic write $F_0=\operatorname{sym}(R X)-\operatorname{sym}(R A)$.
Since $B\operatorname{sym}(R A) B=\operatorname{sym}(R B)$,
the negative term cancels exactly. What remains besides the first
square is $\tau P E B\operatorname{sym}(R X)B E=\tau D Z C Z^*$.
This proves (1).

All products are understood after balancing the weights. For $i<j$,
$|X_{ij}|\lesssim(p_j/p_i)^2$ by the
[resolvent estimate](ray-minimum.md#the-full-identity), which also
justifies applying $X$ to $R\mathbf1$. The
[pointwise bound](ray-ratio.md) gives $R_{i+1}/R_i<5/3$ and
$q\sqrt{5/3}<1$, so both directions of the half tilt preserve
exponential decay for $A,B$. For the version without price equations
impose this slope bound separately. The normalized tests
$R^{-1/2}FR^{-1/2}$ below have stationary exponentially decaying
entries, so cycling is by absolutely summable diagonals. $\square$

## After both price corrections

We can correct $F_0$ on distances one and two alone. Let
$c_i(F)=\sum_{j\le i<k} F_{jk}/\sinh(a(k-j))$, $a=-\log q$, and
$h_i(F)=(BFB)_{ii}$. Define a symmetric nearest-neighbor matrix
$N$ by $N_{i,i+1}=-\sinh(a)c_i(F_0)$, zero elsewhere apart from
transposes. Set
$$
 F=F_0+N+\mathcal D J^{-1}
 \left(R(B_{00}\mathbf1-b)-h(F_0+N)\right),\qquad
 K=R^{-1/2}(F-F_0)R^{-1/2},
$$
where $b_i=(X^{-1})_{ii}$, and $\mathcal D,J=h\mathcal D$ are
the two-diagonal lift and convolution of
[the singleton correction](ray-shunt-lift.md#an-invertible-scalar-convolution).
The cut sum is $O(R_i)$, using $R_k/R_i\le(5/3)^{k-i}$,
$|A_{jk}|\lesssim q^{2(k-j)}$ and the stronger actual decay in
mass ratios. Also $|h_i(F_0+N)|\lesssim R_i$ by the balanced products.
The convolution bound there gives a bounded $K$.
The cut identity on these tests follows by the same absolute
convergence, since $q^2(5/3)<1$.
Thus $F$ has zero diagonal, zero cuts and $h_i(F)=R_i(B_{00}-b_i)$.
Consequently $\mathcal Q(F)=-g\mathbb E[R_i z_i]$.

Put $M=R^{1/2}(BLB-P)R^{1/2}$, a matrix computable from the masses
and the bare kernel. The following correction cost is exact,
$$
 \begin{aligned}
 {\cal Q}(F)&=\tau D E B E+\tau D Z C Z^*+\tau K M,\\
 M&=D Z+Z^* D+Z^*D Z .
 \end{aligned}                                                     \tag{2}
$$
In particular **only two off-diagonals of $M$** occur in the
last cost. There is no need to estimate a three-factor product of
unknown Gram errors there.

Write $\|T\|_D^2=\tau D T T^*$, and
$\mu=\operatorname{ess\,sup}\|C^{-1/2}K C^{-1/2}\|_{\rm op}$.
At any amplitude the cubic alone obeys
$$
 \tau P E B F B E\ \ge\
 -\tau P E\operatorname{sym}(RB)E+(1-\mu)\tau D Z C Z^* .
$$
Indeed the correction in the cubic is precisely $\tau D Z K Z^*$.
For $\mu<1$, completing the remaining square in (2) gives
$$
 \boxed{\displaystyle
 \tau D E B E+g\,\mathbb E[R_i z_i]
 \ \le\ \frac{\|K C^{-1/2}\|_D^2}{1-\mu}.}                           \tag{3}
$$
One may replace $\mu$ throughout by the uniform negative part
$\max(0,\operatorname{ess\,sup}\lambda_{\max}(-C^{-1/2}KC^{-1/2}))$,
where the spectral maximum means the top of the spectrum.
The estimate follows from the pairing of $KC^{-1/2}$ with
$Z C^{1/2}$ in the $D$ norm. In particular it is sufficient for
rigidity that $\mu<1$ and that the right side of (3) be at most
$\theta\tau D E B E$ for any $\theta<1$. The argument uses no
strictness of $g$.

There is also a test with no spectral restriction on $K$. For
$T_{ij}=M_{ij}\mathbf1_{\{1,2\}}(|i-j|)$, (2) gives
$$
 \tau D E B E+\kappa\|Z\|_D^2+g\mathbb E[R_i z_i]
          \le \|K\|_D\,(\tau T D^{-1} T)^{1/2}.
$$
This is trace Cauchy–Schwarz. Both estimates apply to every
stationary law. Whenever they force $E=0$, the
[equality case](ray-cuts.md#consequences-for-the-ray-equations)
recovers all mass ratios.

The gap left by this argument is precise. We have positivity at
$F_0$ and a bound for the corrected cubic, but no proof that the
two-diagonal correction has small enough negative part and weighted
norm, or that its pairing with $M$ cannot consume (1).
