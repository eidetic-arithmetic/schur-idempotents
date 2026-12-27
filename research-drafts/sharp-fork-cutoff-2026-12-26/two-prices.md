# Constant column ratios force a free tail

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

## The interval test

Use [the translated limits and price equations](ray-current.tex#L109-L187) on a grounded end of row degree two. Let $p_i,w_i,z_i$ be the masses of the column, forward edge and singleton at $i$ in a maximizing probability, putting $z_i=0$ at missing singletons. Write $q_i=p_{i+1}/p_i$. Fix a compact interval $K\subset(t_*,1.276829]$.

**Theorem.** There are $\eta>0,N<\infty$ depending only on $K$ such that, if $t\in K$ and infinitely many $z_i$ are positive, every sufficiently late interval $I$ of length at least $N$ satisfies
$$
 \frac1{|I|}\sum_{i\in I}(q_{i+1}-q_i)^2\ge\eta.
$$
In particular, arbitrarily long late intervals with vanishing mean square changes for **one** optimizer imply the simultaneous insertion and deletion of all sufficiently late singletons at no cost and bare asymptotics for every optimizer. There is no assumption on the edge masses, the locations of the marks or the range of the ratios.

**Reduction.** If the estimate fails, the [stationary limit argument](ray-current.tex#L250-L275) gives a stationary law of persistent translated profiles with $q_i=q$ throughout. Condition on the invariant $q,t$. The [two-network comparison](green-pair.md#comparison-at-fixed-column-ratio) and [small-ratio test](green-pair.md#small-column-ratios) exclude $q\le r_*^2$. By the [tail bound](fork-prices-tail.tex#L46-L67),
$$
 .768<r_*^2<q\le\exp(-4\operatorname{arcosh}(t_*/T_2))<.96 .
$$
The [signed average lemma](ray-current.tex#L169-L251) forces a site of zero singleton mass in the support of the law. Indeed a strictly positive average of $(d_i-d_{i-1})(b_i-t)$ requires such a site by complementarity. Here $d_i=w_i/p_i$, $b_i$ is the singleton price, and $e_i=z_i/p_i$. In the same support there is a positive maximum of $e_0$ by compactness and the [small-block theorem](sided-middle.tex#L55-L87). The extrema of $d_0$ also exist, and the minimum is positive. The support is shift invariant.

The comparison below excludes these two singleton extremes. This proves the estimate. The last assertion then follows by applying the small-block theorem to a block of zeros. The remaining obstruction to rank three would have to maintain oscillation of the **column ratios themselves**.

## A comparison at two extreme sites

Work on any compact shift-invariant family of such profiles with fixed $q\in[.768,.96]$, $p_i=q^i$, common column and edge price $t\in[1.275,1.277]$, and $e_i(b_i-t)=0$. Assume $d_i$ bounded away from zero, all $e_i\ge0$ and both $d_i,e_i$ bounded. We show that the range of $e_i$ cannot contain both zero and a positive number. This part needs no stationary averaging.

Set $P=\operatorname{diag}(p_i)$ and let $L$ be the Laplacian of the weights $w_i$ with shunts $z_i$. Write $G=(L+s^2P^{-1})^{-1}$ at $s>0$ and use $d\mu=2\,ds/\pi$. We use grounded exhaustion as in [the Green comparison](green-pair.md#comparison-at-fixed-column-ratio).

At the origin write $w=(d_{-1}/q,d_0)$ for the two incident weights, $e=e_0$, and $y_j$ for the admittance to ground from neighbor $j\in\{-,+\}$ after deleting its edge to the origin. It includes the frequency shunt there. Write $i$ for the opposite neighbor when $j$ is fixed. Put
$$
 f_j=\frac{y_j}{w_j+y_j},\qquad u_j=1-f_j,\qquad l_j=w_jf_j,\qquad
 g=(s^2+e+l_-+l_+)^{-1}.
$$
Eliminating the two neighbors gives the singleton, column and incident edge prices
$$
 b=\int g\,d\mu,\qquad c=\int(1-s^2g)\,d\mu,\qquad
 a_j=\int A_j\,d\mu,\qquad A_j=\frac1{w_j+y_j}+g f_j^2.
$$
Also put $V_j=g f_j,\ C=g f_- f_+,\ r_j=(s^2+e+l_i)/w_j$.
For the three vectors center and two differences from it, the Green diagonal is $g,A_-,A_+$ and the off-diagonal entries are $V_-,V_+,C$.

### First enclosures

Write $S(w,y)=wy/(w+y)$. The forward edge integrand also equals
$$
 1/(w_++\phi),\qquad \phi=S(s^2+e+l_-,y_+).
$$
It decreases in all the conductances and shunts, as does the singleton integrand.

Initially $d_i\le(1+q)/t^2<1.25$ and $e_i\le1/t^2<.625$, by keeping the edge alone or the positive singleton alone with the frequency shunts. With $D\le d_i\le B$ and $e_i\le m$, tighten the bounds as follows.

* To lower bound $d_i$, use a trial value for this edge, all other ratios $B$ and all singleton ratios $m$. A price above $1.277$ proves the lower bound.
* To upper bound $d_i$, put all other ratios at $D$ and all shunts at zero. A trial price below $1.275$ proves the upper bound.
* To upper bound $e_i$, use the trial shunt at the origin, all other shunts zero and edge ratios $D$. A singleton price below $1.275$ rules out this and all larger shunts by complementarity.

Starting with the first step, [the coarse check](two-prices.cpp#L82-L128) makes five further rounds and gives, for $\ell=\min d_i$,
$$
 (\max d_i)/\ell-1<.225,\qquad x=(\max e_i)/\ell<.225 .
$$
Here and for the subdivision endpoints below the decimals denote the binary64 values in the check. Now divide all $d_i,e_i$ by $\ell$. The column prices are still equal across sites, as are the edge prices. From now on $1\le d_i\le1+D$ with equality at the extremes and $0\le e_i\le x$, with sites attaining both values by hypothesis. Suppose $x>0$.

### A width bound relative to the largest shunt

Use the following multipliers $k$ on the seven successive intervals for $x$.
$$
 \begin{array}{c|rrrrrrr}
  \text{right endpoint}&.005&.02&.05&.10&.15&.20&.225\\
  k&2&1.625&1.375&1.1875&1.09375&1.03125&1
 \end{array}
$$
Put $H=1+kx$. Let $\phi_0,\phi_1$ use constant exterior data $(d,e)=(1,0),(H,x)$ respectively, including the central shunt and the left edge. The right edge itself does not enter $\phi$. The first check in [the comparison](two-prices.cpp#L168-L222) gives
$$
 \frac1x\int\left(\frac1{1+\phi_1}-\frac1{H+\phi_0}\right)d\mu
 =\int\frac{k-(\phi_1-\phi_0)/x}{(1+\phi_1)(H+\phi_0)}\,d\mu>0.       \tag{1}
$$
Consequently $D\le kx$. Indeed proceed downwards through the intervals. For an interval ending in $b$, one already knows $D\le kb$ for any profile with shunts at most $b$. This starts with the coarse estimate. If $D>kx$, apply (1) with $x'=D/k\in(x,b]$. The edge with ratio 1 then costs strictly more than the edge with ratio $1+D$, by monotonicity and (1). This proves the bound, also for smaller shunts on using the left endpoint of the current interval. The multipliers increase as the intervals descend.

### Cancel the two incident edge changes

Put $\gamma=(1/q,1)$ and $\Gamma=H\gamma$. Use $y,Y$ for the two exterior pairs belonging to the low and high constant data in (1). Every actual exterior is between them coordinatewise. Define trials by the triples (central shunt, incident weights, exterior admittances)
$$
   A=(0,\Gamma,y),\qquad B=(x,\gamma,Y).
$$
We combine prices as $F=c+\lambda_-a_-+\lambda_+a_+$ with the same positive coefficients at the two sites. Use the [explicit coefficients](two-prices.cpp#L169-L175) in the check, which are both less than one. They are chosen so that changing the two incident weights has little effect on $F$.

For two triples write primes for the second and $\Delta$ for second minus first. The following identities hold at each frequency, using lower-case $a,c$ inside this display for their integrands.
$$
\begin{aligned}
 \Delta l_j &= f_j f'_j\Delta w_j+u_j u'_j\Delta y_j,\\
 \Delta c &=s^2gg'(\Delta e+\Delta l_-+\Delta l_+),\\
 -\Delta a_j &= A_j A'_j\Delta w_j+CC'\Delta w_i+
 V_jV'_j(\Delta e+u_i u'_i\Delta y_i)+gg'u_j u'_j r_j r'_j\Delta y_j .
\end{aligned}                                                       \tag{2}
$$
Indeed the last line is the resolvent difference on the three sites after eliminating the exteriors. From the difference vector on edge $j$ the responses at the two neighbors are $-g u_j r_j$ at $j$ and $V_j u_i$ at $i$. The first two lines are scalar differences. The check evaluates $(F(B)-F(A))/x$ by (2) with $\Delta w_j/x=-k\gamma_j$ and $\Delta y_j/x=Z_j=(Y_j-y_j)/x$.

Now compare each trial with the actual site of equal central shunt. Use subscript $T$ for the trial, leaving the actual quantities unsubscripted. In $F(\text{actual})-F(T)$ the coefficients of $w_j-w_{j,T}$ and $y_j^{\rm actual}-y_{j,T}$ at frequency $s$ are respectively
$$
 R_j=s^2V_j V_{j,T}-\lambda_j A_j A_{j,T}-\lambda_i C C_T,\qquad
 g g_T u_j u_{j,T} K_j,\qquad
 K_j=s^2-\lambda_j r_j r_{j,T}-\lambda_i f_i f_{i,T}.
$$
For the low-shunt site the two weight differences are nonpositive and the two exterior differences nonnegative. For the high-shunt site both signs reverse. Thus a lower bound for the actual high minus low difference, divided by $x$, is the trial difference divided by $x$ less the sum over both trials and both $j$ of
$$
 k\gamma_j\left[-\int R_j\,d\mu\right]_+
 +\int [K_j]_+\,g g_T u_j u_{j,T} Z_j\,d\mu .                         \tag{3}
$$
In particular the positive part for $R_j$ comes **after** integration. The edge weights do not depend on frequency. The formulas hold equally for a common positive quadrature rule, which is how we use them.

The check uses these pointwise bounds, keeping $e$ fixed.

* For $R_j$, minimize $V_j$ at $w=\Gamma$, own exterior $y_j$, opposite exterior $Y_i$. Indeed $V_j=1/(w_j+(s^2+e+l_i)(1+w_j/y_j^{\rm actual}))$. Maximize $A_j$ at $(\gamma,y)$ by resistance monotonicity. Maximize $C$ at $(\gamma,Y)$ since $C^{-1}=(s^2+e)/(f_-f_+)+w_-/f_++w_+/f_-$.
* For an upper bound on $K_j$, minimize $l_i$ at $(\gamma,y)$, use $w_j\le\Gamma_j$ in $r_j$, and minimize $f_i$ at $(\Gamma,y)$. Bound $g$ above at $(\gamma,y)$ and $u_j$ above at $(\Gamma,y)$.

The second output of [the comparison](two-prices.cpp#L181-L222) is the resulting lower bound with the quadrature sums. It is greater than $10^{-4}$. Applying the error bound below to the **actual difference** proves that the high-shunt site has strictly greater $F$. This contradicts equality of all column prices and equality of all edge prices, proving the assertion.

## Verifying the inequalities

### Exteriors

Here are the details for [the exterior routine](two-prices.cpp#L130-L147). For constant normalized ratios $(d,e)$ the inward recursions in local units at distance $n$ from the center are
$$
 L_n=q^{-1} S(d,e+s^2q^{2n}+L_{n+1}),\qquad
 R_n=S(d,q(e+s^2q^{-2n}+R_{n+1})).
$$
The exterior pair is $((e+L_2)/q+q s^2,\ q(e+R_2)+s^2/q)$. This follows by putting the edge in series with the parallel sum at the next vertex and dividing by the column mass on the near side. The left admittance is in $[d(1-q)/q,d/q]$ by the resistance to the left ground with no shunts, and the right is in $[0,d]$.

For the high minus low difference divided by $x$ use the first line of (2) at each series step. The difference quotients of $L_n,R_n$ are in $[0,128]$. Indeed the factor $u$ for the left step is at most $q$ at both inputs by the left lower bound. The two recursions for an upper bound $M$ therefore give at most $k/q+q(1+M)$ and $k+q(1+M)$ respectively, both at most 128 for $M=128$. One may first start with a wire to ground at a distant boundary, with differences at most $k/q$ or $k$, and pass to the limit. Thus the finite cut may be made at any depth. The check encloses both infinite tails there. It never divides rounded differences by a small $x$.

### Common quadrature for the two profiles

For every integral used in the coarse checks the absolute error is below $10^{-6}$. The same holds for (1) and for the difference of the **actual** $F$ values divided by $x$. We need no smoothness assertion for a positive part in (3). We use (2) and (3) on the discrete sums before passing back to the actual price difference.

Work first on a finite grounded interval. Write $A=P^{1/2}LP^{1/2}$, $b=P^{1/2}v$ and $G(z)=(L+z^2P^{-1})^{-1}$. For $|\arg z|\le\pi/4$, $r=|z|$, the spectral theorem gives
$$
 \|L^{1/2}G(z)v\|^2\le 2\min\{v^TL^{-1}v,\ \|b\|^2/r^2,\ b^T A b/r^4\}.
$$
This uses $|a+z^2|\ge(a+r^2)/\sqrt 2$ for $a\ge0$. In either divided comparison the two networks have edge ratios between $1$ and $1+2x$, differing by at most $2x$, and shunt ratios in $[0,x]$. Thus for either endpoint $L$,
$$
 -2500xL\preceq \Delta L\preceq 2500x L.
$$
Indeed the bare unit edge form dominates $(q^{-1/2}-1)^2P$ by the reverse triangle inequality on sequences extended by zero. Also $2+(q^{-1/2}-1)^{-2}<2500$. The bilinear estimate with one energy from each network holds with this same constant, by Cauchy–Schwarz in the form with absolute coefficient differences.

For an incident difference vector we have $v^TL^{-1}v\le1$ from its own edge and $\|b\|^2<2.31$. For the center vector $\|b\|^2=1$ and $b^T A b<4$. Apply the resolvent difference, including the extra factor $z^2$ for the column. Thus the integrands of both divided comparisons, before the measure, are bounded throughout the sector by
$$
 50000\min(1,r^{-2}).
$$
The same bound applies in the coarse checks. There one uses
$|v^TG(z)v|\le\sqrt2\min(v^TL^{-1}v,\|b\|^2/r^2)$.
Every trial edge is at least $.25/512$ by the nine bisections starting with upper bound at least $.25$, or by the explicit check on the lower-bound trials. For the singleton, left edge ratios are at least $.25$, giving resistance at most $4q/(1-q)$. These estimates are uniform under exhaustion.

Use $h=\log(19/16)$, nodes $s_j=(19/16)^j$ for $-160\le j\le160$ and weights $2hs_j/\pi$. The prefactor is in $[.10940327144595,.10940327144597]$, for example by the series for $2\operatorname{atanh}(3/35)$ and Machin's formula for $\pi$. In log coordinates, including the measure, the bound is $(100000/\pi)e^{-|\Re u|}$ on $|\Im u|\le\pi/4$. Periodizing and shifting Fourier coefficients to these two boundary lines as in [the calibrated ray check](sided-high.tex#L455-L475) bounds the total quadrature and tail error by
$$
 \frac{400000}{\pi(\exp(\pi^2/(2h))-1)}
 +\frac{200000 h}{\pi}\frac{(16/19)^{160}}{19/16-1}<10^{-6}.
$$
Pass to the infinite interval by the same bound and grounded convergence. All applications use strictly positive $x$, however small.

### Replay

Compile [two-prices.cpp](two-prices.cpp) with the command in its header and run the resulting executable with no arguments. The check uses IEEE binary64 round to nearest, with contraction and fast math disabled. Each interval endpoint after a basic operation is padded outward by $2^{-48}$ times its absolute value plus $10^{-250}$, covering the rounding of the operation and the padding. The decimal parameters of the test functions may be any fixed binary64 choices as used in the code. The common price bounds in the coarse comparisons have an additional $10^{-10}$ margin. The 128 closed ratio strips cover $[.768,.96]$. Subdivision uses shared endpoints and an inconclusive terminal test throws. The run used 11,218 final rectangles. Every one passes both lower-bound tests at $10^{-4}$ before the $10^{-6}$ quadrature allowance.
