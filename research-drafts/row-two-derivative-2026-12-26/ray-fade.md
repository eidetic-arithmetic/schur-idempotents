# A uniform exponential rate for the ratio errors

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

## The conclusion

Keep the [physical ray hypotheses and notation](ray-depth.md#a-uniform-cutoff-after-entry), allowing also the threshold itself. Thus $0\le\sigma\le.0065$ is the log distance of the bare ratio from its critical value and $g=t-b^0\ge1.14\sigma$ is the bare singleton slack. Let
$$
 \rho=.84,\quad P=(.00055,.000065,.0008),\qquad
 P'=(P_1,P_2,.228P_3).
$$
Use the finite convolutions $S,W$ [there](ray-depth.md#a-local-form-of-the-three-price-estimates), retaining the same choice throughout. The variable $y=(u,v,e)=S^{-1}(D',V',e)$ uses the zero extension of the physical log displacements and shunts to the left of $n$.

**Theorem 1.** Suppose $0<r\le1.5\cdot10^{-8}$, $\sigma\le.0002r$, and from some $N\ge n$ onwards $|y_i|\le rP$. Assume that the normalized incoming resistance at $N+28$ differs from the bare one by at most $100r$ in sup norm over frequency. Then at every $i\ge N+120$,
$$
 \max\left\{
    \frac{|u_i|}{P_1},\frac{|v_i|}{P_2},
    \frac{g+b_i-t+.228e_i}{.228 P_3}\right\}
 \le .95 r \rho^{i-N-120}.
                                                                      \tag{1}
$$
In particular $e_i/P_3$ satisfies the same bound by complementarity, even at $\sigma=0$. For $i\ge N+148$ it follows that
$$
 (|D'_i|,|V'_i|,e_i)\le
       (.00523,.00060,.0008)\,r \rho^{i-N-120}.
$$
There is no hypothesis that the mark pattern stabilizes. The rate concerns the errors in successive ratios and the shunt fraction. Geometric decay of the masses by itself would give no such conclusion.

**Corollary 2.** In every lower fork cylinder covered by [the continuation test](fork-coverage.md), all marks from column **1336** onwards are free simultaneously.

Indeed, run the [physical iteration](ray-depth.md#iteration-on-the-physical-ray) through step six, stopping earlier if it already gives strict slack. With $N=n+120+6\cdot148=n+1008$ and $r=r_6<1.19\cdot10^{-8}$, its bounds are exactly the hypotheses of Theorem 1 unless $\sigma>.0002r$, in which case it gives strict slack from $N$ on. As $\sigma>10^{-18}$ and $.0002(1.5\cdot10^{-8})\rho^{90}<10^{-18}$, (1) gives strict slack at every $i\ge N+210$. Use $n\le118$ and the common optimal Gram. This improves the earlier bound 1570. Neither bound is claimed sharp.

## A weighted estimate on the whole line

Measure the displacements $x=(D,V,e)$ from the **critical** law as in [the translated calculation](ray-tube.md#variables-and-the-two-estimates). The bare law at the actual price is $x^0$, with components $-\sigma,V^0,0$ where $|V^0|\le .068\sigma$. Let $y$ now be arbitrary on $\mathbb Z$ with $|y|\le rP$ and $e\ge0$. Write
$$
 x=x^0+S y,\qquad f=W(\Phi(x)-\Phi(x^0)),\qquad \Phi=(c,-a,-b),
 \qquad
 m_i=\sup_{j\in\mathbb Z,\ 1\le l\le3}
         \rho^{(i-j)_+}\frac{|y_{j,l}|}{P_l}.
$$
The estimate we need is
$$
 \big(|f_{1,i}-u_i|,\ |f_{2,i}-v_i|,\ .228 e_i-f_{3,i}\big)
                         \le .65 P' m_i .                            \tag{2}
$$
Crucially there is no additive term depending only on $\sigma$.

For a convolution $C$ write $[C]$ for the matrix of absolute coefficient sums with weight $\omega_k=\rho^{\min(k,0)}$, where the term at shift $k$ samples $i+k$. This is submultiplicative by the triangle inequality for the positive part. It is the applicable weight since $m_{i+k}\le \omega_k m_i$. The [linear calculation below](#the-linear-calculation) gives
$$
 [W]\mathbf 1\le(74,10,174),\quad [S]P\le(.00523,.00060,.0008).
$$
For $J=\Phi'(0)$ in the variables $D,V,e$, the linear version of (2) with $f=WJS y$ holds with $.07$ in place of $.65$. We will prove
$$
 \big|\Phi(x)_i-\Phi(x^0)_i-(J S y)_i\big|
                              \le 36 r m_i                          \tag{3}
$$
in each component. Applying $W$ and using $.07+36r[W]\mathbf 1/P'<.65$ componentwise proves (2).

## Two different weights in a second variation

Take $i=0$, $p_0=1$ and $m=m_0$. To prove (3) integrate the first derivative along $x^0+\theta S y$, $0\le\theta\le1$, and compare it to the derivative at zero. This uses only the mixed second derivative with directions
$$
             A=x^0+\theta S y,\qquad B=S y
$$
at $\xi=\lambda A$, $0\le\lambda\le1$. We will use the **unweighted** bound on $A$ and the **weighted** bound on $B$. A bound on the pure second derivative in the weighted direction would call for twice the exponential weight.

All intermediate parameters have
$$
 .758\le q_j\le.769,\quad .85\le d_j\le.89,\quad 0\le e_j\le.0008
$$
by the critical ratio $.76806<q<.76807$, the bounds on $S$ and $\sigma\le.0002r$. First work on a finite interval containing $0,1$, free at the right and grounded at the left endpoint $l$ by a conductance $.26p_l$. Count this as edge $l-1$ to a zero exterior coordinate, with auxiliary mass $p_{l-1}=p_l/.769$. At frequency $s$ let
$$
 M=L+\operatorname{diag}F,\quad L=\nabla^* w\nabla+\operatorname{diag}z,\quad
 F_j=s^2/p_j,\quad G=M^{-1},\quad h=Gv .
$$
Here $\nabla$ takes forward differences, $z_j=e_jp_j$, and the test $v$ is $\delta_0$ or $\delta_0-\delta_1$. In the resolvent variation the factor $T$ is $s^2$ for the column and $1$ for the singleton or edge. The measure is $d\mu=2\,ds/\pi$ on $s>0$.

Write $P_p=\operatorname{diag}p$. The following bounds are uniform in the interval.
$$
 L\succeq .015 P_p,\qquad
 \operatorname{Re}\big(U^{1/2}M U^{-1/2}\big)\succeq .47 M,
 \qquad U=\operatorname{diag}\omega^{\pm1}.                           \tag{4}
$$
For the first, extend to the left with ratios $.778$ and $d=.85$, taking the minimum-energy continuation vanishing at the left end. Its cost is $.85(1-.778)p_l/.778$ times the square at $l$, covered by the ground. Writing each coordinate as a sum of previous differences and multiplying by $\sqrt{p_j}$ gives the summable convolution bound with sum $\sum_{k\ge1}(.778)^{k/2}$. Thus the constant can be taken to be $.85(1/\sqrt{.778}-1)^2>.015$. In the second inequality only off-diagonals change in the symmetric part. The increase in their absolute values is at most $(\sqrt\rho+1/\sqrt\rho)/2-1$ times their old values. The sum of incident weights is below $2.07p_j$, which proves (4). In particular
$$
 \|M^{1/2}U^{1/2}G U^{-1/2} M^{1/2}\|\le1/.47 .
$$

For a direction $H$ denote the variations of $\log p_j,\log w_j,e_j$ by $\alpha_j,\eta_j,b'_j$. Thus $\alpha_0=0$ and $\eta_{l-1}=\alpha_l$. Use the energy
$$
 {\cal E}(H,U)=
 \sum_j U_j\left(3\eta_j^2 w_j|\nabla h_j|^2+
    \big[3\alpha_j^2(z_j+F_j)+(\alpha_j^2+201(b'_j)^2)p_j\big]h_j^2\right).
$$
Only the edge term is used for the auxiliary edge. Put $U_j=\omega_j$ for $A$ and $U_j=\omega_j^{-1}$ for $B$. Then
$$
 \|M^{-1/2}U^{1/2} M'_H h\|^2\le (4.3/3){\cal E}(H,U).               \tag{5}
$$
Indeed, pair with a vector $u$ of $M$-energy one before the $M^{-1/2}$ factor. The edge and the multiplicative shunt terms involve $\nabla(U^{1/2}u)$ and $U^{1/2}u$. In the energy with reciprocal weights $U_j^{-1}$ their combined norm is at most
$$
     1+(\rho^{-1/2}-1)\sqrt{1.18/.015},
$$
by expanding the weighted forward difference, using $w_j\le1.18p_{j+1}$ and (4). The additive singleton derivative brings a further squared norm $\sum p_j |u_j|^2/67\le1$. The sum of these squared norms is below $4.3$, proving (5) by Cauchy–Schwarz.

With $\mathcal E_A,\mathcal E_B$ denoting the respective energies, the mixed resolvent derivative is bounded by
$$
 \big|2h^*M'_A G M'_B h-h^*M''_{A,B}h\big|
                 \le 9\sqrt{{\cal E}_A{\cal E}_B}.                   \tag{6}
$$
Indeed the first term costs $2(4.3/3)/.47$ by (4) and (5) with reciprocal weights. In the second term the product of the two log derivatives of each weight costs $1/3$ together by Cauchy–Schwarz. The additive shunt terms $\alpha_A b'_B p,\alpha_B b'_A p$ cost $2/\sqrt{201}$ together. This gives (6) with room.

### Bounds for both energies

Put $d_1^*=.0055,\ d_2^*=.0008$ just in this paragraph. For $A$ we have
$$
 |\alpha_j|,\ |\eta_j|\le d_1^* (|j|+1)r,\qquad |b'_j|\le d_2^* r
$$
by summing changes of $\log q_k$, with the change of $\log d_j$ bounded using $V_j+D_j/2$. For $B$ the same bounds apply with $r$ replaced by $m\omega_j$. In these latter bounds at $j<0$ replace $|j|+1$ by $7.25$ since $1+\sum_{k=j}^{-1}\omega_k/\omega_j\le1+1/(1-\rho)$. They include the auxiliary edge.

Set $H(s)=1/(.24+s^2)$. The left conductance in local units at frequency zero, before adding the site shunt, stays in $[.24,.29]$ by the recursion
$$
       l_{j+1}= \frac{d_j(l_j+e_j)}{q_j(d_j+l_j+e_j)}
$$
starting at $.26$. At $j=-k<0$,
$$
 |h_j|\le\frac{1.22 H(s)}{p_j(1+.47s^2)},\qquad
 |\nabla h_j|\le\frac{1.22 H(s)}{.758 p_j}.                           \tag{7}
$$
Indeed $0\le h_0\le H(s)$ also for the edge, by the maximum principle. The leftward voltage ratios are bounded by their static values $d_j/(d_j+l_j+e_j)\le q_j l_{j+1}/l_j$, so their product through $j$ is at most $.29/(.24p_j)$. The first step gains the extra factor $1/(1+.47s^2)$ since $q_{-1}^2/(d_{-1}+l_{-1}+e_{-1})>.47$. For the edge difference bound it suffices to bound the nearer voltage. At $l-1$ take the exterior voltage to be zero. By direct integration,
$$
 \int (1+s^2)H^2\,d\mu<5.3,\qquad
 \int \frac{(1+s^2)s^2 H^2}{(1+.47s^2)^2}\,d\mu<2.85 .
$$
Use $s^2/(1+.47s^2)^2\le1/(4\cdot.47)$.

At $j>0$ the voltage has constant sign and decreases in magnitude towards the right. The maximum principle and the diagonal bounds give
$$
 |\nabla h_j|\le |h_j|\le\min(6,p_j/s^2).
$$
For the first bound on $|h_j|$ use the diagonals at 0 and 1. For the second, use symmetry and the diagonal at $j$. In the column case one also has $|h_j|\le p_j/s^4$ by the first leftward transmission from 1 to 0. Thus
$$
 \int T h_j^2\,d\mu\le40,\qquad
 \int T F_j h_j^2\,d\mu\le4\sqrt{p_j}.
$$
For the first split at $s=1$ and use $p_j\le1$. For the second the portion through 1 is bounded by the full integral of $(s^2/p_j)\min(6,p_j/s^2)^2$, below $2.1\sqrt{p_j}$ by splitting at $\sqrt{p_j/6}$. The remaining integral is at most $p_j$ in either case. At the central site $\alpha_0=0$ and $|\nabla h_0|\le\min(10,2/s^2)$ by the diagonal bounds at 0 and 1. Integrating its square against $T$ costs less than 120.

Here is the arithmetic of the sums in (6). Write $a=.769/\rho$, $q'=.778$, $s(x)=(1+x)/(1-x)^3$, $D=(.0055)^2$, $Z=(.0008)^2$. For the negative sites use $p_{-k}^{-1}\le(.769)^k$ and put
$$
 C=D\big(3\cdot.89\cdot2.6\cdot5.3+3\cdot1.5\cdot2.85+
                       1.01\cdot1.5\cdot5.3\big).
$$
These factors use $(1.22/.758)^2<2.6$, $1.22^2<1.5$ and $1+3e_j<1.01$. Combine their additive shunt cost with all the nonnegative sites using
$$
 V=\frac{201Z\cdot1.5\cdot5.3}{1-a}
       +3D\cdot120+201Z\cdot5.3
       +(3\cdot.89+1.01)D\cdot40 s(q')
       +\frac{201Z\cdot40}{1-q'}+3D\cdot4 s(\sqrt{q'}).
$$
Consequently
$$
 \int T{\cal E}_A\,d\mu\le r^2(Cs(a)+V),\qquad
 \int T{\cal E}_B\,d\mu\le m^2(C\cdot7.25^2/(1-a)+V).
$$
The two parenthetical factors are below $6.72,2.28$ and their product is below 16. Integrating (6) by Cauchy–Schwarz gives (3) on the finite intervals.

The price values converge on exhaustion by the electrical recursions, with the same diagonal bounds. For the column use $1-s^2G_{00}\le\min(1,3/s^2)$ by bounding the load. For the first derivative at zero one may take limits term by term. The same estimates (7) and those to the right give summability after one power of $|j|+1$, even with the factor $\omega_j$ on the left. The ground term at $l-1$ then tends to zero. This proves (3).

## The linear calculation

Run the [additional check](ray-fade.py) with NumPy and python-flint.
~~~sh
leancap-run env OPENBLAS_NUM_THREADS=1 python3 -B ray-fade.py
~~~
It calls [the physical iteration check](ray-depth.py) and uses the very same dyadic proposals $W,S$ for the new tests. All the new comparisons use balls. To compute $J$ use [the linear quadrature](ray-linear.md#checking-the-inverse) with the same enclosing interval at 420, now keeping indices through 236 in absolute value. The error $10^{-28}$ for each retained integral before partial summation is unchanged since its proof is uniform in the index. The old second variable is an additive change of $d$. Multiply the second column by $d$ and then add half of the result to the first column.

For completeness, the omitted negative sites need a stronger estimate here. At the bare critical profile in (7) use $1$ in place of $1.22$ since the static left ratios are all exactly $q$. With $j=-k<0$, the integrated edge, singleton and scale terms $D_j,E_j,K_j$ in [the response derivative](ray-linear.md) have absolute bounds
$$
                         (10,5.3,13)q^k.
$$
Indeed $p_j|\nabla h_j|^2$ integrates with $T$ to at most $5.3 q^{k-2}$, $p_j h_j^2$ to at most $5.3 q^k$, and $F_j h_j^2$ to at most $2.85 q^k$. The scale term combines the first, multiplied by $d$, and the last. In the partial sums a scale term costs at most $\rho^{-k}/(1-\rho)$ in the weighted norm. Including the change of variables gives the following bound on any weighted absolute row sum omitted from $J$,
$$
           110\frac{(.769/\rho)^{237}}{1-.769/\rho}+10^{-30}.
$$
For the positive tail use the previous $10^7 q^{2k}$ with cost $3+k$ and unit weight. The displayed bound costs less than $10^{-6}$ on each output after multiplication by $W$ and $S$ applied to $P$.

For the retained Laurent polynomials form $WJS$. Subtract the identity on the first two diagonal entries. In the last diagonal remove the center after testing it exceeds $.228$, and discard the positive parts at the other shifts. This last operation gives a one-sided estimate since $e\ge0$. The weighted absolute row sums applied to $P$, including the $10^{-6}$ allowance, are less than $.07P'$ componentwise. The tests also check the two weighted sums for $W,S$ and the shape of each matrix.

## Returning to the actual ray

To prove Theorem 1 set $y$ to zero strictly before $N$ and apply $S$. This gives a whole-line profile agreeing with the actual parameters from $N+28$ on. Its incoming resistance at $N+28$ differs from bare by less than $.37r$ by [the resistance estimate](ray-depth.md#errors-from-changing-the-past), so the two inputs differ by at most $101r$. The absolute row sums of $W$ with $.778$ replacing $\rho$ are below $80,28,550$. For $i\ge N+120$ the resulting price discrepancy after applying $W$ and dividing by $P'$ is at most
$$
  4\cdot10^6\cdot101r(.778)^{i-N-28}
          \le .3 r\rho^{i-N-120},
$$
by the same resistance estimate since $1.2(80,28,550)/P'\le4\cdot10^6$. Even the earliest sample has distance at least 32 from the cut. The actual prices give $f=(0,0,t-b-g)$ there. Thus the left side of (1) is at most $.65 m_i+.3 r\rho^{i-N-120}$ by (2).

Let $z_i=\max_l |y_{i,l}|/P_l$. By complementarity the same upper bound applies to $z_i$, including when $e_i=0$. For any fixed $i\ge N+120$, multiply the bound for $z_j$ at each $j\ge N+120$ by $\rho^{(i-j)_+}$ and take the supremum, using $\rho^{(i-j)_+}m_j\le m_i$. Earlier indices satisfy $z_j\le r$. Hence, with $V_i=r\rho^{i-N-120}$,
$$
                 m_i\le \max\{V_i,.65 m_i+.3 V_i\}.
$$
It follows that $m_i\le V_i$, proving (1). For the bound on the original parameters, use the weighted sum for $S$ where the whole-line and physical parameters agree. $\square$
