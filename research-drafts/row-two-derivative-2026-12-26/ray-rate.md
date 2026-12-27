# A local inequality with exponential estimates in both directions

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use the price range $t_*\le t\le1.2751590669$, with bare ratio $q\in[.763,.769]$ and forward edge $d=2q/(1+q)$. At each site take $p_i$ as mass unit. The left admittance $A_i$ includes the current shunt, and the right admittance $B_i$ excludes it. Let $L,R_0$ denote their bare values,
$$
 h=(s^2+L+R_0)^{-1},\quad X_i=h(A_i-L),\quad Y_i=h(B_i-R_0),
 \qquad d\mu=2\,ds/\pi .
$$
All norms and integrals use this measure on $s>0$. With $j=i+1$ set
$$
 r=p_j/p_i,\quad w=w_i/p_i,\qquad
 \xi=(R,W,Z)=\big(\log(r/q),\log(w/d),z_j/p_i\big),
 \qquad E_i=|\xi|^2+\|X_i\|_2^2+\|Y_j\|_2^2 .
$$
The indicators of smallness for the next result are
$$
              \sqrt{E_i}+\|X_i\|_\infty+\|Y_j\|_\infty<\varepsilon.             \tag{1}
$$
In particular they involve actual incoming data on the two sides. A local assertion about such data is distinct from deciding which translated solutions enter the neighborhood.

Use $S$ from [the two-sided quadratic estimate](ray-stress.md) and $\Pi$ from [the finite response moments](ray-gain.md#controlling-the-first-order-pressure-without-differentiating-the-input). Define
$$
 \Phi_i=\int S(s,X_i,Y_i)+10^7\Pi_i^2,
 \qquad
 \Pi_i=\int[vX_i+D_L(X_i+Y_i)],\quad v=-1-sh'/h,\quad D_L=h(L-sL').
$$

**Theorem 1.** There exists a uniform $\varepsilon>0$ such that on every transition satisfying (1) and the prices,
$$
 \Phi_j-.98\Phi_i\ge .00004 E_i,\qquad
 .70\Phi_j-\Phi_i\ge .00004 E_i.                                           \tag{2}
$$
The factors $.98,.70$ on the left are binary64 values, both at most the displayed decimals. Here one needs the column and edge prices at $i$ and the singleton equality at $j$ only when $Z>0$. It suffices that the admittances are those of the two exterior networks, the indicated moments exist, and the two-site elimination formulas hold. In particular the estimate does not need a price comparison on any other transition.

Consequently on an interval of such transitions $m\le i<n$,
$$
 .00004 E_i
 \le .98^{\,i+1-m}(-\Phi_m)_+ + .70^{\,n-i-1}(\Phi_n)_+.                      \tag{3}
$$
Indeed $\Phi_i\ge .98^{i-m}\Phi_m$ by the first inequality, and $\Phi_{i+1}\le .70^{n-i-1}\Phi_n$ by the second. Use the first one again at $i$. Also
$$
                      (-\Phi_m)_+\le 2.1\|X_m\|_2^2                           \tag{4}
$$
by completing the square in $Y_m$. In fact the three coefficients of $S$ satisfy $-A\le1$, $B\ge.33$, $|C|\le.59$ since $f_{.5}\le f_{.12}$. For a right ray with all subsequent transitions satisfying (1) and bounded endpoint quantities, (3) and (4) give exponential decay in normalized units from the incoming discrepancy alone.

### The linear comparison

Use the tangent variables $x,y,u,a$, the linear functionals $C_e,C_p,C_z$ and the quadratic form $S$ in (1) and (2) of [the two-sided estimate](ray-stress.md). The following inequality for **unconstrained** real data will be used:
$$
 \begin{aligned}
 &\int\left[\frac{\alpha}{q}S(s/q,u,y)-\beta S(s,x,a)\right]
   +2(l_e\cdot\xi)C_e+2(l_p\cdot\xi)C_p+2b Z C_z\\
 &\hspace{20mm}\ge .0002\int(x^2+y^2)+.0001|\xi|^2 .                         \tag{5}
 \end{aligned}
$$
Here are three choices for $(\alpha,\beta,l_e,l_p,b)$, with binary64 constants and exact arithmetic on them:
$$
 \begin{array}{c|c|c|c|c}
 1&.98&(.862,-2.824,.177-4(q-.765))&(-1.007,-.184,1.67-49(q-.765))&.535+7.5(q-.762)\\
 .70&1&(.97,-2.85,-.11)&(-.34,-.53,-.59)&.69\\
 1&1&(.78,-2.65,.23)&1.2(-1,1-q,1.5)&.55 .
 \end{array}
$$
The first two rows suffice for (2). The third has a pressure multiplier with a simple interpretation in terms of partial grounding below.

The replay is
~~~sh
leancap-run bash -c 'g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math ray-rate.cpp -o /tmp/ray-rate && /tmp/ray-rate'
~~~
The [checker](ray-rate.cpp) uses [the same matrix proof](ray-stress.md#matrix-check), including the same Taylor arithmetic, bare recursion, grid and per-entry integration allowance. For the strip verification there are three changes. First, use the new subtraction $.0002$ on both diagonal entries in the $x,y$ block. Second, the diagonal lower bounds there become
$$
 (-A(x))\big[\beta c-\alpha G(x)/(q_-c)\big]-.0002,\qquad
 B(x/q_+)\big[\alpha c/q_+-\beta G(x)/c\big]-.0002,
$$
where $x$ here is the frequency modulus and $c=.987$ as in the strip argument. Third, the off-diagonal is $\gamma(\alpha C_+/q-\beta C)$. Use $.34$ for the bound on $|\alpha/q-\beta|$ in the constant term and the first term of $J_b$ there, and multiply the second term of $J_b$ by $\alpha$. The strict slack in $.34$ covers rounding of the constant product with $.16$. All other bounds apply unchanged since $\alpha,\beta\le1$ and the entries of $l_e,l_p,b$ have magnitudes below $3$. The smallest lower bound on the strip determinant exceeds $.018$, and the final pivots in the three integral matrix checks exceed $.010$, $.046$ and $.012$, respectively.

### Passing to the nonlinear step

Take $x=X_i(s)$ and $y=Y_j(s/r)$ in (5). Let $u_{\rm act}=X_j(s/r)$ and $a_{\rm act}=Y_i(s)$. Thus the change of scale in the data is exact. In physical units write
$$
 k_r=h(s/r)/r,\qquad L_r=rL(s/r),\quad R_r=rR_0(s/r),\qquad
 F=s^2+L+x/h+w,\qquad F'=s^2/r+R_r+y/k_r+Z+w .
$$
Then
$$
 u_{\rm act}=k_r(w-w^2/F+Z-L_r),\quad
 a_{\rm act}=h(w-w^2/F'-R_0),\qquad
 K=\frac{k_r}{1+u_{\rm act}+y},\quad G=\frac{h}{1+x+a_{\rm act}} .
$$
Here $G,K$ are the two Green diagonals. The actual edge integrand is $G+K-2(w/F)K$.

We record uniform remainder bounds as (1) shrinks. The controls and $x,y$ can be varied independently in these formulas. Put $m_s=\min(1,s^{-2})$ and $b_s=|x|+|y|+m_s|\xi|$. The deviations $u_{\rm act},a_{\rm act}$ are $O(b_s)$ and their linear parts are precisely $u,a$ in (1) of the tangent estimate. For either deviation the pointwise remainder is bounded by
$$
 C\big[(|x|+|y|)^2+|\xi|(|x|+|y|)m_s+|\xi|^2 m_s\big].                       \tag{6}
$$
Indeed write the denominators as $h F=1-hR_0+h w+x$ and $k_r F'=1-k_r L_r+k_r(Z+w)+y$. They are bounded below in a uniform neighborhood of the reference, since at that point each is $1+\phi\ge1$. The terms involving $x,y$ after substitution in $u_{\rm act},a_{\rm act}$ have prefactor $h k_r w^2=O(m_s^2)$. The other terms and their first two control derivatives are $O(m_s)$, by the logarithmic derivative bounds on the bare functions in [the local cancellation](ray-gain.md#controlling-the-first-order-pressure-without-differentiating-the-input). This proves (6) and avoids any differentiation of $Y_j(s/r)$.

Consequently
$$
 \begin{aligned}
 \alpha\int S(s,X_j,Y_j)-\beta\int S(s,X_i,Y_i)
   &=\int [(\alpha/q) S(s/q,u,y)-\beta S(s,x,a)]+o(E_i),\\
 C_e&=O(E_i),\qquad C_p=r\Pi_j+O(E_i),\qquad Z C_z\le o(E_i).
 \end{aligned}                                                             \tag{7}
$$
To see the first equality, use $s/r$ for the frequency at $j$. The coefficients and $1/r$ change by $O(|\xi|)$ from the bare scale. The error in (6) has $L^1$ norm $O(E_i)$ by Cauchy–Schwarz and the bounded integral of $m_s$. Its $L^2$ norm is $O(\varepsilon \sqrt{E_i})$, where $\varepsilon$ is the bound in (1). These estimates suffice for the quadratic forms. The edge and singleton integrands have the same type of Taylor remainder as (6), by their formulas with prefactors $h,k_r$. The edge price is equal to the reference price. At the singleton use
$$
              Z\int(k_r-K)=(\textstyle\int h-t)Z\le0 .
$$
The first variation of $k_r-K$ is $k(u+y)$. For the pressure moment the physical integrand at $j$ is $v(s/r)u_{\rm act}+D_L(s/r)(u_{\rm act}+y)$. The variation of $v(s/r)$ costs $O(m_s|\xi|)$ since $v(s)=1+O(s^{-2})$ at infinity with the same decay for the logarithmic derivative. The same variation bound applies to $D_L(s/r)$. This proves (7).

Finally, (9) in [the local cancellation](ray-gain.md#controlling-the-first-order-pressure-without-differentiating-the-input) gives
$$
                           Q_i=\Pi_i-r\Pi_j=O(E_i).                           \tag{8}
$$
For this local version apply (6) directly to the integrand there. In particular $s^2(G-h)=-s^2 h(x+a_{\rm act})/(1+x+a_{\rm act})$ also has the stated type of remainder, since $s^2h\le1$. The constant and first-order terms all cancel at each frequency. This use of the identity needs no bounds from the rest of the chain.

For either of the first two rows of (5), take (1) sufficiently small to ensure $.75<r<.78$. Then
$$
 \alpha\Pi_j^2-\beta\Pi_i^2
 \ge .04\Pi_j^2-16 Q_i^2
$$
by $\alpha-\beta r^2>.091$ and the elementary square completion. Also $|l_p|\le3$, so $2|l_p\cdot\xi|r|\Pi_j|\le 5|\xi||\Pi_j|$. Thus using (5), (7) and (8) yields
$$
 \alpha\Phi_j-\beta\Phi_i
 \ge .0002(\|X_i\|_2^2+r\|Y_j\|_2^2)+.0001|\xi|^2
    +4\cdot10^5\Pi_j^2-5|\xi||\Pi_j|-o(E_i).
$$
The two terms involving $\Pi_j$ cost at most $.000016|\xi|^2$. The remaining slack absorbs the uniform remainder for sufficiently small (1). This proves Theorem 1.

## Consequences for actual profiles

**Theorem 2.** For the two-sided price profiles of [the uniform pressure estimate](ray-gain.md), the following hold with uniform constants in the stated price range.

1. On a sufficiently small block of the data (1), the squared control and response errors satisfy (3). On a sufficiently small block of **ratios** $(r_i,w_i/p_i,z_i/p_i)$ around $(q,d,0)$ one has the same conclusion after trimming a bounded number of sites at each end.
2. If an entire left tail of ratios stays sufficiently close to $(q,d,0)$, the profile is bare everywhere.
3. There is $\eta>0$ such that $\|X_m\|_2<\eta$ at one cut implies
$$
 E_{m+n}\le 52500\cdot .98^n\|X_m\|_2^2\qquad(n\ge0).                            \tag{9}
$$
At $t>t_*$ the singleton masses are then eventually zero. At $t=t_*$ the estimate includes the singleton masses without deciding which are positive. In either case $p_{m+n}/q^n$ converges to a strictly positive number.

Here and below the neighborhood sizes are existential. The rates and the constant in (9) are explicit.

For part 1, the incoming admittance is insensitive to data sufficiently far on either side of a nearly bare block, uniformly in frequency. On the right, the difference of two boundary admittances at distance $N$ is bounded in site units by a constant times $p_{i+N}/p_i$. Indeed the edge bound controls the right boundary value, and every intervening parallel sum is $1$-Lipschitz in the load in physical units. On the left use the equivalent resistance map, again $1$-Lipschitz in physical units, from the crossing edge at the far boundary. The resistance in site units is bounded there by a constant times $p_i/p_{i-N}$. For this use
$$
 p_k\sum_{\ell<k}w_\ell^{-1}\le 2.22\sum_{n\ge1}550001\,(1-1/4000)^n
$$
from (2) of [the uniform estimate](ray-gain.md) and [the adjacent bounds](ray-shares.md). At the final site the incoming conductance is bounded above by its entering edge, so the resistance error bounds the admittance error up to a constant. Thus one may first choose $N$ large with the geometric ratios at most $.8$ on the block. On the remaining fixed window the normalized admittances approach their bare values as the ratios approach the reference, uniformly on compact frequency intervals by continuity. Uniform boundedness of the admittances and $h=O((1+s^2)^{-1})$ control the high-frequency tails in both norms of (1). This proves part 1.

For part 2, use part 1 far enough to the left. The $\Phi_i$ are bounded by the uniform bounds on the admittances and on $h$. Hold the right endpoint fixed and let the left endpoint tend to $-\infty$ in (3). Thus $E_i=O(.70^{-i})$ as $i\to-\infty$. All three ratio errors are therefore $O(.70^{-i/2})$ there. Since $.70<q$, the [finite-distance rigidity corollary](ray-rigidity.md#the-trace-deficit) applies, including at the critical price. In that comparison the squared singleton differences are divided by the sum of column masses. This proves part 2.

For part 3 let $U_i^*$ be the post-shunt pressure excess of [the uniform estimate](ray-gain.md). We use the uniform relations
$$
 E_i\asymp U_i^*,\qquad |\Phi_i|\lesssim U_i^*,\qquad
                       r U_j^*\le U_i^*.                                  \tag{10}
$$
Indeed $U_i^*\le4.5\|X_i\|_2^2$, and the converse bounds for all terms in $E_i$ follow from (7) of that estimate, since $r$ is bounded above and away from zero. The same comparison controls $\|Y_i\|_2^2$. The bound on $\Phi_i$ then follows from the moment estimate there and boundedness of $U_i^*$.

When $U_i^*$ is sufficiently small, (1) holds and $r\ge.75$. For the supremum norms, small $L^2$ norm implies small supremum uniformly in this family. On compact subintervals of $s>0$ use the uniform derivative bounds for positive mixtures of $s^2/(s^2+\lambda)$ of uniformly bounded mass. The large-frequency tails are uniformly small by the bound on $h$. At zero use the uniform increment bounds from (4) and its reflected form for the other incoming admittance. The shunts add constants and do not affect those bounds.

Fix $\delta>0$ such that $U_i^*<\delta$ suffices. Suppose $U_m^*<\delta$ and let $n>m$ be the first index with $U_n^*\ge\delta$. For $m\le i<n$, (3) and (10) give, with $C$ independent of the interval,
$$
 .75^{n-i}U_n^*\le U_i^*
 \le C\big[.98^{i-m} U_m^*+.70^{n-i-1}U_n^*\big].
$$
Choose a fixed $N$ so that $C\cdot .70^{N-1}<.75^N/2$. If $n-m\ge N$, apply these bounds at $i=n-N$ to get $U_n^*\le2 C\cdot .75^{-N} U_m^*$. For a shorter interval use the first inequality alone at $m$. Thus a sufficiently small $U_m^*$ prevents any such exit. We can now let the right endpoint go to infinity in (3). By (4) this proves (9).

Summability of the log-ratio errors gives the positive mass limit. Also $z_{m+n+1}/p_{m+n+1}=Z/r$ at that transition. All ratios converge to the bare values, so the incoming admittances converge uniformly on compact frequency intervals by the proof of part 1. The full diagonal response is uniformly bounded near zero by (2) of the pressure estimate and the static resistance bound, and is at most $1/s^2$ for $s>0$. Thus the singleton price converges to $\int h$, strictly below $t$ if $t>t_*$. This proves all assertions.

**A ray on a finite core.** If the ratios on an actual grounded ray with the price equations are already known to tend to $(q,d,0)$, (9) holds from every sufficiently late $m$. This last statement uses only Theorem 1. The incoming admittances are uniformly bounded on the late tail. The normalized incoming resistance on the left is bounded there because at a fixed initial cut the physical resistance is finite and, moving right from that cut, it increases at most by the sum of the successive edge resistances. In column units this sum is bounded geometrically by eventual $r<.8$. Thus the proof of part 1 still shows that (1) holds eventually. The endpoint quantities are bounded and (3), (4) apply. In particular knowing ratio convergence gives actual asymptotics $p_n=c q^n(1+O(.98^{n/2}))$ with $c>0$, including at $t=t_*$.

## A second way to realize the pressure multiplier

The last row of (5) admits a scalar realization which avoids the large coefficient on $\Pi^2$. It gives a separate local inequality. Put
$$
 L_0=L(0)=d(1-q)/q,\qquad \theta=1.5 q L_0\in(0,1).
$$
Let $C_i>0$ be the left static admittance, including the current shunt, when every singleton mass has been multiplied by $\theta$ and all other masses are unchanged. As always use the local column as unit. Equivalently one can start at an arbitrary positive value and use
$$
 r C_j=\frac{w C_i}{w+C_i}+\theta Z .
$$
Define
$$
 \lambda_i=2\cdot1.2q\,(1-L_0/C_i),\qquad
 P_i=\int S(s,X_i,Y_i)+\lambda_i\Pi_i .
$$
For $C_i$ sufficiently close to $L_0$ and (1) sufficiently small, uniformly,
$$
                          P_j-P_i\ge .00004 E_i .                           \tag{11}
$$

In fact the exact expression for the coefficient difference is
$$
 \frac{\lambda_j-r\lambda_i}{2\cdot1.2q}
 =1-r-\frac{rL_0}{w}
  +\frac{rL_0\theta Z(1/C_i+1/w)^2}{1+\theta Z(1/C_i+1/w)}.
$$
At $C_i=L_0,\xi=0$ its first-order part is $-R+(1-q)W+1.5Z$. In particular
$$
 \lambda_j-r\lambda_i
  =2r l_p\cdot\xi+O\big((|C_i-L_0|+|\xi|)|\xi|\big)
$$
for the third row in (5). Use (7), (8) and
$$
 \lambda_j\Pi_j-\lambda_i\Pi_i=(\lambda_j-r\lambda_i)\Pi_j-\lambda_i Q_i .
$$
Here $|\Pi_j|=O(\sqrt{E_i})$ by (7) and boundedness of the tangent functional $C_p$. The extra error is therefore $O(|C_i-L_0| E_i)+o(E_i)$, proving (11). This calculation only proves the estimate locally. The exact coefficient formula also holds for large changes of the ratios.
