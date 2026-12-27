# How far can an active singleton occur?

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

## A uniform cutoff after entry

Use the [log variables of the translated estimates](ray-tube.md#variables-and-the-two-estimates). Write $q_t,d_t$ for the bare ratios at price $t$, $\sigma=\log(q_{t_*}/q_t)$, $g=t(1-F(\sqrt{q_t}))\ge1.14\sigma$. Here $t_*$ denotes the free-singleton threshold, $0<\sigma\le.0065$. On a physical ray let
$$
   q_i=p_{i+1}/p_i,\quad d_i=w_i/p_i,\quad
   D'_i=\log(q_i/q_t),\quad V'_i=\log(d_i/d_t)-D'_i/2,\quad e_i=z_i/p_i.
$$

**Theorem 1.** Suppose at all $i\ge n$ that the column and forward edge prices equal $t$, $e_i\ge0$ and $e_i(b_i-t)=0$, with no further condition on the singleton price $b_i$. Suppose also
$$
   |D'_i|\le.005,\qquad |V'_i|\le.001,\qquad e_i\le.0008,\qquad
   p_n/J_n(0)\le12,                                                   \tag{1}
$$
where $J_n$ is the input from the left excluding both local shunts. Require that the prices use the electrical formulas with this input, $J_n(s)\ge J_n(0)$.

* If $\sigma>.0002$ then $b_i<t$ from $i=n+366$ onwards.
* For $0<\sigma\le.0002$ put $r_0=1$, $r_{j+1}=.60r_j^2+.004r_j$. As soon as $\sigma>.0002r_j$ one has $b_i<t$ from $i=n+120+148j$ onwards.

In particular **no singleton at column 1570 or later can be active** for any solution furnished by the [fork continuation boxes](fork-coverage.md#from-the-geometry-checks-to-translated-rigidity) in the lower cylinders. The same factorization permits simultaneous insertion of all those singleton rows. The optimizing probability is unique by [the finite-core theorem](ray-rigidity.md#realization-on-a-finite-core).

Indeed $n=m+48\le118$ works in those boxes. The [threshold separation](fork-prices.tex#L12-L21) gives $t-t_*>2.73\cdot10^{-20}$. Throughout $q_t\le x\le q_{t_*}$ the absolute derivative of $T(\sqrt x)$ in $\log x$ is less than $.02\cdot1.28$, as checked below. Thus $\sigma>10^{-18}$. We have $.0002r_9<2\cdot10^{-19}$. This cutoff is an upper bound, with no sharpness assertion.

## Errors from changing the past

Use the normalized resistance $R_i(s)=p_i/J_i(p_i s)$. Then
$$
 R_{i+1}(s)=q_i\left(1/d_i+
    \frac{R_i(q_i s)}{1+(e_i+(q_i s)^2)R_i(q_i s)}\right).
$$
All profiles used below have $.758\le q_i\le.778$, $.85\le d_i\le.89$ in their compared portions by [the branch estimates](ray-tube.md#a-finite-analytic-model-for-the-prices). The upper bound of 12 persists, and after one step $R_i>.85$. For identical local ratios and shunts the sup norm distance of the two functions contracts by a factor $.778$ or better.

At the first common site let that distance be $E$. For any site $k$ steps later with $k\ge1$, the change in any of its three prices is bounded by $1.2 E(.778)^k$. Indeed in units of the tested site this is a change of input with the rest of the right side fixed. The difference of diagonal responses is bounded by
$$
 \frac{E(.778)^k}{(1+.85s^2)^2}.
$$
This follows by writing the response as $R/(1+R\cdot\text{load})$. For the edge one can use the same bound by the rank-one resolvent identity and the maximum principle at the two endpoints. For the column multiply by $s^2$. Integrating with the factor $1+s^2$ costs $(1+.85)/(2\cdot.85^{3/2})<1.2$.

We also use a comparison with the bare input $R^\circ$ at the same price. If
$$
  |D'_i|\le .00523 r,\qquad |V'_i|\le.00062 r,\qquad 0\le e_i\le.0008r,
                       \qquad 0<r\le1,
$$
then, writing $E_i=\|R_i-R^\circ\|_\infty$,
$$
                 E_{i+1}\le.778 E_i+.08r .                            \tag{2}
$$
First replace $R_i$ by $R^\circ$. In this last function $R^\circ\le1/.24<4.2$ and the absolute log derivative in frequency is at most two by the [positive mixture representation](ray-tube.md#variables-and-the-two-estimates). The quotient inside the recurrence has the same derivative bound as a function of $q_i s$, by adding the parallel shunts in conductance form. Thus the change from bare parameters on this input is bounded by
$$
 .778(1/.85+3\cdot4.2)\,|D'_i|
 +(.778/.85)(|V'_i|+|D'_i|/2)+.778(4.2)^2 e_i < .08r.
$$
One can integrate along the segment of log ratios and ordinary shunt parameters. For a whole-line profile with these bounds the input distance is at most $.08r/(1-.778)<.37r$ everywhere, by iteration from the left.

## A local form of the three price estimates

Use the finite convolutions of [the translated proof](ray-tube.md#combining-the-price-equations),
$$
 (D',V',e)=S y,\quad y=(u,v,e),\quad
 f=W(\Phi(x)-\Phi(x^0)),\qquad \Phi=(c,-a,-b).
$$
Thus $S$ adds two convolutions of the shunts to the spine variables, with coefficient sums below $5.84$ and $.69$ in absolute value. The inverse subtracts the same convolutions. Here $c,a$ are column and edge prices. The radii of $W,S$ are 60 and 28. For a solution, wherever all the sampled spine prices agree, $f=(0,0,t-b-g)$ by the exact last column of $W$.

First extend $(D',V',e)$ in (1) to the left of $n$ by zeros. The whole-line estimates apply to this list. At sites $i\ge n+160$ the difference between $f$ and the same expression on the actual ray is less than $2\cdot10^{-8}$, since
$$
 1.2\cdot12\cdot86\cdot(.778)^{100}<2\cdot10^{-8}.
$$
Let $(h,r_1',r_2',s_3)$ denote the first applicable row of [the four ranges](ray-tube.md#variables-and-the-two-estimates), with $\lambda=1$. The first two estimates have margin $10^{-7}$ by the tests in <code>certify</code>. Thus $|u_i|\le r_1'$, $|v_i|\le r_2'$ at these sites.

At $i\ge n+366$ the second estimate there, $f_{3,i}\ge .228e_i-s_3$, now applies. To explain the locality precisely, the frozen model for all sampled outputs uses only $x$ within radius $60+118$ of $i$. Its substitution by $S y$ therefore requires the improved bounds on $y$ only within radius $206$. For the window and quadrature error the original global bounds on the zero extension of $(D',V',e)$ still apply. The same proof gives the second estimate on this restricted set of sites. For $\sigma>.0002$ in each of the three ranges, $1.14\sigma>s_3+2\cdot10^{-8}$. This proves the first assertion.

For the rest take $0<\sigma\le.0002$. Use the following more precise bounds, with $P=(.00055,.000065,.0008)$. For each $0<r\le1$ and $\sigma\le.0002r$, take an arbitrary whole-line $y$ satisfying $|y|\le rP$ and $e\ge0$. Set $(D',V',e)=S y$. Then
$$
 \begin{pmatrix}|f_1-u|\\ |f_2-v|\\ .228e-f_3\end{pmatrix}
 \le
 r^2\begin{pmatrix}.00013\\.000011\\.000105\end{pmatrix}
 +r\begin{pmatrix}5\cdot10^{-7}\\4\cdot10^{-8}\\6\cdot10^{-7}\end{pmatrix},
 \qquad
 \max_a\sum_{k,b}|W_{ab}(k)|(.778)^{\min(k,0)}<600.                    \tag{3}
$$
These are bounds on trial configurations. No equations or availability restrictions are needed. The sup norm displacement from the **critical** bare state is below $.0054r$, so all error estimates apply.

For (3), use the second calculation of the first range of the translated proof but keep all three errors. Exploit the scaling already used there. The linear error, including the window and quadrature error and roundoff in that part, scales by $r$. Every other term scales by $r^2$ or better. This follows by using $\lambda=r$ in the homogeneous remainder estimates. For the quadratic allowance in (3) we can even include all linear allowances a second time, using the **total** error from the unit calculation. The weights for $W$ use the convention that a negative shift samples a site to the left. As a result the same extension argument already gives $|y_i|\le P$ at $i\ge n+120$, since $1.2\cdot12\cdot600\cdot(.778)^{120}<10^{-8}$. Use the matrices and the initial estimate checked together with (3).

## Iteration on the physical ray

Write $N_j=n+120+148j$. Fix $y$ defined by the first zero extension and $S^{-1}$. Until the asserted stopping time we show
$$
      |y_i|\le r_j P\quad(i\ge N_j),\qquad E_{N_j+28}\le100r_j.
$$
This holds at $j=0$ by the preceding bounds and $R_i\le12$. Suppose $r=r_j$ and $\sigma\le.0002r$. To apply (3) set $y$ to zero strictly before $N_j$, leaving it unchanged thereafter. After applying $S$ this gives the actual parameters from $N_j+28$ on. The whole-line parameters satisfy (2)'s hypotheses by
$$
       .00055+5.84\cdot.0008<.00523,\qquad
       .000065+.69\cdot.0008<.00062.
$$
Hence the two input resistances at $N_j+28$ differ by at most $101r$ in sup norm, comparing each to bare. For $i\ge N_{j+1}$ a term at shift $k$ in $W$ samples a price at distance at least $120+k$ from the common site. This is at least 60 even at the earliest sample. Hence the resulting error in component $a$ of $f$ compared to the actual ray is bounded by
$$
\begin{aligned}
 &1.2\cdot101r\sum_{k=-60}^{60}\sum_b |W_{ab}(k)|(.778)^{120+k}\\
 &\qquad \le 1.2\cdot101r\cdot(.778)^{120}
            \sum_{k=-60}^{60}\sum_b |W_{ab}(k)|(.778)^{\min(k,0)}
 < 10^{-8}r ,
\end{aligned}
$$
using the **weighted** row bound 600 of (3).
In particular (3) yields, for $r'=.60r^2+.004r$,
$$
   |u_i|<.00055r',\qquad |v_i|<.000065r',\qquad
   t-b_i>g+.228(e_i-.0008r').
$$
If $\sigma>.0002r'$ this last inequality gives strict slack everywhere from $N_{j+1}$ on. Otherwise complementarity gives $e_i\le .0008r'$ there. By (2) on the actual parameters,
$$
 E_{N_{j+1}+28}\le (.778)^{148}\cdot100r+.37r<100r'.
$$
This proves the induction and Theorem 1. In particular, if the threshold itself is included with $\sigma=0$, the iteration gives convergence to the bare ratios at an explicit exponential rate, without a strict-slack conclusion. The same proof works anywhere on a two-sided profile with (1).

## Checking the constants

Run [the extra calculation](ray-depth.py) with [ray-tube.py](ray-tube.py) in this folder.
~~~sh
leancap-run env OPENBLAS_NUM_THREADS=1 python3 -B ray-depth.py
~~~
The bounds on $r_9$ use 64-digit arithmetic rounded upwards by adding $10^{-58}$ after each quadratic step. For the price slope use $A=\sum_{j\ge0}\sigma_1(2j+1)x^j$ as in [the price bands](fork-coverage.md#from-the-geometry-checks-to-translated-rigidity). Then
$$
     -2\frac{d\log T(\sqrt x)}{d\log x}
            =\frac{x A'}{A}-\frac{x}{1+x}-\frac{2x}{1-x}.
$$
On each interval of length $.0001$ in $[.763,.769]$, take $x A'$ at the right and all other quantities at the left. The exact integer test gives less than $.04$. For the numerator series from 441 on, use $j(2j+1)^2 x^j$ with successive ratio below $.8$. The slope has the other sign bound by monotonicity.

The program reproduces the initial and transformed calculations with [the same arithmetic allowances](ray-tube.md#arithmetic-and-replay). The separate linear error consists of the linear residual bound on $P$, its $10^{-6}\max P$ arithmetic charge, and the absolute row product with
$(.0054+.0002)(10^{-6}+5\cdot10^{-8}\,J_{\rm abs})$.
The returned total and linear bounds are below
$$
       (.000122,.0000091,.000102),\qquad
       (4.48\cdot10^{-7},3.05\cdot10^{-8},5.31\cdot10^{-7})
$$
respectively. In the additional positive dot products, powers and reductions for the weight and separate linear tests, $10^{-10}$ relative error suffices (up to 400 terms, exponents at most 60 in absolute value). The maximum weighted row sum was below 543.
