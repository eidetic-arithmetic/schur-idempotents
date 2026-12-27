# Rigidity from a ceiling on singleton prices

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use a stationary law of the translated incidence profiles from [the scalar calibration](ray-pair.md). Put
$$
 R_i=\sum_{j<i}\frac1{w_j},\quad
 x_i=\sqrt{1+\frac1{w_iR_i}},\quad \zeta_i=z_iR_i,\qquad
 t_*\le t\le 1.2751590669 .
$$
Use the unmarked homogeneous comparison at the **same price** $t=T(\sqrt q)$, with $r=q^{-1/2}$, $\omega=(1+q)/(2(1-q))$, $A=X_0$, $B=Y_0=A^{-1}$, $b=B_{00}$ and $g=t-b$. In particular $.763<q<.769$, $1.141<r<1.145$ by the [cut](ray-cuts.md#combining-the-two-estimates) and [scalar](ray-pair.md#checking-the-constants) bounds. We have $0\le g<.01$ by the [crossing](lambert.tex#L65-L102) and the check below.

**Theorem.** The profiles are almost surely unmarked and geometric if
$$
 Y_{ii}\le b+.030,\qquad \zeta_i\le .20g                                  \tag{1}
$$
almost surely. This includes the case $z_i=0$, $Y_{ii}\le t+.020$, at all sites. There is no restriction on the fluctuations of the edge or column ratios.

In fact let
$$
 u_i=Y_{ii}-b,\qquad V_i=\min(u_i,.03),\quad D_i=(u_i-.03)_+,
 \qquad \sigma_i=(\zeta_i-.20g)_+ .
$$
Then
$$
 .0005\,\mathbb E\big[(x_i-r)^2+V_i^2\big]
       \le 1200\,\mathbb E\big[D_i^2+\sigma_i^2\big].                       \tag{2}
$$

The main ingredient is a bound using just the two price equalities, independent of the mass equations. It strengthens [the diagonal error bound](ray-penalty.md) near the reference. For $\tau C=\mathbb E C_{00}$, $E=Y-B$, set
$$
 \mathcal P(u)=\sup_{d\le .04}(d u-.181d^2).
$$

**Diagonal estimate.** Suppose $X$ and $Y=X^{-1}$ are stationary real symmetric positive bounded Grams on $\mathbb Z$, with uniform bounds and with
$X_{ii}=v_i^*Yv_i=t$ for $v_i=\delta_i-\delta_{i+1}$. Then
$$
 \boxed{\quad \omega\,\tau A E X E A\ \ge\ \mathbb E\mathcal P(u_i).\quad}    \tag{3}
$$
Here $\mathcal P(u)=u^2/.724$ up to $u=.01448$, then $\mathcal P(u)=.04u-.0002896$.

## A dual trace inequality

Write $\nabla\delta_i=v_i$. For any jointly stationary, uniformly bounded real sequence $d_i\le .04$, put
$$
 \lambda_i=L\sum_j q^{|i+1/2-j|-1/2}d_j,\qquad
 \kappa_i=d_i+\frac{\lambda_i+\lambda_{i-1}}2,\qquad L=4.5 .
$$
Use the same symbols for diagonal matrices. Define
$$
 P=\omega I-\kappa,\quad N=d+\nabla\lambda\nabla^*-A\kappa A,\quad K=NB.
$$
We will prove
$$
 P\succeq 2.11 I,\qquad BK\preceq .40P,\qquad \tau K^* B K\le1.20\,\mathbb E d_i^2.   \tag{4}
$$

Set $H=P^{1/2} A P^{1/2}$, $T=P^{-1/2}BK P^{-1/2}$ and
$F=P^{1/2}\sqrt{I-T}\,P^{1/2} A$. Then
$$
 F^*P^{-1}F=A P A-N=\omega A^2-d-\nabla\lambda\nabla^* .
$$
Expanding the squared norm in trace per site of
$P^{1/2} X^{1/2}-P^{-1/2} F Y^{1/2}$ gives
$$
 \tau P X+\tau(\omega A^2-d-\nabla\lambda\nabla^*)Y
 \ge 2\tau H\sqrt{I-T}
 \ge 2\tau H-\tau H T-\frac{\tau H T^2}{(1+\sqrt{.60})^2}.
$$
The last bound follows by rationalizing the scalar square root and $T\preceq .40 I$. We can cycle the trace of stationary bounded operators by Cauchy–Schwarz on each row and column and translation of each term. Square roots of the positive operators retain stationarity by continuous functional calculus.

Now $\tau H=t\tau P$, $\tau H T=\tau NB=b\tau d+t\tau\lambda-t\tau\kappa$ and
$\tau H T^2=\tau P^{-1} K^*B K$. Also $\tau A^2 Y=t+\tau A E X E A$ by expanding $E=Y-B$. Substitution gives
$$
 \omega\,\tau A E X E A
 \ \ge\ \mathbb E[d_i u_i]-\frac{1.20\,\mathbb E d_i^2}{2.11(1+\sqrt{.60})^2}.
$$
The coefficient of $\mathbb E d_i^2$ is less than $.181$. Optimize pointwise to obtain (3).

## A single site and the two operator estimates

Write $A_n,B_n$ for the Toeplitz coefficients at distance $n$, and put
$$
 S_n=1+q+\dots+q^{2n},\qquad m_n=\frac{tq^n}{2 S_n},
 \qquad s=\frac{L(1+q)}{2q}.
$$
Thus $B_n=\sum_{j\ge n}m_j$, $A_0=t$ and
$A_n=-tq^{2n-1}/(S_n S_{n-1})$ for $n>0$ by the [bare formulas](lambert.tex#L65-L102).

Take $d_i=\mathbf1_{i=0}$ in $\kappa$ and $K$, and denote the resulting matrices by $p$ and $J$. Then $p_0=1+L$, $p_i=s q^{|i|}$ otherwise. The entries $J_{ij}$ vanish for $ij>0$. The other entries are
$$
\begin{aligned}
 J_{00}&=b-t,\\
 J_{0j}&=B_{|j|}-L(q^{-1}-1)m_{|j|}\quad(j\ne0),\\
 J_{i0}&=A_{|i|}(s-1-L)\quad(i\ne0),\\
 J_{ij}&=A_{|i|+|j|}\,s(q^{-|j|}-q^{|j|})\quad(ij<0).
\end{aligned}                                                              \tag{5}
$$
Indeed $K=dB+\nabla\lambda\nabla^*B-A\kappa$. If $i>0$, row $i$ of $\nabla\lambda\nabla^* B$ agrees with that for geometric edge masses $Lq^j$ on the entire line, hence has entries $A_{|j-i|}s q^j$ by the bare identity $LY=XP$ with the corresponding geometric column masses $s q^j$. This gives the formulas on this side. Row zero differs from the geometric case by the left edge mass change $L(1-q^{-1})$, giving the second line at $j>0$. Use reflection and $m_0=t/2$ for the remaining entries.

The numerical checks below give
$$
 p^{-1/2}B J p^{-1/2}\succeq -.40 I,\qquad
 \sum_{n\in\mathbb Z}\left|\sum_{i,j}J_{ij}(BJ)_{i+n,j+n}\right|<1.20 .        \tag{6}
$$
The first refers to the bounded matrix given entrywise by scaling. The second proves the trace bound in (4) by expanding $K$ in translates of $J$. In fact the signed coefficient at lag $n$ multiplies $\mathbb E[d_i d_{i+n}]$, whose absolute value is at most $\mathbb E d_i^2$. All expansions converge absolutely by the decay in (5).

The sum of the translates of $p$ is $kI$ with $k=1+2L/(1-q)\in(38.9,40)$. This gives $P\succeq(\omega-.04 k)I\succeq2.11I$. Summing the positive matrices $BJ+.40 p$ against the coefficients $d_i\le.04$ gives
$$
 BK+.40\kappa\preceq
 .04\big[B^2+(k-1)B\Lambda B-.60 k I\big],\qquad
 \Lambda=\nabla\nabla^*.
$$
Here $B^2+(k-1)B\Lambda B\preceq60 I$. To see this write $x$ for the symbol of $A$, $c=x(0)=t(1-q)/(1+q)$ and $v=2-2\cos\theta$. Since the coefficients of $A^2$ are positive at distances $n\ge2$ by [the scalar calibration](ray-pair.md#positivity-for-the-homogeneous-comparison), $2-2\cos(n\theta)\le n^2v$ gives
$$
 x(\theta)^2\ge c^2+c x''(0)v\ \ge\ .165^2+.65 v.
$$
The last constants are checked below. Thus $(1+(k-1)v)/x(\theta)^2\le60$. Since $.04(60-.60\cdot38.9)<.40\omega$, this proves the other bound in (4).

## Combining the two-site bounds

We use the notation of [the scalar estimate](ray-pair.md#the-scalar-estimate) on a fixed pair $i,j=i+1$. Put $x=x_i\in(1,1.30)$ by [the adjacent voltage bound](ray-ratio.md), $h=x-r$, and use $f,f_1,f_2$ from the expansion without shunts. In sums over the two endpoints write $F_i=f_1(x)$, $F_j=f_2(x)$, and let $l'$ denote the other endpoint for $l=i,j$. We have $.1<F_l<.54$ by the check below and [the bounds on both slopes](ray-pair.md#no-shunt-terms-in-the-pair). Let $\Phi_i$ be the scalar in (1) of that comparison. It satisfies
$$
 \mathbb E\left[\Phi_i+\tfrac12\big(\mathcal P(u_i)+\mathcal P(u_j)\big)\right]\le0      \tag{7}
$$
by (3) and the error term retained in the comparison.

Dropping the nonnegative quadratic in the no-shunt expansion and using the [shunt tangent](ray-pair.md#the-effect-of-the-shunts) gives
$$
 \Phi_i\ \ge\ f h^2+\sum_{l=i,j}
 \left[h F_l u_l+\zeta_l\big(.23g-.07|u_{l'}|-Q |h|\big)-.52\zeta_l^2\right],
 \qquad Q=\begin{cases}.08&h<0,\\ .41&h\ge0.\end{cases}              \tag{8}
$$
For clarity, the diagonal entries of $U_0 D^{-1}$ in that tangent exceed $.8$. The off-diagonal deviations in the two rows are $c_\circ h+x(u_i+u_j)/2$ and $-c_\circ h/(xr)+(u_i+u_j)/(2x)$. Each coefficient of $u_i+u_j$ after multiplication by the corresponding entry of $U_0 D^{-1}$ has absolute value below $.07$ since $1<x<1.30$. The diagonal gain less the same-end cost and $(t-b)/2$ therefore gives $.23g$ using $\zeta_l u_l=\zeta_l g$. The remaining losses are $.08|h|$ on the lower side, $.41h$ on the upper, and $.26(\zeta_i+\zeta_j)^2\le .52(\zeta_i^2+\zeta_j^2)$.

Write $\zeta_l=s_l+\sigma_l$, with $s_l\le .20g$. Then
$$
 .52\zeta_l^2\le .65s_l^2+2.6\sigma_l^2\le .13s_l g+2.6\sigma_l^2 .
$$
Use the following bounds on the other products, all by completing squares:
$$
\begin{aligned}
 .07s_l |V_{l'}|&\le .08 s_l g+.0032 V_{l'}^2,&
 .07s_l D_{l'}&\le .01 s_l g+.025 D_{l'}^2,\\
 .07\sigma_l |V_{l'}|&\le .003 V_{l'}^2+.41\sigma_l^2,&
 .07\sigma_l D_{l'}&\le .035(D_{l'}^2+\sigma_l^2),\\
 .41|h|\sigma_l&\le .000125 h^2+337\sigma_l^2,&
 .54|h|D_l&\le .000125 h^2+584D_l^2 .
\end{aligned}
$$
For $v\le.03$ we have $\mathcal P(v)\ge v^2$. Set
$$
 \delta=.0392,\quad a=.185,\qquad
 P_*(v)=\sup_{y\le\delta}(y v-a y^2).
$$
Then $\mathcal P(u_l)\ge\mathcal P(V_l)$ and $.98\mathcal P(V_l)\ge P_*(V_l)$ by scaling the dual variable, since $.181/.98<.185$. Thus (8) gives
$$
\begin{aligned}
 \Phi_i+\sum_{l=i,j}\mathcal P(u_l)/2
 \ \ge\ &(f-.0005)h^2+
  \sum_{l=i,j}\left(h F_l V_l-Q|h|s_l+P_*(V_l)/2\right)\\
 &+\sum_{l=i,j}\left(.003 V_l^2-600(D_l^2+\sigma_l^2)\right).
\end{aligned}                                                           \tag{9}
$$

For each endpoint let $G=F_l$. If $h\ge0$, its term on the first line is at least $-2a G^2 h^2$. Indeed if $s_l>0$, $V_l=g$ and $G>.1>.20Q$. Otherwise take $y=-2hG$. For $h<0$ use the bound $-h^2\ell$ with
$$
 \ell=\max\left\{2a(G+.016)^2,\quad
        \frac{.03G}{-h}-\frac{\delta(.03-a\delta)}{2h^2}\right\},             \tag{10}
$$
omitting the second entry when $-2hG<\delta$. If $s_l>0$, $V_l=g<.01<2a\delta$, so $P_*(V_l)=V_l^2/(4a)$ and the first entry suffices by completing the square. Here $.016=.20\cdot .08$. For $s_l=0$ take $y=\min(-2hG,\delta)$, using $V_l\le .03$ in the capped case.

With $\ell=2aG^2$ on the side $h\ge0$, our scalar check is
$$
                  f\ge .001+\ell_i+\ell_j.                                 \tag{11}
$$
Applying (11) to (9) and then taking expectations in (7) proves (2). Under (1) we get $x_i=r$ and $u_i=0$ almost surely. The shunts vanish by (1) if $g=0$, and by complementarity otherwise. Constant $x_i$ implies constant edge ratio $q$ since $R_{i+1}/R_i=x_i^2$ and $w_i R_i=1/(x_i^2-1)$. The diagonal price identity $p_i=z_i+w_i g_i+w_{i-1}(1-g_{i-1})$ with $g_i=(t+Y_{ii}-Y_{i+1,i+1})/(2t)$ then gives $p_i=(w_i+w_{i-1})/2$. This proves the theorem.

## Checking the bounds

Use [the interval checker](ray-diagonal.cpp) as follows.

~~~sh
leancap-run g++ -O3 -std=c++17 -fno-fast-math -ffp-contract=off ray-diagonal.cpp -o /tmp/ray-diagonal
leancap-run /tmp/ray-diagonal
~~~

It prints

~~~text
checked 160 operator intervals, upper estimate 1.18062
checked 16384 radial intervals, margin 0.000285564 at 1.145
~~~

The arithmetic, bare series, cosine bounds and quadrature used for (11) are as in [the scalar calibration checker](ray-pair.md#checking-the-constants). In particular the basic operations at nearest binary64 are widened by $2^{-49}$ times the absolute value plus $10^{-250}$, and decimal inputs passed through the function named dec are widened by $10^{-14}$. In the radial calculation the same subdivision of $r$ and the same polynomial coefficients apply. The code also checks $t-b<.01$ there. It divides $1\le x\le1.30$ into $600$ equal parts, checks $F_l>.1$, and evaluates (11) after multiplying by $x^2(x^2-1)$. The left numerator is expanded in $x-1$. In (10) the second entry is a concave quadratic in $1/(-h)$. The code may use the global maximum if its vertex intersects that interval. The diagnostic margin is for the multiplied inequality.

### The operator calculations

The first check uses $160$ parts of $.763\le q\le .769$, and sums $q^j/S_j$ and $(2j+1)q^j/S_j$ through $j=296$. The tails are less than $10^{-27}$ and $10^{-26}$ by geometric summation. For $c x''(0)$ use $-2c\sum_{j=1}^{148}j^2 A_j$ as a lower bound. The routine checks the stated bounds on this number, $c$ and $k$.

Use $U=74$, and let $J'$ be (5) with entries outside $[-U,U]^2$ set to zero. For the second bound in (6) the check uses $J'$ and sums the absolute autocorrelations through lag $2U$, above which they vanish. For the first bound it takes the lower triangle of the central square of $p^{-1/2}BJ'p^{-1/2}$ and fills in the upper triangle by reflection. After adding $.39I$ all pivots are checked positive by symmetric elimination with interval arithmetic. The following estimates justify both truncations.

We have $|A_n|\le .8q^{2n}$ for $n\ge1$ and $0<B_n\le1.28q^{|n|}$ at every distance, by the series and $B_0=b\le t$. For (5) use $|A_n|\le .74q^{2n}$ for $n\ge1$, since $1.276/(.763(1+.763+.763^2))<.74$. Thus
$$
 |J_{ij}|\le4q^{2|i|+|j|},\qquad
 \sum_{i,j}|J_{ij}|<120,\qquad \sum_{i,j}|J_{ij}-J'_{ij}|<4\cdot10^{-7}
$$
by two geometric series. As $\sum_n B_n=1/c<6.1$, the error in the sum of absolute autocorrelations is at most $2\cdot120\cdot6.1\cdot4\cdot10^{-7}<.001$. The code requires the truncated value below $1.19$.

Finally $p_i\ge 5q^{|i|}$. The normalized matrix has entries bounded by
$$
 |(p^{-1/2}BJp^{-1/2})_{ij}|
 \le 8 q^{(|i|+|j|)/2},
$$
since $\sum_l q^{|i-l|+2|l|}\le q^{|i|}(1+q)/(1-q)$ and $1.28\cdot 4(1+q)/(5(1-q))<8$. The omitted rows and columns have combined Hilbert–Schmidt norm below $.005$ using
$8\sqrt{4q^{75}(1+q)/(1-q)^2}$. Inside the central square, the omitted terms from $|l|>74$ in the product $BJ$ cost at most
$$
 \frac{1.28\cdot4}{5}q^{-37}\frac{2q^{150}}{1-q^2}<10^{-11}
$$
per normalized entry, using $B_{i-l}\le 1.28$ and the bound on $J_{lj}$. The same error holds in the reflected triangle since $BJ$ is symmetric. The total norm error is therefore below $.01$, as required for (6).
