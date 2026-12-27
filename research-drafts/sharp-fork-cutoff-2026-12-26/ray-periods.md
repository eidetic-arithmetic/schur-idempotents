# Eliminating short periods in the translated ray equations

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

## The periodic question

Use the [whole-line prices](ray-linear.md#the-transition-on-the-whole-line) of an incidence ray. Normalize an edge row to be the difference $v_i=\delta_i-\delta_{i+1}$ and let $P=\operatorname{diag}(p_i)$, $L=\sum w_i v_i v_i^*+\operatorname{diag}(z_i)$. Take the positive column Gram $X$ solving $XPX=L$ by grounded exhaustion and its inverse $Y$. We consider
$$
  X_{ii}=v_i^*Yv_i=t,\qquad b_i=Y_{ii},\qquad z_i(b_i-t)=0.
$$
In particular a site where $z_i=0$ may have **any** singleton price. Assume $p_i,w_i>0$, $z_i\ge0$ and
$$
 (p_i,w_i,z_i)=q^i(P_i,W_i,Z_i),\qquad 0<q<1,
$$
where $(P_i,W_i,Z_i)$ has period $k$. Equivalently the column ratios $p_{i+1}/p_i$, edge ratios $w_i/p_i$ and singleton ratios $z_i/p_i$ have common period $k$ and the geometric mean of the column ratios is $q$. No bound on their oscillations is required.

**Theorem.** For $k\le4$ and
$$
 t_*\le t\le 1.2751590669
$$
all singleton masses vanish. Here $t_*=1.2750741255857764\ldots$ is the [geometric singleton transition](lambert.tex#L65-L102). At $t=t_*$, even demanding the same price on just one singleton class of the period forces the bare geometric solution.

The last assertion means that a solution at $t_*$ with $b_j=t_*$ for at least one $j$ has $P_i$ constant and $W_i/P_i=2q/(1+q)$, $q=r_*^2$. The proof in fact treats every nonempty set of equality classes, allowing zero masses on those classes.

**Consequence.** A persistent optimizer left open by the [fork reduction](fork-boxes.md#effect-on-the-rank-question) cannot have a forward limit with any of these periods. There is a uniform positive lower bound on the mean of
$$
 \left\|\left(\frac{p_{i+1}}{p_i},\frac{w_i}{p_i},\frac{z_i}{p_i}\right)
        -\left(\frac{p_{i+1+k}}{p_{i+k}},\frac{w_{i+k}}{p_{i+k}},
                 \frac{z_{i+k}}{p_{i+k}}\right)\right\|^2
$$
on all sufficiently long late intervals for such an optimizer. Indeed the [gap](fork-prices.tex#L13-L36) leaves a compact subinterval strictly above $t_*$. In the [compact family of persistent limits](ray-current.tex#L109-L166), every block of some fixed length has a positive singleton ratio bounded below. A profile of any of the indicated periods is excluded by the theorem. If the uniform estimate failed, averaging the translates on failing intervals as in [the interval argument](ray-current.tex#L250-L275) would yield a shift-invariant probability supported on such periodic profiles.

The theorem concerns the local equations, without assuming the profile has an unweighted finite core realizing it. It gives no classification for an optimizer whose **mark locations alone** are periodic.

## A trace test using the same active classes

For the periodic profiles above the two forms $L$ and $P$ are comparable by the reverse triangle inequality with the geometric weight $q^i$. The [Hardy and resolvent argument](lambert.tex#L133-L225) gives bounded mutually inverse positive $X,Y$ with
$$
 XPX=L,\qquad YLY=P,\qquad LY=XP
$$
on matrix entries. To see the domain issue directly, put $H=P^{1/2} LP^{1/2}$ in form sense, so $H\asymp P^2$, $\operatorname{dom} H^{1/2}=\operatorname{dom}P$. Then $X=P^{-1/2} H^{1/2}P^{-1/2}$ and $Y=P^{1/2}H^{-1/2}P^{1/2}$ on entries. For a coordinate $u$, $P^{-1/2}Yu=H^{-1/2}P^{1/2}u$ belongs to $\operatorname{dom}H^{1/2}$, by the lower form bound and the spectral theorem. This gives the last two identities by pairing on that domain. The first follows by taking inner products of $H^{1/2}P^{-1/2}u$. These matrices $X,Y$ are $k$-periodic since translation through a period rescales all masses by the same constant.

Write $x_i=-X_{i,i+1}/t$, $r_i=-v_{i-1}^*Yv_i/t$ and
$$
 h_i=(b_i-t)/(2t),\qquad g_i=\tfrac12+h_i-h_{i+1}.
$$
The edge equation gives $v_i^*Y\delta_i=t g_i$ and $-v_i^*Y\delta_{i+1}=t(1-g_i)$. The diagonal and two neighboring entries of $LY=XP$ now give
$$
\begin{aligned}
 p_i&=z_i+g_i w_i+(1-g_{i-1}) w_{i-1},\\
 x_i p_{i+1}&=w_i-p_i+r_i w_{i-1}+g_i z_i,\\
 x_{i-1} p_{i-1}&=w_{i-1}-p_i+r_i w_i+(1-g_{i-1}) z_i.
\end{aligned}                                                     \tag{1}
$$
For example, the singleton contribution to $- (LY)_{i,i+1}/t$ equals $-(1-g_i)z_i$ since $b_i=t$ whenever $z_i>0$.

Let $S$ be a nonempty set of classes of $k$ where $b_i=t$, with $Z_i=0$ off $S$. Use a comparison with **no exponential weight**, on the same classes. Its three positive mass lists $P^0,W^0,Z^0$ are [the numerical trials](ray-periods.cpp#L307-L320), using $Z^0=0$ off $S$. Rotations and repetitions cover all the required patterns. No optimality is required. Set $P^0$ also for the diagonal and use $L^0,X^0,Y^0,b_i^0$ for the corresponding operators and prices. All are bounded and $X^0,Y^0$ invertible since the trial has at least one shunt in every period.

Write $\tau$ for the sum of the diagonal over one period. This is cyclic on bounded periodic operators, by absolute convergence of each diagonal product and translation of its indices. Put $E=X-X^0$. The [reference check](ray-periods.cpp#L321-L359) gives
$$
\begin{aligned}
 D&=\tau(P^0 EYE)
    =t\sum_{i=0}^{k-1}(P^0_i+W^0_i+Z^0_i)-2\tau(P^0X^0)
    <.00045 k,\\
 .408&<-X^0_{i,i+1}<.414,\qquad .431<-v_{i-1}^*Y^0v_i<.44,
 \qquad \max b_i^0-\min b_i^0<.0175.
\end{aligned}                                                       \tag{2}
$$
The equality uses $EYE=X-2X^0+X^0YX^0$ and the costs on the trial support. For
$$
 u_i=\|Y^{1/2}E\delta_i\|,\qquad f_i=\|Y^{1/2}EY^0 v_i\|
$$
we have
$$
 D=\sum P_i^0 u_i^2\ge\sum W_i^0 f_i^2
$$
by $Y^0 L^0 Y^0=P^0$, summing over a period. This controls the direct and inverse entries at the same time. For $k\ge2$,
$$
 |E_{i,i+1}|\le\sqrt t\min(u_i,u_{i+1}),\qquad
 |v_{i-1}^*(Y-Y^0)v_i|\le\sqrt t\min(f_{i-1},f_i).
$$
Use Cauchy–Schwarz with $Y-Y^0=-YEY^0$ for the second. As $P^0_i>.88$, $W^0_i>.877$, these bounds give
$$
 .29<x_i<.355,\qquad .308<r_i<.375 .                               \tag{3}
$$

To control $h_i$, put $B_i=b_i-b_i^0$ and $H_0=\max|h_i|$. Pairing $(Y-Y^0)v_i$ with $\delta_i+\delta_{i+1}$ gives
$$
 |B_i-B_{i+1}|/2\le f_i\sqrt{t(.75+2H_0)}.
$$
Indeed the averaged vector has squared $Y$-norm $(b_i+b_{i+1})/2-t/4$. The squared difference of any two $B$ values is bounded by $\sum(B_i-B_{i+1})^2$ since the two paths on the period cycle have parallel resistance $j(k-j)/k\le1$ for $k\le4$. As $h_i$ vanishes at a class in $S$,
$$
 H_0\le \frac{.0175}{2t}+\sqrt{\frac{.0018}{.877 t}(.75+2H_0)}.
$$
This forces $H_0<.044$, by substitution at $.044$ and the slope thereafter. The same estimate on adjacent differences gives $.455<g_i<.545$.

## The finite parameter box

From (1), using $p_{i+1}\ge g_{i+1}w_{i+1}+(1-g_i)w_i$, we obtain
$$
 (1-g_i)(1-x_i) w_i
 \ge (1-g_{i-1}-r_i)w_{i-1}+x_i g_{i+1}w_{i+1}.
$$
The reflected estimate interchanges the directions and the two endpoint shares. Hence
$$
 w_i\ge .34 w_{i-1}+.20 w_{i+1},\qquad
 w_i\ge .34 w_{i+1}+.20 w_{i-1}.
$$
The minimum $a$ of all consecutive ratios and their reciprocals satisfies $a\ge .34+.20a^2$, so $a>.365$. Thus $q>.365$ by the product over a period. Rotate and scale to have $W_0=\max W_i=1$. Then $W_i>.14$ for $k\le4$. Indeed $W_j\ge(.365/q)^j$ for $j\ge0$ and $W_{k-1}\ge .365q$. Use the first estimate also for $j=3$ if $q<.4$.

We recall the [tilt bound](sided-high.tex#L180-L232) to cover profiles satisfying just the local equations. Form the matrix $V$ of edge and singleton columns and put $Q=\operatorname{diag}(w,z)$. Then $U=P^{-1/2}YVQ^{1/2}$ is a coisometry by $YLY=P$. The signed incidence matrix $V$ gives $B=V\circ U$ of norm at most $T_2=1.2749984877167\ldots$ by the fully marked double ray bound. In the symmetric dilation the vector of square roots of the masses satisfies the eigenvalue equations for $t$ entrywise on its support, by (1) and the price equations. Multiply the entries of this vector by $q^{-i/2}$ on columns and singletons, and by $q^{-(i+1/2)/2}$ on forward edges. The result is periodic. Summing the original equations against the original entries times the **squares** of the multipliers gives the Rayleigh form of this periodic vector, with the spine entries of $B$ multiplied by $F=\cosh((\log q)/4)$. The singleton contribution is nonnegative. Upper bound by multiplying the whole form by $F$ and use the norm bound on long segments, with bounded endpoint errors. Thus $t\le F T_2$ and $q<.96$.

The diagonal of $YLY=P$ gives on $S$
$$
 t^2(z_i+g_i^2w_i+(1-g_{i-1})^2w_{i-1})\le p_i.
$$
Use (1) and $(s-t^2s^2)/(t^2-1)<.19$ on $[.455,.545]$ to get $Z_i\le.19(1+1/q)<.73$. The remaining diagonal tests used in [the preliminary filter](ray-periods.cpp#L221-L242) are
$$
\begin{aligned}
 w_i+w_{i-1}+z_i
   &\ge 1.6258 p_i+.1365(p_{i-1}+p_{i+1}),\\
 p_i+p_{i+1}
   &\ge 1.6258 w_i+.153(w_{i-1}+w_{i+1})+.335(z_i+z_{i+1}).
\end{aligned}
$$
Keep the displayed terms in $XPX=L$ and in $v_i^*YLYv_i=v_i^*P v_i$, using (3) and the endpoint shares. These bounds have strict margins, including for the binary64 choices of their coefficients.

We have reduced to $2k$ variables apart from $t$. Use $q$, $W_1,\ldots,W_{k-1}$, and at each position $Z_i$ on $S$ or $h_i$ off $S$. The first equation of (1) gives $P_i$ exactly. Only periods $2,3,4$ need a test since a period-one list repeats at period two.

## The two local prices and the mean singleton price

Put $G=(L+s^2P^{-1})^{-1}$ at $s>0$ and $d\mu=2\,ds/\pi$. As in [the electrical formulas](fork-prices-tail.tex#L27-L45), integrate $v_i^*Gv_i$ for the edge price $a_i$ and $G_{ii}$ for $b_i$. All calculations use actual frequencies, including the variable shunts $s^2/p_i$.

Write $S(a,b)=ab/(a+b)$. At the forward edge $w_i$ let $l,r$ denote the two conductances to ground on deleting it, including both shunts at each endpoint. The left recursion adds the site shunts and passes the sum $l$ across the edge as $S(w_i,l)$. The right recursion works backwards. Eliminating to the two endpoints gives
$$
 A=(w_i+S(l,r))^{-1},\qquad
 v_i^*Gv_i=A,\qquad
 \tfrac12(G_{ii}-G_{i+1,i+1})=A\left(\frac r{l+r}-\tfrac12\right),
 \qquad G_{ii}=(l+S(w_i,r))^{-1}.
$$
We test the equations
$$
 a_i-t=0,\qquad (b_i-b_{i+1})/2-t(g_i-1/2)=0,\qquad
 \frac1k\sum_{i=0}^{k-1}(b_i-t(1+2h_i))=0 .                         \tag{4}
$$
The last difference equation is redundant. Retaining it in the outer search lets the numerical preconditioner choose its rows. Computing the difference inside the integral keeps the low-frequency cancellation.

**Exterior bounds.** In [the subdivision](ray-periods.cpp#L244-L304), rescale all masses by $q^{-\lfloor k/2\rfloor}$. This leaves the prices unchanged by the substitution for $s$. On $[-d,k+d-1]$ the incoming left conductance at $-d$ lies between
$$
 (\min W_j)(1-q)q^{-d-1-\lfloor k/2\rfloor}
 \quad\text{and}\quad q^{-d-1-\lfloor k/2\rfloor}.
$$
Use the left path resistance and the single incoming edge. At $k+d-1$ the right incoming conductance lies between zero and $q^{k+d-1-\lfloor k/2\rfloor}$. No error estimate on truncating the responses is needed beyond these input intervals.

For the reference check in (2), take $q=1$ and start both incoming intervals at $[0,1]$ at distance 216. Each exterior response lies in this interval since the incoming edge has conductance below one. The full intervals propagate through the recursion for each frequency, enclosing all exterior choices. The allowance below only pays for quadrature. At the center put $u,v$ for the neighboring conductances to ground excluding the incident edges. Both include the full site shunt $z_j+s^2/p_j$ at the corresponding neighbor $j$. Then for
$$
 T=S(w_{i-1},u)+S(w_i,v)+z_i,\qquad g=(T+s^2/p_i)^{-1}
$$
the four integrands for $X^0_{ii},b^0_i,-X^0_{i,i+1},-v_{i-1}^*Y^0v_i$ are
$$
 Tg/p_i,\qquad g,\qquad
 \frac{s^2g}{p_i p_{i+1}}\frac{w_i}{w_i+v},\qquad
 g\frac{u}{w_{i-1}+u}\frac{v}{w_i+v}.
$$

### Quadrature for values

All integral enclosures allow for the two infinite ends of the frequency grid. For a positive quadratic form of the Gram or inverse Gram use the log trapezoid with step $h=\log R$, nodes $s_j=R^j$ and weights $2hs_j/\pi$. On finite grounded intervals the unweighted integrands are positive sums of multiples of $(\lambda+s^2)^{-1}$ by the spectral theorem. The infinite rule has relative error bounded by
$$
 2\sum_{j\ge1}\operatorname{sech}(\pi^2 j/h)\le\frac4{\exp(\pi^2/h)-1}
$$
by the [Fourier calculation](fork-boxes.md#error-of-replacing-the-infinite-map). These bounds pass to the limit by the left resistance and the frequency shunts. For $|j|\le N$ the omitted tails together cost at most $250 R^{-N}$ for any direct edge or singleton test used in (4). Indeed the integrands are bounded by $B$ at low and $P'/s^2$ at high frequencies. For the singleton use $q^{1+\lfloor k/2\rfloor-i}/((1-q)\min W)$ for $B$ and $p_i$ for $P'$ in rescaled units. For the edge use $1/w_i$ and $p_i+p_{i+1}$. Here $B\le179$ and $P'\le48$, using $q\in[.36,.96]$, $P_i\le .73+.545(1+1/q)$ at a solution, and $0\le i<k$. Sum the two geometric series.

All true prices used in (4) are below $1.4$ at a solution, so $6/(\exp(\pi^2/h)-1)$ bounds the infinite-rule error. Take the same bound on the half differences by subtraction. For the four reference integrals use the same proof and polarization, with inverse diagonals bounded by the ground path of at most three edges and one shunt of mass at least $.02$. The off-diagonal Gram integrands use polarization on the corresponding two coordinate vectors, and the adjacent-edge entries use polarization on the two differences. The reference check uses the last row of the table with a larger absolute allowance $10^{-9}$.

| $R$ | $N$ | absolute allowance in (4) |
| --- | --- | --- |
| $2$ | 23 | $.00004$ |
| $7/4$ | 36 | $7\cdot10^{-7}$ |
| $3/2$ | 66 | $1.1\cdot10^{-9}$ |
| $4/3$ | 120 | $1.5\cdot10^{-12}$ |

The [stored prefactors](ray-periods.cpp#L131-L144), including the derivative grid below, differ from $2\log R/\pi$ by relative error less than $10^{-15}$, for example by 50 terms of the $\operatorname{atanh}((R-1)/(R+1))$ series and Machin's formula. The rounded powers and weights, including $s^2$, cost at most $4\cdot10^{-13}$ in relative value for each positive summand. Indeed, for $u=2^{-53}$, use at most 750 multiplications or divisions. The error from conversion of $R$ occurs with net exponent $j$, so the relative error in $s$ is below $1002u$. Each summand varies by at most this error plus prefactor and multiplication errors in the weight, and twice this error plus a squaring error to first order in the denominator. Allow $6\cdot10^{-13}$ in absolute value in (4) for rounding the nodes and prefactor. Adding this to the infinite-rule and tail bounds fits the table.

### The crossing box

To avoid any loss as $t\downarrow t_*$ use a separate derivative test on the box of radius $10^{-6}$ around
$$
 q=q_*=r_*^2,\quad W_i=1,\quad Z_i=h_i=0,
$$
taking only the part with $Z_i\ge0$, and leaving $t$ in the whole price range. The bare calculation makes (4) exact at the center with $t=t_*$. Use $.76806244862<q_*<.76806244863$. For each nonempty mask of equality classes delete the last difference equation of (4), leaving $m=2k$ equations for the $m$ variables and $t$. Let $J$ be their derivative on this box, and $J_x,J_t$ its two blocks. For some fixed matrix $V$ chosen for each mask the [local test](ray-periods.cpp#L394-L476) bounds
$$
 \|I-VJ_x\|_\infty\le d,\qquad \|VJ_t\|_\infty\le C,\qquad (VJ_t)_j\ge A>0,
 \qquad d\left(1+\frac{\max(1,C)}A\right)<.46
$$
for at least one fixed $j$ indexing a shunt mass. Here the matrix norm is maximum absolute row sum. The code uses the exact binary64 multiplier $1/k$ on the mean row throughout its calculation. The nonzero scalar choice has no effect on the equations. Only the final interval products use the trial inverse for a conclusion.

Integrate along a segment from the center solution to any other solution in the box. With $y$ the displacement in the $m$ variables and $\epsilon=t-t_*\ge0$, row $j$ and $y_j\ge0$ give $A\epsilon\le d\|y\|_\infty$. All rows then give $\|y\|_\infty\le d(1+C/A)\|y\|_\infty$. Hence both displacements vanish. In particular no positive singleton class can occur there.

### Enclosing the derivative

The code uses the network recursions with interval derivatives on $[-216,k+215]$. It computes the half difference in (4) from the two singleton integrals. Each resulting derivative entry has an additional allowance $10^{-7}$. We give details since a fixed absolute error in the original equations would lose the sign arbitrarily close to $t_*$.

First truncate by grounding through the two exterior edges. These inputs and their derivatives are included in the program. In units of $q^i$, write $U_i=s^2 q^{-2i}/P_i$ and denote the incoming conductances by $l_i,r_i$. Then
$$
 l_{i+1}=q^{-1} S(W_i,l_i+Z_i+U_i),\qquad
 r_i=S(W_i,q(r_{i+1}+Z_{i+1}+U_{i+1})).
$$
On this box $.768<q<.7681$, $1.14<P_i<1.16$, $|\partial P_i|<4$ in each variable, $|\partial U_i|\le(4+3|i|)U_i$. We have $.30<l_i<2$, $0\le r_i<1.1$ by the path bound and the incoming edges. Each step contracts the incoming variable by $.78$ since $\partial_y S(a,y)=a^2/(a+y)^2$. The other derivatives of a step are bounded by $30(1+|i|)$, using $y\partial_y S(a,y)\le a$. Summing the geometric majorant, each incoming derivative costs at most $1000(1+|i|)$, including on any larger finite window.

Compare this truncation with the restriction of any larger grounded window by propagating the two pairs of incoming conductances. After $j$ common steps the incoming difference is at most $2(.78)^j$. At a step inside the window the derivative difference is at most $.78$ times the previous derivative difference plus $10^7$ times the incoming value difference. Indeed the second derivatives of $S$ are bounded by $2/a$ and $y|\partial_{yy} S|\le2$, and the separate derivative bounds above are below $10^6$ here. To cover both endpoints of the last test edge, keep $[0,k]$. At both ends of this interval there have been at least 215 common steps. Thus in physical units the two incoming differences are below $10^{-21}$ in value and $10^{-12}$ in each derivative. For the latter use
$$
 2\cdot10^6(.78)^{215}+430\cdot10^7(.78)^{214}
$$
before converting units.

These bounds pass to the derivatives of the integrated prices with error less than $10^{-8}$. Indeed the two reduced matrices $D=L+s^2P^{-1}$ on $[0,k]$ including incoming data have endpoint inverse diagonals below 10 by the left path, using $q^{-3}/((1-q)\min W_i)<10$. Thus the form differences are bounded by $2\cdot10^{-20}D$ and $2\cdot10^{-11}D$ respectively. The derivative of either reduced matrix has absolute relative bound $10^7$ using the incoming bounds and the same path test. Differentiate $D^{-1}$ as $-D^{-1}(\partial D)D^{-1}$ and apply the resolvent identity. This costs less than $10^{-10}$ times the inverse quadratic form itself. Each integrated quadratic form is less than 5 by Cauchy–Schwarz on the spectral measure, using $v^*L^{-1}v<10$, $v^*Pv<2.4$ for the tested sites and edges. This comparison also justifies differentiating the limiting prices by uniform convergence.

For the finite window put $D(s)=L+s^2P^{-1}$. Each derivative of the Laplacian has form absolute value below $500L$, including the shunts. Indeed all relative edge derivatives are below 300, the shunt derivatives in units of $q^i$ are below 2 and $L\ge .016\operatorname{diag}(q^i)$ by the reverse triangle inequality. The frequency matrix has relative derivative below 300. Consequently in the sector $|\arg s|\le\pi/4$, writing $u=D(s)^{-1}v$, the absolute derivative of $v^*D(s)^{-1}v$ is bounded by
$$
 500u^*D(|s|)u\le1000\min(v^*L^{-1}v, v^*Pv/|s|^2)
 \le10^4\min(1,|s|^{-2}).
$$
Use $|\lambda+s^2|\ge(\lambda+|s|^2)/\sqrt2$ on the spectral representation. In log frequency with $h=\log(6/5)$ the [strip estimate](two-prices.md#common-quadrature-for-the-two-profiles) now gives an error below
$$
 \frac{80000}{\pi(\exp(\pi^2/(2h))-1)}
 +\frac{40000h}{\pi}\frac{(5/6)^{250}}{6/5-1}
 <5\cdot10^{-8}.
$$
Rounding the quadrature data costs less than $10^{-8}$. On the positive axis the integrand derivative is bounded by 500 times the original integrand. Its further derivative in $\log s^2$ is bounded by 1500 times that integrand, by differentiating the two resolvents and the middle form. Use relative errors below $4\cdot10^{-13}$ in the nodes squared and weights as above, and a positive quadrature sum below 6. These estimates fit the allowance, including means and half differences.

## Covering the rest of the box

The [search](ray-periods.cpp#L477-L549) rotates each proposed solution so $W_0=1$, then checks every nonempty subset of the $k$ positions. Even rotated copies of the same subset must be tested with this normalization. In a box use the coordinates $u_j\in[-1,1]$ given by the midpoints and radii, including an independent coordinate for $t$. Keep the full price interval in every child. For each calculated scalar the [affine enclosure](ray-periods.cpp#L56-L129) retains
$$
 a=a_0+\sum d_j u_j+e,\qquad e\in E_a,\qquad a\in R_a.
$$
The independent interval $R_a$ uses ordinary interval arithmetic. Intersections with the affine range can be taken at will. The radii are rounded up to cover the input intervals. When they are enlarged, intersect the resulting range with the input interval. For $q^j$ as a function of $q$ take the tangent at the center and enclose the nonnegative remainder by the two endpoints of the enlarged interval, by convexity for every integer $j$.

Here are the non-linear rules, before the rounding allowances below. Write $\Delta a=a-a_0$ and similarly for $b$. For products take the usual linearization with additional remainder $\Delta a\Delta b$. For inversion the extra remainder is $(\Delta a)^2/(a_0^2 a)$. For $x=a_0/(a_0+b_0)$ and $y=b_0/(a_0+b_0)$ the exact identities are
$$
\begin{aligned}
 S(a,b)&=S(a_0,b_0)+y^2\Delta a+x^2\Delta b
                -\frac{(y\Delta a-x\Delta b)^2}{a+b},\\
 \frac a{a+b}&=x+\frac{y\Delta a-x\Delta b}{a_0+b_0}
     -\frac{(a/(a+b)-x)(\Delta a+\Delta b)}{a_0+b_0}.
\end{aligned}
$$
In every case use the linear part also on the old errors. Bound the extra remainders by ordinary intervals, using the affine difference as a second bound on $y\Delta a-x\Delta b$ in the series rule. The fraction routine in the code names the two constants in the reverse order.

For an inequality $a\le0$, use the affine lower endpoint. If the minimum $m$ on the current normalized box is positive, discard it. Otherwise each variable with nonzero coefficient $d_j$ is within $-m/|d_j|$ of its minimizing endpoint. For an equation $a=0$ solve for $d_j u_j$ by subtracting all other terms in interval arithmetic. The [contractions](ray-periods.cpp#L146-L178) compute this by taking the full interval first and removing the contribution of coordinate $j$ with outward rounding. Each row sweeps its coordinates using the original bounds for that row. The [elimination](ray-periods.cpp#L180-L202) proposes extra linear combinations of the equations. The code forms those combinations afresh by affine arithmetic including all previous errors. Any real coefficients are valid.

Apply these tests first to the preliminary inequalities from (1) and the initial bounds, then to (4) on sufficiently small boxes. If only part of a box remains, the code can repeat the whole procedure on that part. Splits have a common endpoint. The only successful outcomes at a leaf are exclusion or containment in the crossing box. The depth and width cutoffs signal failure.

### Rounding

Use IEEE binary64 to nearest, without contraction or fast math. Each lower or upper endpoint is widened by $2^{-49}$ times its absolute value plus $10^{-250}$. This covers the rounding of a basic operation and of the widening itself, and also covers the two or three operations in the direct positive series and fraction endpoints. All such endpoints use nonnegative inputs for the series and fraction. The computed widths used for the affine range have an extra relative allowance $10^{-14}$ for up to nine nonnegative terms. The checker tests the rounding mode and rejects overflow, invalid operations and division by zero.

For clarity, the central affine coefficients can be ordinary binary64 numbers. We bound their total absolute rounding error, since $|u_j|\le1$. Put $M_a=|a_0|+\sum|d_j|+\sup|E_a|$. The extra symmetric padding in each operation is $2^{-46}$ times the indicated scale plus $10^{-210}$. For addition and subtraction use $M_a+M_b$, for multiplication $M_aM_b$ (with the scalar simplification for a fixed factor). For inversion use
$$
 a_0^{-2}\big(M_a+\sup|\Delta a|^2\,\sup|1/a|\big).
$$
For the series use $y^2M_a+x^2M_b+|S(a_0,b_0)|$. On its numerator $y\Delta a-x\Delta b$, the first intersection uses the same rounded $x,y$ in both intervals. The affine sum there is padded at scale $y M_a+x M_b$. A second padding at scale $y(M_a+\sup|\Delta a|)+x(M_b+\sup|\Delta b|)$ allows for using the exact $x,y$. For the fraction use
$$
 1+(M_a+M_b+\sup|\Delta a|+\sup|\Delta b|)/(a_0+b_0).
$$

Here is one way to check the allowances. With unit roundoff $u=2^{-53}$ the positive scale evaluations and the two shares $x,y$ have relative error less than $30u$ and $4u$ respectively, except for subnormal terms. In the affine linearization of a sum or product the error is below $5u$ times the displayed scale, by expanding each subtraction before taking absolute values. In the inverse, the computed reciprocal square costs less than $4u$ in relative value. Its use in the error interval as well as the coefficient vector costs less than $12u$ times the inverse scale. In the series rule the squared shares cost at most $9u$ relatively, giving less than $25u$ times its scale after the coefficient sums and the old errors. Summing the absolute values of up to nine differences in the numerator costs less than $20u$ times the first numerator scale before replacing the shares. In the fraction, the reciprocal of the sum costs less than $3u$ relatively. Allowing the two shares separately in the linear part, the old errors and the product remainder costs less than $40u$ times the fraction scale, using $0\le a/(a+b),x\le1$. These are all below the $128u$ padding. Actual interval operations on the remainders have their own endpoint widenings. Any underflow in individual coefficient products can be charged absolutely at $10^{-300}$ before local scaling. In the affine calculation the central reciprocals in the series and fraction are below $10^{75}$ by $.36<q$ on the widened coordinates up to a rounding allowance, $d\le150$, and the incident edge or incoming left ground bounds. Even allowing for the extra sums this fits the absolute padding. For the interval-only arithmetic the absolute endpoint widening already covers underflow in a basic operation. The positive series numerators are products of the two positive inputs, with both inputs above $10^{-120}$ on the grids.

## Replay

Compile [ray-periods.cpp](ray-periods.cpp) with the command in its header. The first argument selects a period and an optional second argument restricts to one positive integer mask, with the low bit at column zero. The local test checks the actual interval product of the numerical inverse and derivative. The finite search is deterministic and has no input data files.

```sh
g++ -O3 -std=c++17 -fno-fast-math -ffp-contract=off ray-periods.cpp -o /tmp/periods
leancap-run /tmp/periods 2
leancap-run /tmp/periods 3
leancap-run /tmp/periods 4
```

| period | masks | visited boxes | network tests | terminal crossing boxes | maximum depth |
| --- | --- | --- | --- | --- | --- |
| 2 | 3 | 2,815 | 2,570 | 3 | 36 |
| 3 | 7 | 86,913 | 80,995 | 19 | 70 |
| 4 | 15 | 4,526,480 | 4,351,274 | 65 | 91 |

All three rows pass. The period-four totals combine separate runs of the 15 masks. With no arguments the checker requests all three periods.
