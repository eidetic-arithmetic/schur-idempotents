# Convexity at the mean slope

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

## A variable tilt theorem

Consider a stationary law of real symmetric positive Grams $X$ on $\ell^2(\mathbb Z)$ with bounded inverse $Y$. Let $v_i=\delta_i-\delta_{i+1}$ and suppose
$$
 X_{ii}=v_i^*Yv_i=t .
$$
Take a jointly stationary sequence of slopes $0\le H_i\le\log 4$ with mean $h\in[.1319,.212]$. Put
$$
 \eta_{ij}=\sum_{k=i}^{j-1}H_k\quad(i<j),\qquad
 \eta_{ji}=-\eta_{ij},\quad \eta_{ii}=0,
 \qquad S_{ij}=e^{\eta_{ij}}X_{ij}.
$$
Assume uniform exponential decay of $Y,S$ and uniform bounds on $X,Y$. Use $\tau F=\mathbb E F_{00}$. All traces here can be cycled by summing matrix products on individual diagonals, using stationarity and exponential decay.

Use the [bare solution](lambert.tex#L65-L102) of ratio $q=e^{-2h}$ as reference, with Grams $A,B=A^{-1}$ and price $t_0=T(e^{-h})$. In particular $t_0$ need not be $t$. For Toeplitz kernels the coefficient at $n$ is the entry at $(i,i+n)$. Write
$$
 Q_n=e^{nh} A_n,\qquad Z_n=\cosh(nh) B_n .
$$

**Theorem 1.** One has
$$
 \tau S Z S^*\ge t_0+.01\,\mathbb E(H_i-h)^2.                     \tag{1}
$$
Equality with $t_0$ forces $X=A$ and $H_i=h$ at every site almost surely.

This is a statement about the two sets of fixed prices alone. In particular the slopes may be statistically dependent on the Gram. A bare Cauchy identity converts a positive weighted sum of the edge equations into the factor $\eta_{ij}/((j-i)h)$ for each pair.

## A consequence for arbitrary translated mass profiles

Use a stationary law of the [translated profiles](ray-current.tex#L109-L166) up to rescaling, with $t_*\le t\le1.2751590669$, including the condition $z_i(Y_{ii}-t)=0$. Put
$$
 R_i=\sum_{k<i}1/w_k,\quad D_i=p_iR_i,\quad \zeta_i=z_iR_i,\quad
 H_i=\tfrac12\log(R_{i+1}/R_i).
$$
As usual $R_i\asymp1/p_i$. Assume the mean rate of decay satisfies
$$
 \mathbb E\log(p_i/p_{i+1})\ \ge\ -\log q_* ,
 \qquad q_*=.76806244862598\ldots .                                \tag{2}
$$
The following test uses no constant ratio hypothesis. With $S,Z$ as above put $F_i=(S Z S^*)_{ii}$ and $b_0=B_0$.

**Theorem 2.** Then
$$
 -\operatorname{Cov}(D_i,F_i)
 \ge .01\,(\mathbb E D_i)\operatorname{Var}(H_i)
                   +(t_0-b_0)\mathbb E\zeta_i.                     \tag{3}
$$
In particular if $D_i$ is constant throughout the law, or just if the covariance on the left before negation is nonnegative, all ratios are geometric and bare almost surely. The constant-$D_i$ assertion also applies when $D_i$ is constant along each profile and (2) holds conditionally on this constant.

**Proof.** The mean $h$ is half the left side of (2), by stationarity of $D_i$. Thus $h>.1319$, and $h<.211$ by [the growth bound](ray-cuts.md#a-stronger-local-inequality). Also $e^{2H_i}\le1+w_{i-1}/w_i<16$, since $.229p_i\le g_i w_i\le.771p_i$ and $w_{i-1}(1-g_{i-1})\le.771p_i$, with $.229<g_i<.771$, by the [adjacent inequalities](ray-cuts.md#controlling-the-scalar-terms). For $i<j$ one has $Y_{ij}\lesssim p_j/p_i$ and $|X_{ij}|\lesssim(p_j/p_i)^2$ by the [resolvent estimate](ray-rigidity.md#entries-seen-from-the-far-right) and $XP=LY$ using row $j$. These give the required decay, since $e^{\eta_{ij}}=\sqrt{R_j/R_i}$.

Put $\omega(x)=\frac12\coth x$ and $\chi(x)=\frac12/\sinh x$. Then $w_i R_i=\omega(H_i)-1/2$, $w_i\sqrt{R_iR_{i+1}}=\chi(H_i)$, and
$$
 \mathbb E D_i=\mathbb E(\omega(H_i)+\zeta_i)
$$
by the diagonal equation $p_i=z_i+w_i g_i+w_{i-1}(1-g_{i-1})$, since $\mathbb E g_i=1/2$. Using $XPX=L$ gives
$$
 S^*\operatorname{diag}(D) S=R^{1/2} L R^{1/2}.
$$
The two diagonals of the right side are $\omega(H_i)+\omega(H_{i-1})+\zeta_i$ and $-\chi(H_i)$. Taking the trace against $Z$ and using $B_1=b_0-t_0/2$ gives
$$
 \mathbb E[D_i(F_i-t_0)]
 =(2b_0-t_0)\mathbb E[\omega(H_i)-\cosh(h)\chi(H_i)]
                      +(b_0-t_0)\mathbb E\zeta_i .
$$
The expectation in brackets is nonpositive, since $(\cosh x-\cosh h)/\sinh x\le x-h$ by convexity of $\cosh$. Also $2b_0-t_0>0$ by positivity of $B_1$, and $b_0\le t_0$ by (2) and the [crossing](lambert.tex#L65-L101). Apply (1) to obtain (3). When the covariance is nonnegative these inequalities force equality in (1) with $t_0$. Recover the mass ratios from the [equality case](ray-cuts.md#consequences-for-the-ray-equations). Conditioning on the invariant $D_i$ gives the last assertion. $\square$

## The comparison at each distance

Write $\Lambda=\sum_i v_i v_i^*$, $G=B\Lambda B$. The reference satisfies
$$
 Z=\operatorname{sym}Q^{-1},\qquad Q Z Q^*=\operatorname{sym}Q,
 \qquad W_n+W_{-n}=(I+G)_n,
 \quad W_n=e^{nh}(QZ)_n.                                            \tag{4}
$$
These are the [bare tilt identities](ray-edge.md#choosing-the-positive-weight) for $j=1$. In particular $\tau Q Z Q^*=t_0$.

We use $Z\succeq m t_0 I$ with $m=.39$. Indeed, write $x$ for the symbol of $A$, $u=2-2\cos\theta$ for that of $\Lambda$. Let $\mathcal U$ be the positivity-preserving multiplier on Fourier coefficients $n$ by $\operatorname{sech}(nh)$ from the [comparison formula](ray-edge.md#two-weighted-trace-comparisons). Then
$$
 Z(\theta)=\frac{\mathcal U(x+u/x)}{2|Q(\theta)|^2},\qquad
 |Q(\theta)|^2=2(1-\operatorname{sech} h)+u\operatorname{sech} h
    =\mathcal U u.
$$
Since $x+u/x\ge2\sqrt u\ge u$ on the circle, $Z\succeq I/2$, and $t_0<1.281$ by the bare series check below. The decimal $m$ can be read as its binary64 value.

Set $E=X-A$ and $U=Y-B$, and $c=t_0\tanh h$. Let
$$
 \beta=B(c H/h)
$$
on bounded sequences. The multiplier $\beta$ is nonnegative with mean one by the bare row sum. In particular the matrix $G^\beta=\sum_i \beta_i B v_i v_i^* B$ has mean diagonal $G_0$. For $n=j-i>0$ the [partial fraction identity](ray-cuts.md#the-column-entries-across-an-edge) gives
$$
 G^\beta_{ij}=G_n\frac{\eta_{ij}}{nh},\qquad
 G_n=-\frac{t_0 c\,n\sinh(2h)}{4\sinh(2nh)}.                        \tag{5}
$$
Indeed the sum of the Cauchy products against $\beta$ uses $\sum_{k=i}^{j-1}(A\beta)_k=c\eta_{ij}/h$. The inverse remainder and edge equations give
$$
 \tau G^\beta E=t_0-t+
    \mathbb E\big[\beta_i\|X^{1/2}U v_i\|^2\big].                     \tag{6}
$$

For clarity we divide all Gram entries by $t_0$ in the following pair computation. For $n=j-i>0$ put
$$
 x=-A_n/t_0,\qquad y=-X_{ij}/t_0,\qquad a=nh,\qquad
 \eta=\eta_{ij},\qquad d=\eta-a,\qquad
 L=-G_n/t_0^2,\quad V=W_{-n}/t_0^2 .
$$
Thus $W_n/t_0^2=-L-V$. Define
$$
\begin{aligned}
 f_n={}&m\big[(ye^\eta-xe^a)^2+(ye^{-\eta}-xe^{-a})^2\big]\\
      &+2y\big[(L+V)(e^d-1)-V(e^{-d}-1)\big]
          -2L\frac d a(y-x)-2x(L+2V)d .                             \tag{7}
\end{aligned}
$$
One has
$$
 \tau S Z S^*-t_0\ge
 m t_0(t-t_0)^2+\mathbb E[\beta_i\|X^{1/2}U v_i\|^2]
                 +t_0^3\sum_{n>0}\mathbb E f_n .                   \tag{8}
$$
To see this, expand $S=Q+(S-Q)$. For the square use the lower bound on $Z$. For the cross term, the part with both exponentials held at their bare values gives $t-t_0+\tau G E$ by (4). Replace $G$ by $G^\beta$ and add the difference. This gives (6) together with the penultimate term of (7) by (5) and the constant diagonal of $E$. The exponential changes in the cross term give the second line's first summand in (7). The last term has mean zero. All sums here are absolutely convergent. For the exponential changes use the assumed decay on the tilted entries and the summability of $QZ$.

## A scalar bound with no remaining Gram variables

Set $r=e^{-a}$, $R=e^{-2\eta}$ and use the entire functions
$$
 F(s)=\frac{e^s-1}{s},\qquad J(s)=\frac{e^s-1-s}{s^2}.
$$
Put
$$
 T=-2r F(-2d),\qquad
 P_1=r\left(2V F(-2d)+L\left[F(-d)-e^{-d}/a\right]\right),
 \qquad
 P_2=-4V J(-2d)+L\left[F(-d)/a-J(-d)\right].
$$
The scalar minimum gives
$$
 f_n\ge d^2 \gamma_n(h,\eta),\qquad
 \gamma_n=m x^2 T^2+2x P_2-
                \frac{(m x T R+P_1)^2}{m(1+R^2)}.                     \tag{9}
$$
Indeed put $u=y e^\eta-x e^a$. The second square in (7) is $(R u+x T d)^2$, and the remaining terms outside the two squares are $2 P_1 u d+2x P_2 d^2$. Minimize in the unrestricted real variable $u$.

The [scalar check](ray-jensen.cpp) below gives, with $\gamma_n^-$ denoting a lower bound for $\gamma_n$ over $0\le\eta\le n\log4$,
$$
 \gamma_1^-+\sum_{n\ge2}n^2\min(0,\gamma_n^-)> .01.                 \tag{10}
$$
By stationarity $\mathbb E d^2\le n^2\operatorname{Var}(H_i)$ with equality at $n=1$. Applying this to (8)–(10), and using $t_0>1$, proves (1). If $\tau S Z S^*=t_0$ then $H_i=h$ and $\beta_i=1$ almost surely. The remainder in (8) gives $U v_i=0$ for all $i$, hence $Y=B$. This proves Theorem 1. $\square$

## Checking the scalar inequality

Run the standalone interval checker as follows.

~~~sh
leancap-run g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off ray-jensen.cpp -o /tmp/ray-jensen
leancap-run /tmp/ray-jensen
~~~

It prints

~~~text
200 boxes, 260 directional intervals, worst 0.0110478
~~~

Here are the formulas, tail estimates and rounding details. Use
$$
 x_n=-A_n/t_0=\frac{(1-q)^2 q^{2n}}{(q-q^{2n})(1-q^{2n+1})},\qquad
 b_n=B_n/t_0=\frac{1-q}2\sum_{j\ge n}\frac{q^j}{1-q^{2j+1}} .
$$
For $n>0$ the two coefficients in (7) are
$$
 L=\frac{n(1-q)^2 q^n}{4q(1-q^{2n})},\qquad
 V=\frac12\sum_{j\ge1} x_j(1-q^j)(b_{|n-j|}-q^{-j} b_{n+j}).
$$
The second formula follows from $QZ=(I+Q(Q^{-1})^*)/2$ and subtraction of $(AB)_{-n}=0$.

Throughout the check $.65<q<.769$. For $n\ge1$ use
$x_n\le q^{2n}$, $b_n\le q^n$, $L\le .1 n q^n$ and $|V|\le3q^n$. The first two coefficient bounds use $1-q\le q(1-q^3)$ and $1-q^3>1/2$ with the geometric series. At the exceptional index use $b_0=1/2+b_1<1.27$. For $V$ bound the summands before the factor $1/2$ by $q^n(q^j+q^{2j})$, adding an extra $.27q^{2n}$ for $j=n$, and sum. For $n\le110$ the code truncates $V$ at $j=180$ with error below $10^{-39}$, by using $b_{|n-j|}\le 1$, $q^{-j}b_{n+j}\le 1$ and $\sum_{j>180}.769^{2j}<10^{-39}$. The recursion for $b_n$ starts at $b_{290}\in[0,10^{-31}]$.

For $n>110$, use $e^{-d}\le e^a=1/r$ and the bounds on $F,J$ from their integrals $\int_0^1 e^{s x}\,dx$ and $\int_0^1 (1-x)e^{s x}\,dx$. Then $|T|\le2/r$, $|P_1|\le7r$, $|P_2|\le13$, $R\le1$, whence $\gamma_n\ge -200q^n$ by (9). Thus the tail costs below $.000003$ in (10), by summing $200 n^2(.769)^n$.

The code checks the head for $h$ in a slightly enlarged interval $[.13189,.2121]$, using $200$ subintervals. The [bare series](lambert.tex#L303-L376) for $t_0^2$ uses the lower endpoint of the resulting $q$ interval by monotonicity. Truncating its positive denominator to $180$ terms gives an upper bound. For each $n$ use $260$ subintervals for $\eta/n\in[0,1.4]$ in (9). The check requires the head in (10) to exceed $.0105$.

Basic interval operations use IEEE binary64 in nearest rounding with contraction disabled, expanding endpoints as in [the single ratio test](ray-edge.cpp). The padding is $2^{-49}|x|+10^{-250}$, covering the elementary operations including each reciprocal, the evaluation of the padding and subnormal rounding. Exponentials are reduced by halving to absolute argument at most $.5$, where the degree $19$ Taylor remainder is below $10^{-23}$, followed by repeated squaring. $F$ and $J$ are increasing by their integrals, so evaluation at both endpoints suffices. For $|s|\le.401$ the code uses the series for $J$ through degree $18$ with an additional term $s^{19}/20!$. Indeed the innermost update, starting at one, gives $(1+s)/20$. The added term and omitted tail cost below $10^{-23}$ together. Then $F=1+s J$, $e^s=1+s F$. The larger arguments use the defining fractions. The input decimal endpoints in the code are widened by the extra room specified above.
