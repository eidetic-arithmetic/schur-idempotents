# Unmarked stationary profiles are geometric

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use the translated [whole-line profiles](ray-rigidity.md#two-sided-profiles), with arbitrary fluctuations of the ratios and with
$$
       t_*\le t\le 1.2751590669,\qquad
       X_{ii}=v_i^*Yv_i=t,\qquad z_i=0\quad(i\in\mathbb Z).
$$
Here $v_i=\delta_i-\delta_{i+1}$, $Y=X^{-1}$ and $XPX=L$ with $P$ diagonal of entries $p_i$ and $L=\sum w_i v_i v_i^*$. We put **no bound on the singleton prices** $Y_{ii}$ beyond what follows from the profile bounds.

**Theorem.** Under any stationary law of these profiles up to rescaling, almost surely there is a common factor $c_1>0$ such that
$$
      w_i=c_1 q^i,\qquad p_i=\tfrac12(w_i+w_{i-1}),
          \qquad t=T(\sqrt q).
$$
In particular on a compact translation-invariant family with fixed $t$, the averages of the squared deviations of the two mass ratios from the bare ones tend to zero uniformly over long intervals. Indeed a failure gives a stationary law by taking a limit of empirical measures. The [pointwise argument](#from-stationary-laws-to-individual-lines) below also excludes sparse exceptions.

The proof uses a dual trial on all the rows of the tilted inverse Gram at once. Its cost involves a Markov covariance determined by the slopes. One diagonal term in the trial and a second, supplied by [the inverse-Gram estimate](ray-diagonal.md), together eliminate every free singleton price.

## The shared trial

Use
$$
 R_i=\sum_{k<i}w_k^{-1},\quad H_i=\tfrac12\log(R_{i+1}/R_i),\quad
 w(x)=\tfrac12\coth x,\quad k(x)=\tfrac12\operatorname{csch}x .
$$
The [pointwise ratio bound](ray-shares.md) gives $0<H_i<.25$, using $e^{.5}>1.642$. The profile bounds give $R_i\asymp1/p_i$ and a positive lower bound on $H_i$ depending on those bounds. Write $\tau$ for the expected central diagonal. With $R$ the diagonal matrix of the $R_i$, put
$$
 Z=R^{1/2}LR^{1/2},\qquad G=R^{-1/2}YR^{1/2},\qquad M=Z^{-1}.
$$
Then $Z_{ii}=w(H_i)+w(H_{i-1})$, $Z_{i,i+1}=-k(H_i)$ and for $j\ge i$
$$
              M_{ij}=\exp\left(-\sum_{l=i}^{j-1}H_l\right).                   \tag{1}
$$
Indeed this symmetric matrix has exponential decay, and multiplying by $Z$ verifies the inverse. As in [the two-site calculation](ray-pair.md#varying-the-resistance-scale-along-the-line), $G^* Z G=RP$ and $\tau RP=\mathbb E w(H_i)$. Trace calculations use bounded stationary matrices, with the decay of $G$ justified there.

Use the same-price unmarked comparison as in [the diagonal estimate](ray-diagonal.md), with $A=X_0,B=Y_0,b=B_{00}$,
$$
 r=q^{-1/2},\quad h=\log r,\quad \omega=w(h),\quad
 c=b-t/2,\quad \nu=(A^2)_{0,1},\qquad u_i=Y_{ii}-b .
$$
The Toeplitz coefficient of index $n$ denotes entry $(i,i+n)$. Put
$$
 Q_n=e^{nh} A_{0n},\qquad (G_0)_n=e^{nh} B_{0n},
 \qquad V=\operatorname{sym} Q,\quad U=V^{-1}.
$$
Then $G_0=Q^{-1}$, $Z_0=\omega Q^* Q$ is $Z$ at constant slope $h$, and $M_0=Z_0^{-1}$. By [the homogeneous comparison](ray-pair.md#positivity-for-the-homogeneous-comparison), $V$ is positive definite with nonpositive off-diagonals, so $U_n\ge0$ by geometric expansion. Define the fixed comparisons
$$
 D=Z_0(G_0 V-I),\qquad
 T=D U=\omega Q^*-Z_0 U,\qquad C=D U D^*=Z_0^2 U-\omega Z_0 V.              \tag{2}
$$
The last identity follows by commuting the Toeplitz factors and using $G_0 V G_0^*=\operatorname{sym} G_0$.

For any bounded stationary diagonal $\Phi$ use $F=Z+D+\Phi$. Completing the square gives
$$
 t\mathbb E w(H_i)=\tau Z G V G^*
                 \ \ge\ 2\tau F G^*-\tau M F U F^*.
$$
There is equality at $G_0,Z_0,\Phi=0$ since $Z_0+D=Z_0 G_0 V$. Subtract this equality. The term linear in $G-G_0$ with coefficient $2(Z_0+D)$ has lower bound
$$
 \omega\tau A E X E A
      -\mathbb E (c+\bar u_i)\,s(H_i),\qquad E=Y-B,\quad
 \bar u_i=\tfrac12(u_i+u_{i+1}),
$$
where
$$
 s(x)=2\omega\left[(1-\nu)(\cosh(x-h)-1)+\tanh h\,\sinh(x-h)\right].
$$
This is [the linear-term calculation](ray-pair.md#the-linear-term-at-the-reference), which drops only nonnegative terms at distances at least two. In the trial cost, expand $M F=I+M(D+\Phi)$ and use $U+M_0 T=G_0$. We obtain
$$
\begin{aligned}
0\ge\ &\omega\tau A E X E A+
       \mathbb E\left[z(H_i)+v(H_i)\bar u_i+2\Phi_i u_i\right]\\
 &-\tau(M-M_0)C-2\tau \Phi(M-M_0)T-\tau \Phi M\Phi U,                   \tag{3}\\
 v(x)={}&\sinh(x-h)+\alpha(\cosh(x-h)-1),\qquad
 \alpha=2\omega(1+\nu),\\
 z(x)={}&c v(x)+\beta(w(x)-\omega)-U_1(\tanh(x/2)-\tanh(h/2)),\qquad
 \beta=t-2U_0+2U_1 .
\end{aligned}
$$
Here $z(x)$ is a scalar function, independent of the notation for singleton masses. For detail, the remaining tridiagonal terms before the $s$ subtraction are
$$
 2\tau(Z-Z_0)G^*-\tau(Z-Z_0)U-t\,\mathbb E(w(H_i)-\omega).
$$
At $x=H_i$ write $d_w=w(x)-\omega,\ d_k=k(x)-k(h)$. The first term has integrand $4d_w(b+\bar u_i)-4d_k(c+\bar u_i)\cosh x$, the second $-2d_w U_0+2d_k U_1$. Now $4(d_w-d_k\cosh x)-s(x)=v(x)$ and $w(x)-k(x)=\tfrac12\tanh(x/2)$.

The linear term in the slopes cancels:
$$
                 z'(h)+2\sum_{n\ge1}n e^{-nh} C_n=0.                       \tag{4}
$$
To see this differentiate $-\tau(M-M_0)C$ at constant slopes $x=h$. Its derivative is $\tau Z'(h) M_0 C M_0$ where $M_0 C M_0=U-\operatorname{sym}G_0$ by (2). Combining with the displayed tridiagonal terms at $\bar u_i=0$ leaves $2(b w'(h)-c k'(h)\cosh h)-t w'(h)-c s'(h)=0$, since $w'(h)-k'(h)\cosh h=1/2$ and $s'(h)=1$.

## Eliminating the singleton prices

Use
$$
 a=.181,\qquad d(x)=\min\{.04,-v(x)\},\qquad f(x)=\tfrac12[-v(x)-.04]_+.
$$
Thus $d(x)+2f(x)=-v(x)$. Take $\Phi_i=(f(H_{i-1})+f(H_i))/2$ and take the analogous averages $d_i$ of $d(H)$ in [the diagonal estimate](ray-diagonal.md). By stationarity,
$$
 \omega\tau A E X E A+\mathbb E[v(H_i)\bar u_i+2\Phi_i u_i]
 \ \ge\ -a\,\mathbb E d(H_i)^2+\frac a4\mathbb E(d(H_i)-d(H_{i-1}))^2 .    \tag{5}
$$
The positive last term will be used at distance one.

The scalar check below gives $0<\alpha<.09$, $\beta>0$ and $0\le f(x)\le .048$. In particular $v'(x)\ge\sqrt{1-.09^2}$, so $f$ is decreasing in the weak sense. Use $W(x)=e^{-x}$, $W_*=e^{-h}$, and $\Delta=x-h$ when $x$ is a single slope.

Here are the scalar costs at $x$:
$$
\begin{aligned}
 \mathcal U(x)&=U_0+2\sum_{n\ge1}U_n W(x)^n,\\
 \mathcal T(x)&=(T_1+T_{-1})(W(x)-W_*)\\
 &\quad +\sum_{|n|\ge9}\left((T_n)_+\big[W(x)^{|n|}-W_*^{|n|}\big]+(-T_n)_+\right),\\
 \mathcal C(x)&=2\sum_{n\ge1}(C_n)_+ W_*^n
                       (e^{-n\Delta}-1+n\Delta),\\
 \gamma&=\sum_{n=2}^8 W_*^n\left(\frac{T_{-n}^2}{-C_n}
                          +\frac{T_n^2}{-C_n-.048 T_n}\right).
\end{aligned}                                                            \tag{6}
$$
The checker verifies $T_n>0>T_{-n}$ for $1\le n\le8$, $T_{-1}>-.238$, and $-C_n>.048T_n$ for $2\le n\le8$.

We claim (3)–(5) imply
$$
 0\ \ge\ \mathbb E\left[
 z(x)-z'(h)\Delta -a\,d(x)^2-\mathcal C(x)
 -2f(x)\mathcal T(x)-f(x)^2(\mathcal U(x)+\gamma+.83)\right]_{x=H_i}.       \tag{7}
$$

### Products of decreasing functions

For $j=i+n$ with $n>0$, write $m=M_{ij}$, $m_0=W_*^n$, $D_{ij}=\sum_{k=i}^{j-1}(H_k-h)$. In estimating expectations we can bound products of nonnegative decreasing functions of any slopes from above by making all slopes equal to $H_i$. Indeed write each function by its level sets. Their intersection has probability at most the smallest of their probabilities, attained with a common argument by nesting. This applies also after expanding averages of such products.

In particular $\tau\Phi M\Phi U\le\mathbb E f(H_i)^2\mathcal U(H_i)$. In $\tau(M-M_0)C$ use (4) to remove the slope tangent. At each $n$ what remains has integrand
$$
                      2 C_n(m-m_0+m_0 D_{ij}).
$$
The factor in parentheses is nonnegative. For $C_n>0$ bound $\mathbb E m\le\mathbb E W(H_i)^n$, giving the term in $\mathcal C$. At $2\le n\le8$ retain the negative coefficient for the next step.

For $2\tau\Phi(M-M_0)T$ the integrand at $n>0$ is $2(T_{-n}\Phi_i+T_n\Phi_j)(m-m_0)$. At $n\ge9$ use the decreasing-functions bound for positive coefficients and $m-m_0\ge-1$ otherwise. This gives precisely the corresponding part of $2 f\mathcal T$.

### Using the exponential remainder at distances two through eight

Here put $l=-C_n>0$, $y=T_{-n}\Phi_i+T_n\Phi_j<l$. The combined contribution to the **lower bound** in (3) is
$$
 2m_0[(l-y)(e^{-D_{ij}}-1)+l D_{ij}]
 \ \ge\ 2m_0[y+l\log(1-y/l)]
 \ \ge\ -m_0\frac{y^2}{l-y_+}.
$$
Minimize in the unrestricted real variable $D_{ij}$ for the first inequality, and integrate the derivative of the logarithmic expression for the second. For $y\le0$ use $|y|\le |T_{-n}|\Phi_i$, and for $y>0$ use $y\le T_n\Phi_j$. Upon averaging, $\mathbb E\Phi_i^2\le\mathbb E f(H_i)^2$ gives the term $\gamma$ in (7).

### The nearest coefficient

For $T_1$ use the decreasing-functions bound. For $T_{-1}$ write $f_i=f(H_i), W_i=W(H_i)$. Then
$$
 2\mathbb E\Phi_i(W_i-W_*)
  =2\mathbb E f_i(W_i-W_*)-\mathbb E f_{i-1}(W_{i-1}-W_i).
$$
In this display $W_*=e^{-h}$ denotes the reference. If $f_{i-1}>0$ then $d(H_{i-1})=.04$, and
$$
 W_{i-1}-W_i\le1.02\big(2 f_{i-1}+|d(H_i)-d(H_{i-1})|\big)
$$
by $|W'|/v'\le1.02$ and $-v=d+2f$. The cost of this last difference is covered by the last term of (5) and $.83\,\mathbb E f_i^2$, since
$$
              2.04\cdot.238+(1.02\cdot.238)^2/a<.83 .
$$
This proves (7).

## Scalar verification

The expression in (7) is at least $.0001(x-h)^2$. Thus $H_i=h$ almost surely at every site. We have $R_{i+1}=q^{-1}R_i$ and hence $w_{i+1}=q w_i$. The [single edge ratio theorem](ray-edge.md#the-result) now gives the conclusion. This proves the stationary assertion independently of the half-line computation in [localization](ray-localization.md#an-unshunted-line-is-geometric).

Run the [interval checker](ray-pure.cpp) with

~~~sh
leancap-run g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math ray-pure.cpp -o /tmp/ray-pure
leancap-run /tmp/ray-pure
~~~

It prints

~~~text
checked 32 by 500, margin 0.00354751
~~~

The checker uses $32$ equal parts of $1.141\le r\le1.145$ and $500$ parts of $0<x\le.25$. We give details of the arithmetic and formulas.

### Reference functions

Use the [bare coefficients](ray-diagonal.md#a-single-site-and-the-two-operator-estimates), with $u_n=A_{0n}/t$. Compute $t^2=2(1+q)/(1-q)$ divided by $\sum_{j\ge0}(2j+1)q^j/S_j$, $c=t(\sum_{j\ge0}q^j/S_j-1)/2$ and $\nu=2t^2\sum_{j\ge0}u_j u_{j+1}$. Here $S_j=\sum_{k=0}^{2j}q^k$. Summands through $j=192$ give respective tail errors in the three series below $10^{-17},10^{-18},10^{-30}$ using $q<.769$, $S_j\ge1$ and geometric sums.

For the symbol of $V/t$ use
$$
 1+\sum_{n\ge1} u_n(r^n+r^{-n})\cos(n\theta)
$$
through $N=190$. The coefficients of the cosines have absolute values at most $2.64\cdot.678^n$. This gives truncation errors below $10^{-24}$ on the real circle and $10^{-14}$ on $|\operatorname{Im}\theta|\le\log(1.19)$. The truncated value at $i\log(1.19)$ is checked above $.02$. By the signs of the coefficients the real part of the full symbol exceeds $.019$ throughout the strip.

Thus the Fourier coefficients of $tU$ are bounded by $53\cdot1.19^{-|n|}$ by contour shift. Use the trapezoidal rule with $512$ equally spaced angles for coefficients through $n=192$, including the factor $\cos(n\theta)$. The aliasing error is below $10^{-19}$ by summing the coefficient bounds at the other indices congruent to $n$ modulo $512$. Use (2) to compute $tT_n,tC_n$ through $|n|=190$, multiplying by $t$ first to use only $t^2$ and normalized coefficients. The variables P and T in the checker hold $T_n$ and $T_{-n}$ for $n\ge0$.

On the same strip $|U|\le53$, $|Z_0|\le17$, $|V|,|Q^*|\le 20$ by the coefficient bounds and the tridiagonal formula. Hence $|T_n|\le1000\cdot1.19^{-|n|}$ and $|C_n|\le 20000\cdot1.19^{-|n|}$. Geometric summation beyond $190$ costs at most $10^{-6}$ for each of $\mathcal U,\mathcal T$ and $.0001$ for $\mathcal C/\Delta^2$, using $n^2|C_n|$ for the latter summands.

### Dividing by the square of the slope change

Check the expression inside the expectation in (7) after division by $\Delta^2$. Use the entire functions
$$
 S=\frac{\sinh\Delta-\Delta}{\Delta^2},\qquad
 K=\frac{\cosh\Delta-1}{\Delta^2},\qquad L=1+\Delta S,\quad z_*=\tanh(h/2).
$$
Then $v(x)/\Delta=L+\alpha\Delta K$, and
$$
\begin{aligned}
 \frac{z(x)-z'(h)\Delta}{\Delta^2}
 ={}&c(S+\alpha K)+\frac{\beta[\sinh h\,(\Delta K-S)+\cosh h\,L]}
                                      {2\sinh^2 h\,\sinh x}\\
    &-\frac{U_1(1-z_*^2)(2S-\Delta K-z_*L)}
              {2(2+\Delta^2 K+z_*\Delta L)} .
\end{aligned}
$$
Use the upper endpoint for $\sinh x$ in the positive fraction, allowing the interval at zero as well. If $f$ may be positive the routine verifies $-\Delta>0$ before dividing. At the other intervals $d=-v$ and $f=0$.

For the normalized term from $\mathcal C$, the factor
$$
 e^{-nh}\frac{e^{-n\Delta}-1+n\Delta}{n^2\Delta^2}
          =\int_0^1(1-u)e^{-n[(1-u)h+ux]}\,du
$$
takes its maximum at the two lower endpoints of $h,x$. Use the fraction there, or the secant upper bound $(2e^{-nh}+e^{-nx})/6$ by convexity if $|n\Delta|$ at those endpoints may be below $.01$.

### Arithmetic details

Use nearest binary floating point with at least $64$ significand bits for long double, widening the elementary arithmetic and square roots by $2^{-59}$ times the absolute result plus $10^{-250}$. This covers the rounding errors as in [the two-site check](ray-pair.md#checking-the-constants). The function dec adds $10^{-16}$ to either side of input constants. The enclosure for $\pi$ follows for example by Machin's formula. Reduced angles of absolute value at most $\pi$ use the degree $64$ cosine series with error below $10^{-40}$. Use $2\operatorname{artanh}((r-1)/(r+1))$ through degree $37$ for $h$ with error below $10^{-38}$, the degree $25$ exponential through absolute argument $.25$ with error below $10^{-39}$, and the hyperbolic series through numerator degree $26$ for $S,K$ with error below $10^{-36}$. These estimates follow from the Taylor remainders or geometric majorization of the tails.

To keep cancellation in the reference calculation, represent a box by $r=r_c+\epsilon y$ with $|y|\le1$. The type J stores $A+B y+C y^2+D y^3$ with interval coefficients, where the last may depend on $y$. After multiplication, group powers of degree three and higher into the last coefficient using $y,y^3\in[-1,1]$, $y^2\in[0,1]$. To invert, take the degree two reciprocal polynomial $P$ by formal division. The last coefficient for the reciprocal is $(1-PJ)/(y^3 J)$, cancelling the three low degrees before enclosing. The method val encloses the full resulting interval. All subsequent slope calculations use ordinary interval arithmetic.

## From stationary laws to individual lines

Here is a way to remove the null set issue. The argument also applies to the mixed problem.

**Lemma.** Fix a compact shift-invariant family of two-sided solutions with common price in the stated interval and uniform profile bounds, allowing shunts with $z_i(Y_{ii}-t)=0$. Take the shift in ratio coordinates, forgetting common scale. If all stationary laws on the family are concentrated on the bare solution, every member is bare.

In fact take a nonbare solution and consider the compact invariant set $K$ of limits of its shifts with centers tending to $-\infty$. The bare point cannot be in $K$. To see this, write $B$ for the closed [translated box](ray-localization.md#the-estimate), in coordinates centered at the bare point. If the bare point belongs to $K$, there are arbitrarily long blocks arbitrarily far to the left in the interior of $B$. There must be some fixed site outside $B$, since a solution in $B$ on the whole line is [bare](ray-tube.md#the-translated-problem). Center at the first exit after each such block, taking the blocks strictly before this site. A subsequential limit lies in $B$ at every strictly negative site but outside its interior at zero. This contradicts [no departure from a bare past](ray-localization.md#no-departure-from-a-bare-past). This last implication uses the weighted spine estimate and the trace comparison, independently of the unshunted case. Compactness here follows from the uniform bounds and continuity of each price under local convergence, by [finite windows](fork-prices-tail.tex#L69-L90).

Any weak limit of backward empirical measures is stationary and supported on $K$, proving the lemma. The same reasoning gives a nonbare ergodic law whenever there is any nonbare solution, by taking an extreme point among invariant measures on $K$.


**Corollary.** Every unshunted two-sided profile as in the theorem is geometric. Apply the lemma to its shift closure and the theorem to laws there. This proof needs no solution of the half-line boundary problem.

More generally, any nonbare solution with shunts forces a compact invariant family $K$ on which **all three** of the following quantities exceed some $\epsilon>0$ on **every** block $I$ of a common length $m$,
$$
 \max_{i\in I} z_i/p_i,\qquad
 \operatorname{osc}_{i\in I} (p_{i+1}/p_i),\qquad
 \operatorname{osc}_{i\in I} (w_{i+1}/w_i).
$$
Indeed, failure gives a limit in $K$ with zero shunts or one ratio constant, by centering longer and longer blocks, and these are bare by the corollary or [the individual ratio tests](ray-edge.md#the-result). By compactness the same three bounds with $\epsilon/2$ hold sufficiently far to the left on the original line. One may also require, for each $a=2,3,4$, that the maximum over $i\in I$ of the distance between the local triples at $i$ and $i+a$ exceed $\epsilon$, enlarging $m$ and decreasing $\epsilon$ if needed. This uses the [periodic tests](ray-periods.md) on the entire triple $(p_{i+1}/p_i,w_i/p_i,z_i/p_i)$. The constants here can depend on the family and the chosen line. This gives a necessary obstruction for abstract rigidity. It does not construct an optimizing past on a finite core.

