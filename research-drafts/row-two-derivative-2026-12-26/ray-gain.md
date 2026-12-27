# Uniform pressure dissipation and finite response moments

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use the whole-line hypotheses of [the conditional pressure estimate](ray-state.md), including $t_*\le t\le 1.2751590669$. The reference ratio is $q\in[.763,.769]$, its forward edge is $d=2q/(1+q)$, and its singleton gap is $g\ge0$. We use $p_i$ as local unit, $j=i+1$, $r_i=p_j/p_i$, $u_i=w_i/p_i$ and $e_i=z_i/p_i$. The normalized incoming admittances from the left and right are
$$
 A_i(s)=J_i(p_i s)/p_i+e_i,\qquad B_i(s)=K_i(p_i s)/p_i.
$$
Thus the shunt at the current site is included on the left only. Their bare counterparts are $L,R_0$. Write $h_i=(s^2+A_i+B_i)^{-1}$ and $h=(s^2+L+R_0)^{-1}$. All frequency integrals and $L^2$ norms use $2\,ds/\pi$ on the positive axis. Define
$$
 X_i=h(A_i-L),\qquad Y_i=h(B_i-R_0),\qquad
 U_i^*=U_i-g e_i,\qquad T_i^*=T_i-g e_i .
$$
The last two quantities are the excess and its dissipation from [the pressure estimate](ray-state.md), with the current singleton charged separately.

**Theorem.** At every cut,
$$
 \boxed{\qquad \frac1{800}\|X_i\|_2^2\le T_i^*\le U_i^*\le4.5\|X_i\|_2^2 .\qquad} \tag{1}
$$
In particular the physical excess satisfies
$$
 p_j U_j^* + g z_j \le (1-1/3600)p_i U_i^* .
$$
There is also a bound on the masses with constants independent of the decay constants in the hypotheses:
$$
 \frac{p_{i+n}}{p_i}\le 550001\,(1-1/4000)^n\qquad(n\ge0).                    \tag{2}
$$
Below we obtain a two-sided estimate on the full tail of response and mass discrepancies, and a quadratic bound on the linearized pressure moment. None of these statements assumes stationarity. Estimate (1) gives contraction in physical mass units. It does not imply contraction after dividing by the mass at the new site.

## From (1) to (2)

The transport equation is $T_i^*=U_i^*-r_i(U_j^*+g e_j)$. The previous scalar estimate gives $T_i^*\ge.0005(\sqrt{r_i}-\sqrt q)^2$. Use one tenth of this estimate and nine tenths of $T_i^*\ge U_i^*/3600$. Since
$$
 \max_{r>0}\big[r-5(\sqrt r-\sqrt q)^2\big]=5q/4<1-1/4000,
$$
we obtain
$$
 r_i(1+10^5 U_j^*)\le (1-1/4000)(1+10^5 U_i^*).
$$
We have $0\le U_i^*<5.5$. Indeed [the adjacent bounds](ray-shares.md) give $e_i<1.284$ and hence $A_i<3.284$, since the incoming edge has mass less than $2$ in these units. The [integral pressure representation](ray-response.md#transport-of-a-signed-comparison) gives
$$
 U_i^*=\int h A_i-\int s L'h-\int(A_i-s A_i')h_i.                            \tag{3}
$$
Use $e_i\int h_i=t e_i$ for the current shunt. An admittance is a positive mixture of $s^2/(s^2+\lambda)$, allowing a constant part, by the Schur formula. Thus $L'\ge0$ and $|A_i-s A_i'|\le A_i$. The last integral in (3) has modulus at most $\int(1-s^2 h_i)=t$ by the column price. Together with $\int h\le t$ this proves the bound. Iteration gives (2).

A refinement does not need an absolute value estimate on the actual pressure. Integration by parts gives
$$
 \int (A_i-s A_i')h_i=\int A_i(2h_i+s h_i')\ge0,
$$
since $s^2 h_i$ increases by the spectral representation and $sA_i h_i$ vanishes at both ends. Also $e_i<.494$ by the diagonal equation and the two lower share bounds in [the adjacent estimates](ray-shares.md#from-entries-to-masses). Thus $A_i<2.494$ gives $U_i^*<3.19$. One may replace $550001$ in (2) by $319001$.

In particular all solutions in the stated range, even across different choices of initial comparison constants, have compact closure after normalization at a common site. Indeed (2) and the adjacent bounds now give common profile constants. Use a diagonal subsequence on all mass ratios and the [continuity of the Gram entries](ray-rigidity.md#entries-seen-from-the-far-right). In this statement the price equations include complementarity on the positive shunts, with no constraint at zero shunts. One can equally retain a converging sequence of available mark sets and their inequalities.

## Upper bound in (1)

The trial consisting of the current shunt and the bare future is admissible, so
$$
 U_i^*\le\int D(X_i),\qquad D(x)=x-\log(1+x).
$$
Indeed use the pressure comparison from [Lemma 4](ray-response.md#transport-of-a-signed-comparison) with input $A_i$, keeping the shunt fixed in both lists. This also gives the original upper bound using the bare future without the shunt and input $A_i-e_i$.

The [derivative envelope](ray-slope.md) gives pointwise control of both side responses. We give the details here of the integral bound near $X_i=-1$. For all $s>0$,
$$
 A_i(s)-A_i(0)\le\sqrt2\,s,\qquad
 \frac{d s}{\sqrt d+s}\le R_0(s)\le \sqrt{2/(1+q)}\,s,\qquad
 .259<L(0)\le L(s)\le .28+4s^2.                                             \tag{4}
$$
For the first inequality use finite grounded left chains. The increase of $w\parallel v=wv/(w+v)$ is at most $w\parallel\Delta v$ under an increase $\Delta v\ge0$. If $w\le C p$ the parallel sum with $\sqrt C\,s+s^2/p$ is at most $\sqrt C\,s$. This proves the induction with $C=2$ and passes to the limit. For the upper bound on $R_0$ use the same induction from the right with $C=2/(1+q)$, since the static right conductance tends to zero. For the lower bound use $R_0(s)=d\parallel(s^2/q+qR_0(s/q))$ starting with the grounded value $d$ on finite chains. The induction follows from $s^2/q+qd s/(\sqrt d\,q+s)\ge\sqrt d\,s$. The last bounds in (4) follow from the static voltage test in [the calibration](ray-state.md#the-bare-resolvent).

For $x\ge-.99$ one has $D(x)\le4x^2$, by $D(x)/x^2=\int_0^1 v/(1+v x)\,dv$. Suppose $1+X_i(s)<.01$ somewhere. Then
$$
 A_i(s)+s^2+R_0(s)<L(s)/99 \le 1.14/99 .
$$
First $s<.108$, then $s<.014$ by the lower bound on $R_0$. Thus $L(s)/99<.003$ and $A_i(0)<.003$. The same lower bound on $R_0$ gives $s<.0034$. On this range $1+X_i\ge h R_0\ge 3s$ by (4). On $[0,.06]$ we have $A_i<.088$, $h>2.75$ and $|X_i|>.46$ by (4). Consequently, now omitting the common measure factor,
$$
 \int_0^\infty [D(X_i)-4X_i^2]_+\,ds
 \le\int_0^{1/300}(-\log(3s)-3.92)\,ds
 <\tfrac12\cdot.06\cdot.46^2
 \le\tfrac12\int_0^\infty X_i^2\,ds .
$$
This proves the upper bound.

## Lower bound in (1)

Suppress the site and set $r=r_i$, $u=u_i$, $F=s^2+A_i+u$. Use $H=h-\gamma$, $k_r=h(s/r)/r$, $\phi$, and $D(r,u;\gamma)$ with the same multiplier $\gamma$ as in [the scalar bound](ray-state.md#the-scalar-lower-bound). In this section denote the last function by $D_0(r,u)$ to distinguish it from $D(x)$. Put
$$
 f=\phi(u^2 H k_r),\qquad F_*=(1+f)/H,\qquad
 X_*(r,u)=h(F_*-s^2-u-L).
$$
Keep the loss in the scalar minimization. It gives
$$
 T_i^*\ge D_0(r,u)+\mathcal L,\qquad
 \mathcal L=\int \left[D(F/F_*-1)+k_r F(u/F-u/F_*)^2\right].                 \tag{5}
$$

We use the following scalar estimates, verified just below:
$$
 \int h^2<1.6,\qquad
 D_0(r,u)\ \ge\ .01(u-u_*)^2+c(r)\|X_*(r,u_*)\|_2^2,\quad
 u_*=d+.474(r-q),                                                         \tag{6}
$$
where $c(r)=.00175$ on $[.39,1.8]$ and $c(r)=.01$ otherwise. As in the scalar estimate use the binary64 constants for the interval partition and $.474$.

On real frequencies $H/h\ge.7$. In the small-$r$ test use $h^{-1}\le .38+14s^2$ and $y=(s/\ell)^2$ to bound $\gamma/h$ when positive by
$$
 1.43(.38+.295 y)(3y-1)/(1+y)^3<.3.
$$
The inequality follows by expansion on $[0,1]$ and in powers of $y-1$ above $1$. In the large-$r$ test use $.43(.38+.56y)/(1+y)^2$ with $y=(s/.2)^2$. Also $k_r/h\le \max(r,1/r)$ by $|-1-sh'/h|\le1$. Thus $hF\le1+3.85(3.284+2)<22$ and
$$
 hF_*\le h/H+u h\sqrt{k_r/H}<22 .
$$

With $v=F/F_*$ the integrand in $\mathcal L$ equals $D(v-1)+f(v-1)^2/v$, bounded below by $(1/2+f)(v-1)^2/\max(1,v)$. Since
$$
 \frac{(hF_*)^2\max(1,v)}{1/2+f}\le 2(h/H)\max(hF,hF_*)<63,
$$
we have $\|X_i-X_*(r,u)\|_2\le \sqrt{63\mathcal L}$. Moreover $0\le \partial_u f\le\sqrt{H k_r}$, so
$$
 |\partial_u X_*(r,u)|\le h\max(1,\sqrt{k_r/H}-1).
$$
The maximum here is $1$ for $.39\le r\le1.8$, and is below $1.34$ otherwise. The triangle inequality applied at $X_*(r,u)$ and $X_*(r,u_*)$, followed by Cauchy–Schwarz in (5) and (6), gives
$$
 \|X_i\|_2^2\le T_i^*
 \begin{cases}
 63+160+1/.00175 &\text{on }[.39,1.8],\\
 63+160\cdot1.34^2+100 &\text{otherwise}.
 \end{cases}
$$
This proves (1).

### Scalar verification of (6)

Use [the checker](ray-gain.cpp) with
~~~sh
leancap-run bash -c 'g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math ray-gain.cpp -o /tmp/ray-gain && /tmp/ray-gain'
~~~
It uses the same 2,596 forward boxes, bare recursion, Taylor enclosures and logarithmic quadrature as [the original scalar check](ray-state.md#rigorous-scalar-quadrature). We detail the changes.

Let $E(r)=D_0(r,u_*)$, $P(r)=\partial_u D_0(r,u_*)$, and $l(r)=\partial_{uu}D_0(r,2.5)-.02$. This last quantity is positive. The original square completion gives
$$
 D_0(r,u)\ge .01(u-u_*)^2+E(r)-P(r)^2/(2l(r)).
$$
Outside $[.725,.89]$ compare the last two terms directly to $c(r)\|X_*(r,u_*)\|_2^2$, computing the latter norm via
$$
 X_*(r,u_*)=\frac{f+\gamma/h}{1-\gamma/h}-\phi(d^2 h k_q)-(u_*-d)h
 \qquad (u=u_*).
$$
On $[.725,.89]$ one has $\gamma=0$, $E(q)=E'(q)=P(q)=0$, $X_*(q,d)=0$. For the derivative along $u_*(r)$ use
$$
 \dot X_*=\frac{f(1+f)}{1+2f}\bigg[\frac{-1-(s/r)h'(s/r)/h(s/r)}{r}
                           +\frac{2\beta}{u_*}\bigg]-\beta h,\qquad
 \beta=.474 .
$$
The checker verifies the uniform bounds
$$
 E''>.00079,\quad |P'|<.00452,\quad l>.121,\quad \|\dot X_*\|_2^2<.174 .
$$
Since $(.00079-.00452^2/.121)/(2\cdot .174)>.00175$, integration from $q$ suffices.

For the additional integrands $X_*^2,\dot X_*^2$ one can use $10^8\min(1,x^{-2})$ on the strip and $10^6\min(1,x^{-2})$ on the real axis, with $x$ the frequency modulus. Indeed $|\gamma/h|<.8$ on the strip and $|\gamma/h|\le.04 x^{-2}$ for $x\ge1$ by the bounds in the original check. There $|f|,|\phi(d^2 h k_q)|\le1482\min(1,x^{-4})$, so the displayed formula bounds $|X_*|$ by $9000\min(1,x^{-2})$. For the derivative, used only at $\gamma=0$, the factor $|(1+f)/(1+2f)|$ is at most one, and the bracket has modulus below $6$. On the real axis $0\le f<20$ and $f\le44x^{-4}$ for $x\ge1$. Thus the original contour and tail estimates give error below $10^{-7}$ per additional integral. For $h^2$ the original $10^{-10}$ allowance suffices. The replay yields a minimum lower ratio of $.00180$ over the six parts, using the derivative comparison in the central part.

## A two-sided estimate for a whole tail

All comparison constants in the rest of this note are universal in the stated price range. Define
$$
 \mathcal A_i=\|X_i\|_2^2+\|Y_i\|_2^2+(r_i-q)^2+(u_i-d)^2+e_{i+1}^2.
$$
Then
$$
 U_i^*\asymp \sum_{k\ge i}\frac{p_k}{p_i}\mathcal A_k .                     \tag{7}
$$
One direction is immediate from (1). For the other, transport and (1) give
$$
 \sum_{k\ge i}(p_k/p_i)U_k^*\le3600 U_i^* .
$$
At each site the $X$ term and the two spine terms are bounded by a constant times $U_k^*$, by (1) and [the scalar estimate](ray-state.md). Put $\sigma=X_k+Y_k=h/h_k-1$. We have $-1<\sigma<21$, since $B_k<2$. Thus $\sigma^2\le44D(\sigma)$, and the [reflected estimate](ray-state.md#the-reflected-inequality-and-the-diagonal-green-function) gives $\int D(\sigma)\le U_k^*$. This handles $Y$.

For the shunt let $r=r_k$, $u=u_k$, $j=k+1$ and use site $k$ units. The recursion is
$$
 r A_j(s/r)=u-u^2/(s^2+A_k(s)+u)+r e_j .
$$
Subtract the bare recursion. On $s\in[1,2]$ the rational expression is uniformly Lipschitz in $A_k,u$, and $r L(s/r)$ is uniformly Lipschitz in $r$. Both $h(s)$ and $h(s/r)$ have uniform positive lower bounds there. Hence
$$
 e_j^2\lesssim \|X_j\|_2^2+\|X_k\|_2^2+(r-q)^2+(u-d)^2
$$
by integration. The shifted sum is bounded as well, since $1/r_k<3.82$. This proves (7).

## Controlling the first-order pressure without differentiating the input

Define
$$
 v=-1-sh'/h,\quad D_L=h(L-sL'),\quad
 \Pi_i=\int\big[v X_i+D_L(X_i+Y_i)\big].
$$
This is the moment used in [the two-sided tangent estimate](ray-stress.md), here applied to the actual admittance differences. We claim
$$
                   |\Pi_i|\lesssim U_i^*.                                 \tag{8}
$$
The bound uses no derivatives of the actual admittances. It follows by a local cancellation, explained in detail to give an exact expression for the error on a single edge.

Use units $p_i=1$ and write $r=r_i,\ w=u_i,\ Z=r e_j,\ A=A_i(s),\ B=rB_j(s/r)$. Define the physical quantities
$$
 F=s^2+A+w,\quad b_w=w/F,\quad J=w-w^2/F+Z,\quad
 K=(s^2/r+B+J)^{-1},\quad
 G=1/F+b_w^2 K,\quad E=1/F+(1-b_w)^2K.
$$
Thus $J=r A_j(s/r)$, $K=h_j(s/r)/r$, $G=h_i(s)$ and $E$ is the edge Green integrand. Put $L_r=r L(s/r)$, $R_r=r R_0(s/r)$, $k_r=h(s/r)/r$, and write
$$
 x=h(A-L),\qquad a=h(w-w^2/(s^2/r+B+Z+w)-R_0),\qquad
 u=k_r(J-L_r),\qquad y=k_r(B-R_r).
$$
In particular $x=X_i(s),\ a=Y_i(s),\ u=X_j(s/r),\ y=Y_j(s/r)$, with $u$ used just in this section for the outgoing deviation. A bar indicates bare data and $k=k_q$. Then
$$
 \Pi_i-r\Pi_j=\int\mathcal Q,
$$
where
$$
 \begin{aligned}
 \mathcal Q={}&v x+D_L(x+a)-v(s/r)u-D_L(s/r)(u+y)\\
 &+s^2(G-h)+d(\bar E-E)
   -(w-d)(\bar E+s\bar E')+Z v(s/q)k .                                    \tag{9}
 \end{aligned}
$$
The last line integrates to zero by the two prices and the boundary terms of $s\bar E$ and $s k$.

At the bare data $\mathcal Q$ and **all its first derivatives** in $(A,B,r,w,Z)$ vanish at each frequency. To verify this, in the first line replace
$$
 D_L(x+a)\quad\text{by}\quad (L-sL')(h-G),\qquad
 D_L(s/r)(u+y)\quad\text{by}\quad (L_r-sL_r')(k_r-K).
$$
These are equalities to first order because $G=h/(1+x+a)$ and $K=k_r/(1+u+y)$. At fixed physical $J,K$ the variation of the reference dilation $r$ cancels, by
$$
 r\partial_r L_r=L_r-sL_r',\qquad r\partial_r k_r=v(s/r) k_r .
$$
Set $\ell=1/\bar F,\ b=d\ell,\ D_0=L-sL'-s^2$. The coefficient of the actual variation of $K$ vanishes by
$$
 L_q-s L_q'=b^2 D_0+d(1-b)^2,
$$
from $L_q=d-d^2/\bar F$. For the other terms use
$$
 (D_0+d)\ell^2=\ell+s\ell',\qquad
 [D_0 b-d(1-b)]\ell=s b',\qquad
 \delta b_w=\ell[(1-b)\delta w-b\delta A].
$$
The coefficient of $\delta A$ is $vh+h+sh'=0$ using $h=\ell+b^2 k$. The coefficient of $\delta w$ before the explicit subtraction is $\bar E+s\bar E'$ using $\bar E=\ell+(1-b)^2 k$. The last term cancels the variation from $Z$. This proves the claimed cancellation.

Here is a uniform integrable bound. With $m_s=\min(1,s^{-2})$,
$$
 |\mathcal Q|\lesssim x^2+y^2+
       m_s\big[(r-q)^2+(w-d)^2+Z^2\big].                                    \tag{10}
$$
For $0<s\le1$ all terms are bounded. In particular $s^2 G\le1$ and $E\le1/w$ by the network bound on the edge resistance. The bare first derivatives multiplied by $s$ are bounded by the spectral representations. In a fixed neighborhood of the bare data the two denominators are uniformly separated from zero, since $L(0)>.259$ and $d>.864$. All needed derivatives through order two are bounded there, using the uniform bounds on the logarithmic frequency derivatives of the bare admittances and resolvents. These follow termwise from the positive spectral representations, since each fixed number of logarithmic derivatives costs a constant multiple of the original kernel. The same observation bounds derivatives in $r$ of $L_r,R_r,k_r$ throughout its compact range. Taylor's theorem now gives (10) in the neighborhood, using $|B-R_q|\lesssim |y|+|r-q|$. Outside it the right side is bounded away from zero.

For $s\ge1$ put $t_0=s^{-2}$. Factor $s^2$ from the denominators. The result is a rational expression with denominators separated from zero in $t_0\in[0,1]$, the bounded nonnegative admittances and the mass variables in their stated ranges. The bare functions and their needed $r$ derivatives are bounded after writing
$h=t_0+O(t_0^2)$, $k_r=r t_0+O(t_0^2)$, $v(s/r)=1+O(t_0)$, $D_L(s/r)=O(t_0)$, and likewise at $s$. These expansions with up to two $r$ derivatives follow from $h^{-1}=s^2+L+R_0$ and the logarithmic derivative bounds above. In (9) the first line is
$$
 t_0[A-L-r(w+Z-L_r)]+O(t_0^2).
$$
The column term is $t_0[L+R_0-A-w]+O(t_0^2)$, and the remaining terms are $O(t_0)$ with their coefficients of $t_0$ independent of $A,B$, since $E=(1+r)t_0+O(t_0^2)$. All remainders here hold also with up to two derivatives in the five variables. Hence second derivatives involving $A$ or $B$ are $O(t_0^2)$, and the others are $O(t_0)$. Taylor's theorem on the segment from the reference and $h,k_r\asymp t_0$ prove (10).

Finally $|\Pi_i|$ is uniformly bounded directly by the integrable decay of $X_i,Y_i$. Telescope (9) to the right using $p_i\to0$ there. The integral of (10) is bounded by a constant times $\mathcal A_i+\mathcal A_j$, so (7) gives (8).

In particular one may use $\Pi_i$ as an additional variable in a nonlinear local comparison. For any bounded real list $\lambda_i$ the exact contribution of $2\lambda_i\Pi_i$ to a difference of consecutive quantities is
$$
 2\lambda_j\Pi_j-2\lambda_i\Pi_i=
 2(\lambda_j-r_i\lambda_i)\Pi_j-2\lambda_i\int\mathcal Q .
$$
This separates a pressure multiplier from a purely local second-order error. Determining its sign or controlling it sharply enough for unrestricted rigidity requires a further estimate.
