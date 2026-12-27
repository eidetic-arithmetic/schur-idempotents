# Weighted pressure when the static input is small

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use the two-sided profiles, price range, bare constants $q,d$, site units and measure of [the pressure gain](ray-gain.md). Thus $t_*\le t\le 1.2751590669$, $.763\le q\le.769$, and at $j=i+1$ we write
$$
 r=p_j/p_i,\quad w=w_i/p_i,\qquad
 a_i(s)=J_i(p_i s)/p_i,\quad e_i=z_i/p_i,\quad A_i(s)=a_i(s)+e_i .
$$
Here $a_i$ is the incoming admittance from the left. Use $U_i,T_i$ for the pressure and one-step loss with input $a_i$, and $U_i^*,T_i^*$ for the versions with input $A_i$. Thus, writing $g$ for the bare singleton slack,
$$
 U_i=U_i^*+g e_i,\qquad T_i=T_i^*+g e_i,\qquad U_i-T_i=r U_j .
$$

**Theorem.** Make either choice
$$
       (B_i,V_i)=(a_i(0),U_i)\qquad\text{or}\qquad
       (B_i,V_i)=(A_i(0),U_i^*).
$$
Use the same choice at both sites. At every transition the following estimates hold.
$$
 \begin{aligned}
 B_i/w\le .004 &\quad\Longrightarrow\quad
              \frac{V_j}{B_j}\le(1-10^{-7})\frac{V_i}{B_i},\\
 B_i/w\le .04 &\quad\Longrightarrow\quad
              \frac{V_j}{\sqrt{B_j}}\le(1-10^{-7})\frac{V_i}{\sqrt{B_i}} .
 \end{aligned}                                                           \tag{1}
$$
In particular the weight
$$
  \omega(B)=\min\left(\frac1B,\frac1{\sqrt{.018 B}}\right)
$$
gives $\omega(B_j)V_j\le(1-10^{-7})\omega(B_i)V_i$ whenever $B_i\le .018$. Indeed $w>1/2.22$ and the ratio of weights is then at most $\sqrt{B_i/B_j}$. For $B_i\ge .018$ the ratio of these weights is at most $B_i/B_j$, so one may use any estimate proved for the reciprocal weight on that range. These results concern the indicated small inputs only.

## Necessary conditions at a maximum

Take a compact invariant family with common profile constants
containing a nonbare point. For either convention choose a point
and a site $j$ attaining the maximum of $\omega(B_j)V_j$ and put
$i=j-1$. These maxima exist by continuity of the electrical
responses and summable domination of the pressure. They are
positive. Otherwise the gain bound would force both spine ratios
to be bare throughout, and the [rigidity theorem for a constant
ratio](ray-edge.md) would give only the bare point.

At this predecessor $B_i>.018$. Furthermore put $a=A_i(0)/w$
and $b=B_i/w$. In the convention excluding the current shunt,
and then in the convention including it, respectively,
$$
 \begin{aligned}
   e_i/w &\le a-\frac{a}{(1-1/3600)(1+a)},\\
   r e_j/w &\le (1-1/3600)a-\frac{a}{1+a}.
 \end{aligned}
$$
The two maxima may occur at different points. Indeed $V_i>0$
by the physical contraction, so the clipped weight bound
excludes $B_i\le .018$. On the remaining range the ratio
$\omega(B_j)/\omega(B_i)$ is at most $B_i/B_j$.
Consequently $r B_j\le (1-1/3600)B_i$.
The electrical recursion gives $r B_j/w=a/(1+a)$ in the first
case, with $b=a-e_i/w$, and $r B_j/w=a/(1+a)+r e_j/w$
in the second case, with $b=a$.

## Scalar form

The proof will use
$$
 a=A_i(0)/w,\qquad b=B_i/w,\qquad 0<b\le a,
 \qquad D(x)=x-\log(1+x),\quad x=h(A_i-L),
$$
where $L,R_0$ and $h=(s^2+L+R_0)^{-1}$ are the two incoming functions and the diagonal Green function of the bare comparison. The static recursion by parallel addition gives
$$
 r B_j\ge w\,a/(1+a).
$$
Equality holds with the first choice. By [the two pressure bounds](ray-gain.md), for $W_i=T_i$ or $T_i^*$ in the respective cases,
$$
 rV_j\le V_i-W_i,\qquad
 U_i^*\le \int D(x),\qquad
 W_i\ge V_i/3600,\qquad 0\le V_i\le 5.52 .
$$
The last estimate uses $g<.01$, $e_i<1.284$. For the second choice the transport inequality drops $g z_j/p_i$ from the loss.

Fix $\delta=1$ or $1/2$, and set
$$
        \ell=1-r^{1-\delta}\left(\frac{a}{b(1+a)}\right)^\delta .
$$
Then $V_j/B_j^\delta\le (V_i-W_i)/[(1-\ell) B_i^\delta]$. For $\ell\le0$ this proves (1). For $\ell>0$ a sufficient estimate is
$$
                     T_i^*-\ell\int D(x)\ge 10^{-6}.                         \tag{2}
$$
Indeed $W_i-\ell V_i\ge T_i^*-\ell U_i^*$. If $V_i>0$, then $10^{-6}/V_i>10^{-7}$, and $V_i=0$ directly forces $V_j=0$.

We verify (2) under each of the following sets of hypotheses.
$$
\begin{array}{c|c|l}
 &\text{range}&\text{upper bound for }\ell\\ \hline
 \mathrm{I}& .26\le r\le1.041,\quad 0<a\le .20
   & 1-\sqrt{r/\big[(1+a)\min(1,.04/a)\big]}\\
 \mathrm{II}&1.03\le r\le3.821,\quad 0<a\le .0041 & .004001
\end{array}                                                               \tag{3}
$$
For $\delta=1/2,\ b\le .04$, positive $\ell$ requires $r<1.04$ and $a<.20$ since $r>.26$. This gives I. For $\delta=1,\ b\le .004$, positive $\ell$ requires $a<.004/(1-.004)<.0041$, and $\ell\le .004$. For this case use II at $r\ge1.03$ and the following extra bound enforced by the checker for the first $a$ interval of I. Throughout $0<a\le.02$ it uses the larger of $.004001$ and $1-\sqrt{r/1.02}$. Thus (2) holds there for $\ell\le .004$ even when the formula in (3) gives a smaller number.

## Reduction for the interval check

Use the same $\gamma$ as in [the one-step bound](ray-state.md), with its dependence on $r$. Write
$$
 \tau=1-\gamma/h,\qquad k=h(s/r)/r,\quad f(1+f)=w^2 h k\tau,\quad
 m=\frac{1+f}{\tau},\quad x_*=m-1-h(w-R_0).
$$
The pressure minimization with its retained loss gives
$$
 T_i^*\ge D_0(r,w)+
 \int\left[D\!\left(\frac{x-x_*}{m}\right)+
        f\frac{(x-x_*)^2}{m(m+x-x_*)}\right].                              \tag{4}
$$
Indeed $m=h F_*$ there and $m+x-x_*=h(s^2+A_i+w)$. The term $D_0$ denotes the scalar lower bound without the loss, as in [the gain proof](ray-gain.md#lower-bound-in-1). With $w_*=d+.474(r-q)$, use
$$
\begin{array}{ll}
 \mathrm{I}:&D_0(r,w)\ge .01(w-w_*)^2,\\
 \mathrm{II}:&D_0(r,w)\ge .0015(w-w_*)^2+.0042(\sqrt r-\sqrt q)^2 .
\end{array}                                                               \tag{5}
$$
The first is (6) of the gain proof. For the second combine $.15$ of that bound with $.85$ of the bound $D_0(r,w)\ge .005(\sqrt r-\sqrt q)^2$ on $1.03\le r\le3.821$. The latter is checked by the function radial in the [source](ray-shallow.cpp). It calls the original scalar check with unchanged formulas, restricting the interval of mode 4 to $[1.029,1.8]$. Modes 4 and 5 now give the lower ratio $.00506761$ to the shown digits.

### Lower bound at each frequency

Take an interval $[s,S]$ of positive frequencies and boxes for $q,r,w,a$. In this calculation a lower or upper endpoint subscript on a quantity denotes an enclosure. Use the [admittance envelopes](ray-slope.md) and the adjacent mass bounds to enclose $x$ by
$$
 x\in[l,u],\quad
 A_i\in\left[\max\left(a_-w_-,\frac{.45s}{.671+s}\right),
                    \min(3.284,a_+w_++1.415S)\right].
$$
For the second term of the lower endpoint use $x=h(s^2+A_i+R_0)-1$, with the frequency evaluated inside the interval. For the other terms use $x=h(A_i-L)$. Let $P$ be an upper bound for $m$, $f_-$ a nonnegative lower bound for $f$, $[b_-,b_+]$ an enclosure for $x_*$ and $\beta$ an upper bound for $\ell$ with $\beta\ge0$. We lower bound the integrand in (4) minus $\beta D(x)$.

For $x\le0$ let
$$
 b=\max(b_-,l),\qquad e=\min(0,u,b),\qquad
 d_1=\frac{1}{2P^2}+\frac{f_-}{P\max(.2,P+e-b)} .
$$
The minimum is bounded below by the minimum of
$$
                  d_1(x-b)^2-\beta D(x),\qquad l\le x\le e.                \tag{6}
$$
Indeed for $x\le b_-$ the bounds follow from $D(y)\ge y^2/2$ for $-1<y\le0$ and $m+x-x_*\le P+e-b$ on that part. If $b=l>b_-$, we only use (6) at $l$. For $x\ge b$ in the negative interval, drop the loss and use $-D(x)\ge-D(b)$. To minimize (6) use the endpoints and the larger derivative root, when real and in the interval. After multiplication by $(1+x)/(2d_1)$ the derivative becomes
$$
                 x^2+v x-b,\qquad v=1-b-\beta/(2d_1).
$$
The code clips the discriminant below at zero and projects the point onto the interval, which only adds candidate points when there is no interior minimum.

Split the positive interval into pieces $[y,z]$ by taking each new endpoint to be $y+.3(1+y)$ or the right endpoint, whichever comes first. On one such piece put
$$
 b=\min(z,b_+),\qquad
 d_1=\frac{1/2+f_-}{P(P+z-b)},\qquad g_1=\frac{\beta}{2+y}.
$$
A lower bound is the minimum of
$$
                 d_1(x-b)^2-g_1 x^2,\qquad y\le x\le z .                   \tag{7}
$$
For $x\ge b_+$ use $D(v)\ge v^2/[2(1+v)]$ for $v\ge0$. In both terms of the loss one can replace $x-x_*$ by $x-b$ since $u^2/(m+u)$ is increasing for $u\ge0$. Also $D(x)\le x^2/(2+x)$ on this side, by $\log(1+x)\ge 2x/(2+x)$. For $x\le b$ compare to $-g_1 b^2$. If the quadratic is convex the program takes the minimum of the supporting line at a computed minimizer. If it is concave the endpoints suffice. Use the least value over the two signs and all pieces.

### Enclosing the bare data

The bare left and right responses $L,R_0$ are increasing in frequency. For $q\in[\alpha,\alpha']$, the upper comparison uses left edges evaluated at $\alpha$, left frequency shunts at $\alpha'$, right edges at $\alpha'$ and right frequency shunts at $\alpha$. This increases each individual conductance. Interchanging $\alpha,\alpha'$ gives a lower comparison. For the upper comparison the recursions at frequency $s$ are
$$
 \begin{aligned}
 L(s)&=\frac{2}{1+\alpha}\ \parallel\
 \left[\alpha' s^2+\alpha^{-1} L(\sqrt{\alpha\alpha'}\,s)\right],\\
 R_0(s)&=\frac{2\alpha'}{1+\alpha'}\ \parallel\
 \left[s^2/\alpha+\alpha' R_0(s/\sqrt{\alpha\alpha'})\right].
 \end{aligned}
$$
Here only these two formulas use $L,R_0$ for the comparison functions. Use 108 steps from the crossing-edge upper bounds or from the lower bounds $2(1-\alpha)/(1+\alpha)$ and zero, with $\alpha$ now the parameter for the left edges. The left lower bound follows by the series sum at frequency zero. For $k$ evaluate at the geometric mean of the two $r$ endpoints and allow a factor $\sqrt{r_+/r_-}$ in either direction using $|-1-sh'/h|\le1$. For $\gamma$ the only nonmonotone factor requiring an interior check is $(3y-1)/(1+y)^3$, whose maximum is at $y=1$.

The formula
$$
             m=\frac{1+\sqrt{1+4w^2hk\tau}}{2\tau}
$$
is increasing in $k,h,w$ and decreasing in $\tau$. For $x_*$ use midpoint values $w_0,h_0$ in $m-1-h(w-R_0)$, enclose the other variables independently, then allow the changes in $w,h$ using
$$
 \partial_w x_*=h(\alpha_1-1),\qquad
 \partial_h x_*=w(\alpha_1/2-1)+R_0,\qquad
 \alpha_1=\frac{2wk}{\sqrt{1+4w^2hk\tau}} .
$$
These partials hold the other variables including $\tau$ fixed. First vary $h$ at $w_0$, then $w$. The ratio $\alpha_1$ increases with $w,k$ and decreases with $h,\tau$.

### Verification

Place [the source](ray-shallow.cpp) next to [the calibration source](ray-state.cpp) and run

~~~sh
leancap-run bash -c 'g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math ray-shallow.cpp -o /tmp/ray-shallow && /tmp/ray-shallow'
~~~

The extra check for (5) uses the [same arithmetic as the calibration](ray-state.md#rigorous-scalar-quadrature). The remainder begins with $q\in[.76299,.76901]$ and uses the following five intervals for $r$, with initial subdivision counts $9,20,21,14,16$.
$$
 [.26,.39],\quad [.39,.68],\quad [.68,1.041],\quad
 [1.03,1.8],\quad [1.8,3.821].
$$
For the fourth interval the subdivision starts at $1.041$ with its first box extended down to $1.03$. Shared subdivision endpoints use their binary64 values, as do the choices of $\gamma$ and $w_*$ in the earlier checks. In I split $a$ at
$$
 0,\ .02,\ .03,\ .04,\ .043,\ .05,\ .06,\ .085,\ .12,\ .20 .
$$
In II use one interval from $0$ to $.0041$. In I take the upper bound for $\ell$ in (3) with $r=r_-$ and the maximum over the $a$ interval, allowing $0$ throughout and $.004001$ on the first interval. The maximum of $(1+a)\min(1,.04/a)$ occurs at the point nearest $.04$. Discard bands with the maximum smaller than $r_--10^{-11}$ except the first, and add $10^{-10}$ to the bound for $\ell$. These allowances cover the rounding of the bands and constants. In II simply take $\beta=.004001$.

Use the [adjacent bounds](ray-shares.md) to test
$$
     \max(.45,r_-/2.22)-10^{-12}\le w\le\min(2,2r_+)+10^{-12} .
$$
Bisect in $w$ as necessary down to lengths below $.002$, then if necessary retry after bisecting both $r,q$ up to four levels. In evaluating (5), $w_*$ increases in both $r,q$ since $2/(1+q)^2>.474$. Thus its endpoints suffice to bound the distance to the $w$ interval from below.

At subdivision level $n=0,\ldots,4$ use successive frequency endpoints starting at $2^{-23}$, multiplying by $1+.022/(1+n)$ until reaching at least $256$. Use the minimum lower bound from (6) and (7) times the length on each interval. These are lower sums with no quadrature error. The program deducts $8\cdot10^{-6}$ from the resulting bound including (5) and tests strict positivity. The final line in the replay is

~~~
j 4 calls 2125 boxes 36538 margin 2.93253082e-08
~~~

### Error allowances

Outside the grid we can discard the nonnegative terms, losing only $\beta D(x)$. Here $\beta<.51$. For $s<2^{-23}$ we have $R_0>.9s$ by (4) of the [gain bound](ray-gain.md), $h\ge1/(2+s^2)>.49$, $A_i\le .4+\sqrt2 s$ and $h\le3.86$. Thus $1+x>.44s$ and $D(x)\le1.6-\log(.44s)$. For $s>256$ use $|x|\le3.284/s^2$ and $D(x)\le x^2$. The two tails together cost less than $1.5\cdot10^{-6}$.

Here are details for the real arithmetic in the new lower sums. Use IEEE binary64 with rounding to nearest, including square roots, without fused operations. Every grid endpoint is the same binary number in the two adjacent cells.

* The bare recurrence uses only positive sums, products, quotients and the initial factor $1-\alpha$ with exact subtraction. The source terms at every step have relative error below $6\cdot10^{-14}$, counting fewer than 500 elementary rounding errors, including those of each copy of the product $\alpha\alpha'$. A positive sum and a parallel sum propagate at most the larger of the two input relative errors by monotonicity and homogeneity. Including local operations gives fewer than ten additional units of roundoff at each step. The initial right value zero in the lower comparison is exact. After 108 steps the relative error of each output is below $10^{-12}$, including frequency scaling and inversion for $h$. Widen each bound relatively by $10^{-11}$ and repeat this widening on scaling to $k$.
* Use $10^{-9}$ absolute widening for $\tau$. The code checks raw endpoints between $.45$ and $10$. For the small-$r$ rule the possible cancellation in $3y-1$ has absolute error bounded using $(3y+1)(2+s^2)/(1+y)^3\le10$ with $y=(s/\ell)^2$ and $\ell\le.145$ the length scale of that rule. Indeed the errors in $y$ are below $10^{-14}$ relatively and this bound controls also the multiplication by $1/h$, with the same estimate at the opposite endpoint of a cell up to a factor $1.05$. The other rule uses only positive operations before the subtraction from $1$. Thus errors here are below $10^{-11}$.
* In the subsequent formulas $h\le4$, $k\le16$, $w\le2.001$, $.44<\tau<10.1$. The positive expressions for $m$, $1+2f$, $\alpha_1$ have fewer than 30 relative rounding errors each and are bounded by $100$. For the endpoints of $x_*$ the terms including the partial derivative bounds have magnitude below $2000$ each, with fewer than 100 elementary operations on any path. The source uses absolute widening $10^{-10}$ on $f_-,P$ and $10^{-8}$ on both endpoints for $x_*$. For the input interval use $10^{-11}$, since in $h(s^2+.45s/(.671+s)+R_0)-1$ the positive expression is bounded by $4$, and the other endpoint expressions are bounded in absolute sums by $4(3.284+1.14)$ after taking the upper cap. In the uncapped expression $h(1.415S+a_+w_+-L)$ one can also use $h\le\min(4,s^{-2})$.
* The coefficients $d_1$ are rounded down by an extra $10^{-9}$ and $g_1$ up by $10^{-9}$. Here $P>.08$, the second factors in the denominators are at least $.2$ or at least $P$, and the code checks $d_1<1000$. Even a cancellation in $P+e-b$ or $P+z-b$ costs less than $3\cdot10^{-14}$ absolutely since $P<40$, $-20<b<44$, $-1<e\le0$, $0\le z\le14$. The induced error including the other operations is below $8\cdot10^{-10}$. The individual pieces have shared binary endpoints.
* If (6) has an interior minimum at the larger root, both roots are negative, $-1\le b\le0$ and $0\le v\le2$. The discriminant then has absolute rounding error below $10^{-13}$. Its clipped square root has error at most $3.2\cdot10^{-7}$, so the projected root is within $2\cdot10^{-7}$ of the true minimum point. This costs at most $d_1(2\cdot10^{-7})^2$ by the upper bound $2d_1$ on the second derivative. The logarithm uses the reduced twice-atanh series of the calibration, with absolute error below $10^{-12}$ on the checked interval $[-.999999999,0]$. Indeed the series argument has modulus at most $1/3$, the subtraction in $1+x$ is exact for $x<-.5$ and the exponent in the reduction has magnitude below $31$. In (7) no accuracy is required for the point of tangency once projected onto the interval.
* The remaining polynomial and tangent evaluations together with the preceding root and logarithm errors cost less than $10^{-8}$ per frequency. For instance $d_1(x-b)^2$ uses at most five roundoff units times $1000\cdot45^2$ on the negative part and $1000\cdot34^2$ on the positive part. The extra tangent correction uses a slope bounded in absolute sums by $2(1000\cdot34+.51\cdot14)$ times a distance of at most $14$, with fewer than twelve rounding errors. Including subtractions and the final additions still gives the stated bound.

The grid has fewer than 5000 cells, total length below $262$, and each computed lower value has modulus below $10^4$ as checked in the source. The $10^{-8}$ evaluation allowance thus costs less than $1.7\cdot10^{-6}$ after integration with $2/\pi$. The sum rounding error is below $1.5\cdot10^{-6}$ even before that factor, by $(5000+6)2^{-53}\cdot262\cdot10^4$. The factor itself is used with absolute error below $10^{-16}$ by the Machin formula, and rounding in (5) and the final combination costs less than $10^{-8}$. Together with the tails these errors are smaller than $6\cdot10^{-6}$. The deduction in the checker therefore leaves the claimed $10^{-6}$ in (2).
