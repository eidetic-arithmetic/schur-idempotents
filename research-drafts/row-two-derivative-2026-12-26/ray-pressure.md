# A pressure identity with two prescribed Green diagonals

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use the price equations on a whole line and the
[conditional pressure and measure](ray-response.md#a-scalar-test-for-any-stationary-law),
$d\mu=2\,ds/\pi$. The following elimination replaces comparison
of incoming functions by a function of the two endpoint masses
and the intervening conductance, plus a nonnegative integral.
It works at the critical price. No smallness or hypothesis on
available marks is needed.

Use the bare solution at price $t$, with column mass 1 at the
cut, edge mass $d=2q/(1+q)$ and next column mass $q$. Write $j^0$
for its incoming conductance and $h$ for its full Green diagonal
at the cut. Put $h_p(s)=p^{-1}h(s/p)$, $j_p^0(s)=p j^0(s/p)$,
$b=\int h\,d\mu=t-g$ and
$$
 A=\int s(j^0)'(s)h(s)\,d\mu,\qquad
 J=\int [s^2h-1-\log(s^2h)]\,d\mu .
$$
Both integrals converge by the admittance bounds, since
$s^2 h=1+O(s^{-2})$ at infinity and $h(0)>0$.
Define
$$
 m(v)=\frac{1+\sqrt{1+4v}}2,\qquad
 f(v)=2(m(v)-1)-\log m(v),\qquad
 \ell(y)=y-1-\log y.
$$

## The exact decomposition

Work in common physical units. Use $p=p_i$, $a=p_{i+1}$,
$w=w_i$, $z=z_i$, $j=J_i(s)$, $L=j+z+w+s^2/p$ and
$j^+=w-w^2/L$. Put
$$
 B_p(j)=-Ap+\int h_p j\,d\mu,\qquad
 U_i=B_{p_i}(J_i)-V(J_i,\text{actual tail at }i).
$$
$B_p$ is the affine tangent in the input to the pressure of the
fixed bare tail of scale $p$, by (9) and the rank-one formula
in the pressure lemma. In particular $U_i=0$ on the bare line.
For the comparison let
$$
 v=w^2h_p h_a,\quad m=m(v),\quad y=h_p L/m,\qquad
 \mathcal L(p,a,w)=(t-J-A)p+A a+(t-2b)w+\int f(v)\,d\mu.
$$

**Theorem.** Every price profile satisfies
$$
 \boxed{\displaystyle U_i-U_{i+1}=
 \mathcal L(p,a,w)+g z+
 \int\left[\ell(y)+(m-1)\frac{(y-1)^2}{y}\right]d\mu.}                 \tag{1}
$$
In particular the last integral is the **exact** cost of optimizing
over an unrestricted positive pivot at each frequency. The optimizer
is $L=m/h_p$. There is no assertion that it arises from any line.
All quantities in (1) scale by a common factor under simultaneous
rescaling of the masses.

Indeed the left side is $B_p(j)-B_a(j^+)-C(j,p,w,z)$ by elimination.
Replace $j$ by $L-z-w-s^2/p$ in the first tangent. Collect the
terms in $w,z$ using $\int h_p=\int h_a=b$ with measure $d\mu$.
Inside the integral, writing $u=h_p L$, what remains is
$$
 u+v/u-\log u-s^2h_p/p+\log(s^2h_p/p).
$$
The minimum of the first three terms is $1+f(v)$ at $u=m$,
and subtracting it gives exactly the integrand in (1), by
$m(m-1)=v$. The other terms including the constant integrate to
$-pJ$. This proves (1). At high frequency $y=1+O(s^{-2})$ and
$v=O(s^{-4})$, so these groupings are integrable.

At the bare masses $h_p=1/L+w^2h_a/L^2$, so $y=1$.
In particular $\mathcal L(1,q,d)=0$. For fixed $p,a$ this scalar
function is strictly convex in $w$ since
$$
 \mathcal L_w=t-2b+\int 2(m-1)/w\,d\mu,\qquad
 \mathcal L_{ww}=\int \frac{2(m-1)}{w^2(2m-1)}\,d\mu>0 .
$$
At $(1,q,d)$ the first derivative vanishes by the edge price,
since $(m-1)/w$ is the cross Green entry. The derivative in $a$
also vanishes there. Indeed the change of the next tangent
$B_a(j^+)$ at a matching input is zero to first order, by
differentiating $-Aa+\int h(s)j^+(as)\,d\mu$.
The last integral in (1) has zero derivative at equality. The
differentiations use $0\le s j'\le2j$ and $|s h'|\le2h$ by the
resolvent formulas, with locally uniform integrable tails as above.
Homogeneity now gives stationarity also in $p$.

One cannot drop the positive integral and just use a global
supporting plane for $\mathcal L$. Even with $p=1,w$ fixed,
as $a\downarrow0$, $\int f(w^2h h_a)\to0$. Indeed
$0\le f(v)\le2\sqrt v$, $h_a(s)\le C a/(a^2+s^2)$, and
$h(s)\le C/(1+s^2)$, giving $O_w(\sqrt a(1+|\log a|))$.
Since $t-2b<0$, large fixed $w$ then gives negative scalar cost.
This example concerns free parameters only.

## A sufficient pressure inequality

Write $T_i$ for the right side of (1). The trial retaining the
current shunt $z$ and continuing with bare masses at scale $p$
shows that
$$
 U_i\le g z+\int \ell(1+h_p(j+z-j_p^0))\,d\mu=:H_i .              \tag{2}
$$
This uses pressure maximality and the rank-one determinant formula.
The additional shunt simply changes the input by $z$ and costs
$tz$. One can also take the infimum over all nonnegative
replacements for $z$ where a singleton is available, including
zero. There is no replacement permission needed at a missing site
for the displayed choice. The logarithm has positive argument
since $h_p^{-1}>j_p^0$ at positive frequencies.

For a stationary law use $R_i=\sum_{j<i}1/w_j$. Then
$$
 \mathbb E [R_i T_i-H_i/w_{i-1}]\le0 .                               \tag{3}
$$
Indeed stationarity changes $\mathbb E R_i U_{i+1}$ to
$\mathbb E R_{i-1} U_i$, and $R_i-R_{i-1}=1/w_{i-1}$. The normalized
quantities are bounded by the profile bounds. A strict reverse
inequality away from the bare point would settle the problem.
The advantage of (1) is that the input in the two nonlinear terms
of (3) enters at the same frequency through just **one real variable**.
In particular the second nonnegative term in (1) need not be
estimated by a third-order Taylor remainder.

## Matching across an edge

There is a constraint on using the pointwise minimum in (1) at
two consecutive sites. Put $u_i=m_i/h_{p_i}$ and
$$
 r_i= u_i-w_i-s^2/p_i,\qquad o_i=w_i-w_i^2/u_i .
$$
The boundary mismatch satisfies the exact relation
$$
 r_{i+1}-o_i-z_{i+1}
 =-u_{i+1}(y_{i+1}-1)+\frac{w_i^2}{u_i}(1-1/y_i).
$$
It follows directly by substituting $L_i=u_i y_i$ in the update.
In particular equality at every pivot forces $r_i=j_i+z_i$,
$o_i=j_{i+1}$. At high frequency $r_i\to
p_i(d+d/q)-w_i$ since $h_{p_i}^{-1}=s^2/p_i+p_i(d+d/q)+o(1)$.
Thus $w_{i-1}+w_i+z_i=2p_i$ at equality.

## An exact identity in both directions

Write $E_i^\to$ for the nonnegative integral in (1).
Let $E_i^\leftarrow$ use the pivot from the opposite end of
the same edge, interchanging $p,a$ and including $z_{i+1}$ at
that end. Let $G_{ii}$ be the true Green diagonal and put
$$
 D_i'=\int\ell(h_{p_i}/G_{ii})\,d\mu .
$$
Then
$$
 E_i^\to+D_{i+1}'=E_i^\leftarrow+D_i'.                             \tag{5}
$$
In particular, by [rigidity at one cut](ray-atoms.md), a single
zero of $D_i'$ or of $E_i^\to$ forces the entire line to be bare.

To see (5), at each frequency take the true two-site Green
matrix $G$ and the positive matrix $H$ of diagonal $h_p,h_a$
whose inverse has off-diagonal $-w$. The latter has diagonal
entries $m/h_p,m/h_a$ in its inverse, by direct inversion.
The precision $G^{-1}$ has diagonal entries $L$ and the reverse
pivot, with the same off-diagonal. In the quadratic form for
$G^{-1}$ eliminate the first coordinate, writing the form as
$L(x_1-w x_2/L)^2+x_2^2/G_{22}$ in local indices $1,2$.
Taking its trace against $H$ gives
$$
 y+L h_a(w/L-w h_p/m)^2+h_a/G_{22}.
$$
Also $\det(G^{-1}H)=y h_a/G_{22}$. Thus the left side of (5)
integrates $\operatorname{Tr}(G^{-1}H)-2-\log\det(G^{-1}H)$.
Eliminating the other coordinate proves the identity.

Consequently $U_i'=D_i'+g z_i-U_i$ satisfies
$$
 U_{i+1}'-U_i'=\mathcal L(p,a,w)+g z_{i+1}+E_i^\leftarrow .
$$
This gives the reverse transport without assuming summability
of the left tail. The two signed quantities split an explicitly
nonnegative total. Positivity of each separately is not assumed.

## Rigidity from equality in the pivot minimization

**Proposition.** If the last integral of (1) vanishes at every
site, the line is bare. No hypothesis on the scalar costs is needed.

Indeed $y_i=1$ everywhere by continuity at positive frequency.
The functions $h_{p_i}$ obey the true recursion
$$
 h_{p_i}=1/L_i+(w_i/L_i)^2 h_{p_{i+1}} .
$$
This follows from $m(m-1)=w_i^2h_{p_i}h_{p_{i+1}}$.
Iterate to the right for each fixed $s>0$. The terminal error
goes to zero since both candidates there are at most $p_j/s^2$
and $w_i/L_i<1$. Thus every Green diagonal is the bare diagonal
scaled by its own column mass.

Here is a general fact about Jacobi matrices on the line that
makes this information decisive. Let $D=P^{1/2} L P^{1/2}$
be the [grounded Jacobi operator](ray-unique.md), $-c_i$ its
off-diagonal on edge $i$, and $M_i(n)=\|D^n\delta_i\|$.
Then
$$
 \lim_{n\to\infty}\frac{M_{i+1}(n+1)}{M_i(n)}=c_i .                 \tag{4}
$$
To see this, every fixed coordinate vector has unbounded spectral
support. Indeed the component of $D^n\delta_i$ at $i-n$ has
absolute value $\prod_{k=i-n}^{i-1}c_k$ whose $n$th root tends
to infinity by backward exponential growth. Hence
$M_i(n-1)/M_i(n)\to0$ by log convexity. Restrict $D$ to the right
of $i$ with its principal diagonal intact, obtaining a bounded
operator $D_+$. Expansion from the first crossing gives
$$
 D^{n+1}\delta_{i+1}
 = D_+^{n+1}\delta_{i+1}
   -c_i\sum_{k=0}^n (D_+^k)_{i+1,i+1}D^{n-k}\delta_i .
$$
Extend right-hand vectors by zero. The terms with $k\ge1$ have
total norm $o(M_i(n))$, since for $C=\max(1,\|D_+\|)$ the sum
of $C^k M_i(n-k)/M_i(n)$ over $1\le k\le n$ tends to zero.
For example this sum obeys the recursion
$S_n=C M_i(n-1)(1+S_{n-1})/M_i(n)$. The first term on the right
is negligible as well. This proves (4), using only unbounded
moment growth and a bounded right restriction.

Let $M^0(n)$ be the bare values at column mass one. Equality
of the Green diagonals gives $M_i(n)=p_i^{2n} M^0(n)$, since
the physical Green diagonal divided by $p_i$ is the diagonal
resolvent of $D$. Equivalently take all finite orders of the
expansion at positive infinity, justified by the finite moments.
Divide (4) by its bare version. The limit
$$
 \lim_{n\to\infty}(p_{i+1}/q)^2
       \left(\frac{p_{i+1}}{q p_i}\right)^{2n}
       =c_i/(d\sqrt q)
$$
is finite and positive. Thus $p_{i+1}=q p_i$ and $w_i=d p_i$.
The first moment or the preceding high-frequency identity gives
$z_i=0$. In fact the same ratio conclusion follows from just
$\log M_i(n)=2n\log p_i+\log M^0(n)+o_i(n)$ at every fixed site,
and then the [one-ratio theorem](ray-edge.md) suffices under the
price equations.

The missing step is a signed estimate with this matching constraint,
or a different comparison that enforces it automatically. The
pointwise optimum by itself is a relaxation.
