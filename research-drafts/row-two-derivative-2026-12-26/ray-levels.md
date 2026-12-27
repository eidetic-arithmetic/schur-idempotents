# A convex representation by Green level sets

Jason Gray and Nick Etz · Research note with AI assistance from OpenAI Codex

The level variable separates three sources of the error in a Green
diagonal. It also gives a comparison across each edge in which
the only error from changing an order is a **nonnegative** cost.
The construction works at arbitrary amplitude. For the application
to rigidity see [the two signed inequalities](#two-signed-inequalities-at-each-column).

## Intervals of frequencies

Use a finite path with positive column and edge masses,
nonnegative shunts and positive definite $L$, or the
[two-sided bounds](ray-rigidity.md#two-sided-profiles). Write
$$
 d_i=\sqrt{p_i},\quad G(s)=(L+s^2 P^{-1})^{-1},\quad
 g_i(s)=G_{ii}(s),\quad S_i(u)=|\{s>0:g_i(s)>u\}| .
$$
Use $d\mu=2\,ds/\pi$, and abbreviate integration over levels
by $\int_* f=(2/\pi)\int_0^\infty f(u)\,du$ and
$\iint_* f=(2/\pi)\int_0^\infty\int_0^\infty f(u,v)\,du\,dv$,
with just **one** factor $2/\pi$.

The $g_i$ decrease strictly from $a_i=g_i(0)>0$ to zero by
the positive resolvent representation. Thus the level sets are
intervals. Put
$$
 \phi(x)=\sqrt{1/4+x}-1/2,\quad
 \psi(x)=2\phi(x)-\log(1+\phi(x)),\qquad
 K_w(u,v)=\frac{w^2}{\sqrt{1+4w^2uv}} .
$$
The following formulas include the column and singleton prices:
$$
 \begin{aligned}
 b_i=Y_{ii}&=\int_* S_i,\qquad
 c_i=X_{ii}=\frac1{3p_i^2}\int_*
                      [(p_i/u)^{3/2}-S_i(u)^3],\\
 \int\psi(w^2g_i g_j)\,d\mu
   &=\iint_* K_w(u,v)\min(S_i(u),S_j(v)).                       \tag{1}
 \end{aligned}
$$
The first two follow by layers from the [Green integrals](ray-rigidity.md#entries-seen-from-the-far-right),
using $g_i\le p_i/s^2$ in the second. For the last formula, the
mixed derivative of $\psi(w^2uv)$ is $K_w$, and the two intervals
overlap on exactly their shorter length. On an edge $ij$, the
derivative of the last integral in $w$ with the two functions fixed
is $2Y_{ij}$ at $w=w_{ij}$. Indeed
$w_{ij}G_{ij}=\phi(w_{ij}^2g_i g_j)$ by two-site inversion.

Define the vertex cost
$$
 J(S,d)=\int_*\left[\frac{S(u)^3}{3d^2}-\frac{S(u)}u+
                              \frac{2d}{3u^{3/2}}\right].            \tag{2}
$$
It equals $\int \ell(s^2g(s)/d^2)\,d\mu$ for the decreasing
function $g$ with these level lengths, where $\ell(x)=x-1-\log x$.
Indeed the integrand in (2) is the oriented integral of
$s^2/d^2-1/u$ from $d/\sqrt u$ to $S(u)$. Exchange the order on
each of the two regions to obtain the assertion. The integrand
is nonnegative and jointly convex in $S,d$, by the perspective
of the cubic on $[0,\infty)$.

## A convex formula for the trace

On a finite path,
$$
 \begin{aligned}
 2\operatorname{Tr}\sqrt{P^{1/2} L P^{1/2}}
  =\min_T\ \bigg\{&
 \sum_i [J(T_i,d_i)+L_{ii}\int_* T_i]\\
 &-\sum_{ij\ {\rm edge}}\iint_* K_{w_{ij}}(u,v)
                         \min(T_i(u),T_j(v))\bigg\}.                \tag{3}
 \end{aligned}
$$
Allow any nonnegative integrable functions with finite vertex
costs, even without monotonicity. The unique minimizer up to null
sets is $S$. The objective is jointly convex in $T,d$. Each edge
integral is finite, for instance by the representation (1) for
decreasing rearrangements as an upper bound. More directly use
$\min(T_i,T_j)=\int_0^\infty\mathbf1_{T_i>s}\mathbf1_{T_j>s}\,ds$.
Since $K_w$ decreases in both variables, replace the two sets by
initial intervals of the same lengths. Then
$\psi(w^2 x y)\le2w\sqrt{xy}\le w(x+y)$ gives the bound.

Here is an allocation of each pair of levels which gives a supporting
plane, including where **both** lengths vanish. Assign the pair
$(u,v)$ to the endpoint with the shorter interval. In a tie at
zero assign it to $i$ if $u/a_i>v/a_j$ and to $j$ otherwise.
Ties on curves of measure zero will not matter. Write
$\chi_{ij}(u,v)$ for the indicator of assignment to $i$ and put
$$
 \lambda_{ij}(u)=\int_0^\infty K_{w_{ij}}(u,v)\chi_{ij}(u,v)\,dv,
 \qquad B_{ij}(u)=w_{ij}-\lambda_{ij}(u).
$$
Let $I_{ij}(s)$ be the incoming admittance from the $j$ side
through the edge at frequency $s$. Then
$$
 \begin{array}{ll}
 B_{ij}(u)=I_{ij}(S_i(u)), &0<u<a_i,\\
 \lambda_{ij}(u)=\phi(w_{ij}^2 u^2 a_j/a_i)/u,&u\ge a_i .
 \end{array}                                                        \tag{4}
$$
In the first case integrate over $0<v<g_j(S_i(u))$, obtaining
$\lambda_{ij}=w_{ij}G_{ij}/G_{ii}$ at that frequency. The second
case follows from the tie rule. In particular $B_{ij}(u)\le I_{ij}(0)$
for $u\ge a_i$, since $\phi(cu^2)/u$ is increasing.

The stationarity equation and the slack at the obstacle $S=0$ are
$$
 \Theta_i(u)=S_i(u)^2/p_i-1/u+L_{ii}-\sum_{j\sim i}\lambda_{ij}(u)
       \ \ge 0,\qquad \Theta_i S_i=0.                                \tag{5}
$$
For positive lengths use the diagonal inverse equation. At $u=a_i$
the same equality holds by continuity. Beyond that level,
$1/u+\sum_j\lambda_{ij}(u)$ decreases since it is the sum of
$(1-\deg(i)/2)/u$ and
$\sqrt{1/(4u^2)+w_{ij}^2 a_j/a_i}$ over the neighbors. Here
$\deg(i)\le2$ counts only edges. This explains the tie rule.

For test lengths $T_i$ and test square root masses $d'_i>0$ put
$$
 \begin{aligned}
 D_i(T_i,d'_i)&=\int_*
 \left[\frac{(T_i-\alpha_i S_i)^2(T_i+2\alpha_i S_i)}{3(d'_i)^2}
              +\Theta_i T_i\right],\qquad \alpha_i=d'_i/d_i,\\
 C_{ij}(T)&=\iint_* K_{w_{ij}}\left[
     \chi_{ij} T_i+\chi_{ji} T_j-\min(T_i,T_j)\right] .               \tag{6}
 \end{aligned}
$$
In the second line $T_i=T_i(u),T_j=T_j(v)$ and
$\chi_{ji}=\chi_{ji}(v,u)$. Both costs are nonnegative. The second
charges the length difference exactly when the selected endpoint
has become the longer one.

Expansion of the cubic and (1), (5) give the individual identity
$$
 J(T_i,d'_i)+\int_* T_i\left(L_{ii}-\sum_j\lambda_{ij}\right)
           =2c_i d_i d'_i + D_i(T_i,d'_i).                           \tag{7}
$$
For example the coefficient of $d'_i$ is
$\frac23\int_*[u^{-3/2}-S_i^3/d_i^3]=2c_i d_i$.
Summing gives the objective in (3) at $(T,d')$ as
$2\sum_i c_i d_i d'_i+\sum_i D_i+\sum_{ij\ {\rm edge}} C_{ij}$.
At $d'=d$ this proves (3) and uniqueness. All integrals in (7)
are well-defined by (1), (2) and boundedness of the allocations.
Equations (4)–(7) hold individually on the line as well.

In particular one can minimize (3) at prescribed columns and
maximize in the row masses after subtracting their linear price
penalties. On decreasing test lengths the dependence on each
edge mass is concave by (1), since
$\partial_w^2\psi(w^2xy)=2\phi(w^2xy)/(w^2(1+2\phi(w^2xy)))$.
An available singleton with penalty $t_i$ imposes simply the
linear bound $\int_* T_i\le t_i$. At a priced solution there is
a saddle, by (3), the edge derivative and complementarity.
No minimax interchange is needed.

### Extension to a finite tree

Formula (3) holds without a degree bound on a finite tree. Modify
the allocation when both lengths vanish. In each tree component
write $G_\lambda=(L+\lambda P^{-1})^{-1}$, with
$-\lambda_{\min}<\lambda<\infty$, where $\lambda_{\min}$ is the
least eigenvalue of $P^{1/2}LP^{1/2}$. The eigenvector there is
strictly positive by Perron–Frobenius, so each diagonal decreases
from infinity to zero. Define $\lambda_i(u)$ by
$(G_{\lambda_i(u)})_{ii}=u$. Assign the pair to the smaller
of $\lambda_i(u),\lambda_j(v)$. This agrees with the original
rule where at least one length is positive. Two-site elimination
still applies since deletion of the edge separates its endpoints,
and gives
$$
 \lambda_{ij}(u)=w_{ij}(G_{\lambda_i(u)})_{ij}/u,\qquad
 \Theta_i(u)=\frac{\max(0,-\lambda_i(u))}{p_i}.
$$
These allocations are bounded by continuity, the limiting
eigenvector ratios at the lower endpoint and the inverse expansion
at infinity. This proves (5) and hence (3) and (7) on the tree.

## Two signed inequalities at each column

Now impose the [whole-line price equations](ray-edge.md#the-result)
with $t_*\le t\le1.2751590669$. Use the bare reference at the
same price with $b=\int h\,d\mu$, gap $g=t-b$, and constants $A,J$
of [the pressure formula](ray-pressure.md#the-exact-decomposition).
Write $B=t-J-A$. Here $J$ without arguments is the value of (2)
at the bare unit site. At each site use
$$
 H_i(s)=h(s/p_i)/p_i,\quad T_i(u)=|\{s>0:H_i(s)>u\}|,
 \quad D_i=D_i(T_i,d_i).
$$
Thus the test column mass is the actual mass, and the test levels
are those of a bare site in its own units. Define
$$
 \begin{aligned}
 F_i^-&=\int_* T_i B_{i,i-1}
   -w_{i-1}(b_i-Y_{i,i-1})-A p_i,\\
 F_i^+&=\int_* T_i B_{i,i+1}
   -w_i(b_i-Y_{i,i+1})-B p_i .
 \end{aligned}                                                       \tag{8}
$$
For the two choices of neighbor $j=i\pm1$ put
$$
 E_i^\pm=\int_*\int_{S_i(u)}^{T_i(u)}
                [I_{ij}(s)-B_{ij}(u)]\,ds .
$$
These are nonnegative by (4) and the monotonicity of each incoming
admittance. Use the one-sided pressure excess $U_i$ of
[the pressure identity](ray-pressure.md#the-exact-decomposition)
in physical units.

**Theorem.** The diagonal error splits as
$$
 D_i'=\int\ell(H_i/g_i)\,d\mu=D_i+E_i^-+E_i^+ .
$$
At every column,
$$
 \boxed{\qquad
    F_i^-=U_i-E_i^-\ge D_i+g z_i+E_i^+,\qquad
   -F_i^+=U_i-g z_i-D_i'+E_i^+\ge E_i^+ .\qquad}                      \tag{9}
$$
In particular $F_i^->0$ on every nonbare solution, including at
the crossing. No singleton inequality at a missing site enters.
For $j=i+1$ the exact coupling of the two tests is
$$
 -F_i^+-F_j^-=\mathcal L(p_i,p_j,w_i)+C_{ij}(T),                     \tag{10}
$$
where $\mathcal L$ is the [scalar cost](ray-pressure.md#the-exact-decomposition).
Thus $C_{ij}$ is an explicit nonnegative correction to that cost
using only the order of the actual two level lengths.

**Proof.** Integrate $1/g_i(s)-1/u$ between $S_i(u)$ and $T_i(u)$
and exchange integrals. This gives $D_i'$ by integrating first
from $g_i(s)$ to $H_i(s)$ in $u$. The integrand has the appropriate
sign on each oriented interval. Decompose $1/g_i$ as the sum of
$s^2/p_i$, $z_i$ and the two incoming admittances. Subtract
$B_{ij}(u)$ from each admittance and add it to the other terms.
The latter integrate to $D_i$ by (5) and (6). This proves the split.

For the left neighbor let $I=I_{i,i-1}$. By elimination
$w_{i-1}(b_i-Y_{i,i-1})=\int g_i I\,d\mu$. Also
$$
 \int_* S_i B_{i,i-1}=\int g_i(I+sI')\,d\mu .
$$
Indeed write $S_i I(S_i)$ as the integral of $(sI)'$ from zero
to $S_i$ and exchange integrals. Boundedness of $I$ and
$0\le sI'\le2I$ suffice. Consequently
$$
 \int_* T_i B_{i,i-1}
    =\int H_i I\,d\mu+\int g_i sI'\,d\mu-E_i^- .
$$
The [pressure expression for the actual tail](ray-response.md#a-scalar-test-for-any-stationary-law)
is $\int g_i(I-sI')\,d\mu$. This proves the first equality in (9).

Next $J(T_i,d_i)=p_i J$ by scaling. Use (7), $c_i=t$ and
$\sum_{j\sim i} w_{ij}(b_i-Y_{ij})=t p_i-t z_i$ from $LY=XP$.
They give $F_i^-+F_i^+=D_i+g z_i$, proving the second equality.
Both inequalities follow from the [reflected pressure bound](ray-state.md#the-reflected-inequality-and-the-diagonal-green-function)
$U_i\ge D_i'+g z_i$. Vanishing of $D_i$ requires $T_i=S_i$
almost everywhere, hence equality of the full diagonals at one
site, which [forces the bare line](ray-atoms.md#one-full-diagonal).

Finally add the two terms from (8) at the ends of one edge. The
price contributions sum to $-t w_i$, and the two integrals sum
to $2b w_i-\int\psi(w_i^2 H_i H_j)\,d\mu-C_{ij}(T)$ by (1) and (6).
This gives (10). $\square$

## The exact cost on a pair

The error split has a local form requiring no price equations.
For any two test diagonals $H_i,H_j$ of profiles at the same
individual column masses as the actual ones, use their level
lengths $T_i,T_j$. Take the two-site Green matrix $G_{\rm pair}$
by restriction and form $H_{\rm pair}$ with these test diagonals
and with off-diagonal $-w_{ij}$ in its **inverse**. Write
$I_i^{\rm out}$ for the input through the other edge of $i$
(zero if missing) and $E_i^{\rm out}$ for the corresponding
cost in (9), with the same convention at $j$. Then
$$
 \int \left[\operatorname{Tr} N-2-\log\det N\right]d\mu
     =D_i+D_j+E_i^{\rm out}+E_j^{\rm out}+C_{ij}(T),
 \qquad N=G_{\rm pair}^{-1}H_{\rm pair}.                             \tag{11}
$$
This separates the external inputs from the cost of changing
the order of two internal levels.

For a direct proof, the left side is the difference at the test
and actual diagonals of the functional
$$
 \sum_{k=i,j}\left[J(T_k,d_k)
      +\int (w_{ij}+z_k+I_k^{\rm out})H_k\,d\mu\right]
      -\iint_* K_{w_{ij}}\min(T_i,T_j).
$$
Indeed $w_{ij}(H_{\rm pair})_{ij}=\phi(w_{ij}^2 H_iH_j)$ and
$\det H_{\rm pair}=H_iH_j/(1+\phi(w_{ij}^2H_iH_j))$, and
likewise for the actual pair. In the linear input term, changing
from $g_k$ to $H_k$ gives
$\int_* B_k^{\rm out}(T_k-S_k)+E_k^{\rm out}$ by the definition of
the latter. Split the last integral by the actual allocation,
retaining the error in (6), and use (7) at both endpoints.
This proves (11).

For the bare test in (8), the [two pivot
decompositions](ray-pressure.md#an-exact-identity-in-both-directions)
thus yield, for example,
$E_i^\to=D_i+E_i^-+C_{ij}(T)-E_j^-$, where the arrow denotes
elimination of $i$ first and $j=i+1$.

The argument does not give a sign for $\mathcal L+C_{ij}$ in
isolation. Even positive dissipation in physical units still has
to be compared with the change of column mass across a cut.
