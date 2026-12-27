# A finite criterion for unrestricted rigidity

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

There is a single sequence of finite rational feasibility problems
whose termination by infeasibility is equivalent to whole-line
rigidity, including at $t_*$. There are no unspecified comparison
constants or required mark patterns in these problems. A feasible
window of any one length is inconclusive.

The main points are a uniform resistance bound and **three positive
blocks**. They retain the nonlinear normalization that is missing
from the [complete linear test](ray-completion.md). At fixed masses
and price they are convex in the two Gram variables. The uncertainty
left in the middle of a window has an explicit exponentially decreasing
bound. The tests use the [local isolation theorem](ray-tube.md)
only to select one possible violation at the origin.

## Uniform bounds

Use $t_*\le t\le1.2751590669$, the two-sided assumptions of
[the recovery theorem](ray-rigidity.md#two-sided-profiles) with
**any** constants, and all three price equations. Put
$R_i=\sum_{k<i}1/w_k$. Then
$$
 \frac14\le w_i/p_j\le4\quad(j=i,i+1),\qquad 0\le z_i\le p_i,
 \qquad \frac14\le p_i R_i\le4300 .                                 \tag{1}
$$
The adjacent bounds and $z$ bound follow from
[the shares](ray-cuts.md#a-stronger-local-inequality) and their
reflections. In particular each of $w_i g_i,w_i(1-g_i)$ exceeds
$.229$ times its incident column mass, both shares are between
$.229$ and $.771$, and the contributions to each column sum to
its mass. Also $R_i\ge1/w_{i-1}$.

For the last upper bound put $\delta=1-1.274999/1.275074$.
The [masked polar dilation](ray-jensen-marked.md#tilt-by-the-resistance-of-the-weighted-incidence-path)
has norm at most $1.274999$ and sends the square roots of the
vertex masses to $t$ times themselves. Testing it on those square
roots times a finite potential $f$ gives
$$
 \delta\sum_v m_v f_v^2\le\sum_{uv}a_{uv}(f_u-f_v)^2.
$$
Here $m_v$ ranges over all vertex masses and $a$ denotes the
bond masses in that proof. Copy each column value to its singleton
and minimize at each intervening ordinary row. The two bonds in
series have conductance $w_i g_i(1-g_i)\le w_i/4$. Discarding
noncolumn terms on the left gives
$$
 \delta\sum_i p_i f_i^2\le\tfrac14\sum_i w_i(f_i-f_{i+1})^2 .
$$
Rise from zero at $a<i$ to one at $i$ linearly in the resistance
coordinate, stay at one until $b>i$ and then drop to zero. Let
$b\to\infty$ and $a\to-\infty$. This proves the stronger bound
$$
                 R_i\sum_{j\ge i}p_j\le1/(4\delta)<4300.             \tag{2}
$$
In particular $R_{i+1}\ge(1+1/17200)R_i$.

A faster uniform bound, also useful on finite lists, is
$$
              p_{i+n}/p_i\le300000(.96)^n\quad(n\ge0).              \tag{3}
$$
Compress the same dilation to the tail starting at column $i$,
including the outgoing ordinary row at every column. On that tail
the squared norm of the vector of square roots is at most
$2\sum_{k\ge i}p_k$ by summing the bond masses. The Chebyshev
polynomial of degree $2n$ of the compression divided by $1.274999$
acts at $i+n$ as evaluation at $t/1.274999$, since the first omitted
vertex is at distance $2n+1$. Its operator norm is at most one.
Use (2), $p_iR_i\ge1/4$ and
$\exp(-4\operatorname{arcosh}(1.275074/1.274999))<.96$.
The latter follows by comparing $1.275074/1.274999$ to
$(.96^{1/4}+.96^{-1/4})/2$.

## The blocks

On $I=[a,b]$ take all column and singleton masses and the incident
edge masses, including $w_{a-1},w_b$. Take $0<R_a$ with
$1/R_a\le w_{a-1}$. Write $P$ for the restricted diagonal,
$L_0$ for the internal edge form plus all singleton shunts in $I$,
and $E_j$ for coordinate projections. Put
$$
 L_-=L_0+E_a/R_a,\qquad L_+=L_0+w_{a-1}E_a+w_b E_b.
$$
For a positive matrix $L$ write $X(L)$ for the positive solution
of $X P X=L$ in this finite dimension, $Y(L)=X(L)^{-1}$.
Use subscripts $-,+$ for the two pairs.

Take symmetric unknown matrices $U,V$ on $I$. Require
$$
 \boxed{\quad
 \begin{pmatrix}U&I\\I&V\end{pmatrix}\succeq0,\quad
 \begin{pmatrix}L_+&U\\U&P^{-1}\end{pmatrix}\succeq0,\quad
 \begin{pmatrix}P&V\\V&L_-^{-1}\end{pmatrix}\succeq0 .\quad}       \tag{4}
$$
These imply
$$
            X_-\preceq U\preceq X_+,\qquad
            Y_+\preceq V\preceq Y_- .                               \tag{5}
$$
Indeed $U,V>0$ by the identity cross block. Schur complementation
gives $UPU\preceq L_+$ and $VL_-V\preceq P$. Conjugate and use
monotonicity of the positive square root for the upper bounds,
then $U\succeq V^{-1}$ and $V\succeq U^{-1}$ for the lower ones.

Conversely every actual pair compresses to a feasible pair.
For the middle block discard the exterior terms of $XPX$.
For the last block the energy of any extension of a finite
potential on $I$ which vanishes at the left end of the line
dominates $L_-$ on that potential, by Cauchy–Schwarz along the
left path. Apply this to $Yf$ with $f$ supported in $I$, using
$YLY=P$, exponential decay and grounded exhaustion. The first
block is a compression of the full positive block.

One may also impose the linear equations
$$
              (L_0 V)_{ij}=U_{ij}p_j
                  \qquad (a<i<b,\ j\in I)                          \tag{6}
$$
These use only rows whose neighbors are
retained.

## Exact cost of the two missing ends

Let $R_{j+1}=R_j+1/w_j$ in the window. At $a<i<b$ put
$x=w_{i-1}/p_i$, $y=p_iR_i$. Then
$$
 \begin{aligned}
 (Y_--Y_+)_{ii}&\le\tfrac12\big[p_iR_a\sqrt x+
                               (w_b/p_i)y^{3/2}\big],\\
 (X_+-X_-)_{ii}&\le\tfrac12\big[p_iR_a x^{3/2}+
                               (w_b/p_i)\sqrt y\big].                \tag{7}
 \end{aligned}
$$
Indeed at frequency $s$ compare the two Green diagonals.
The left incoming resistance changes by at most $R_a$, since
adding a shunt in parallel is a contraction and adding an edge
resistance preserves differences. Both incoming resistances at
$i$ are at least $1/w_{i-1}$. Including the frequency shunt at
$i$ therefore reduces the difference to at most
$R_a/(1+s^2/(p_i w_{i-1}))^2$. On the right use conductances.
Their difference is at most $w_b$ since a series connection is
contractive for conductances. The total conductance at $i$ is
at least $1/R_i+s^2/p_i$, so the second cost is at most
$w_b R_i^2/(1+s^2 R_i/p_i)^2$. Add the two bounds and integrate
against $2\,ds/\pi$ for the first line and $2s^2\,ds/(\pi p_i^2)$
for the second. Both elementary integrals after rescaling use
$\int_0^\infty (1+u^2)^{-2}du=\int_0^\infty u^2(1+u^2)^{-2}du=\pi/4$.

In particular (1) and (3) make both costs uniformly exponentially
small in the distance to the nearer end. For off-diagonal entries
use Cauchy–Schwarz on either positive difference. No choice of
eigenbasis at a boundary is needed.

## The finite alternative

For integer $N\ge2$ take $I=[-N,N]$, normalize $p_0=1$, and
impose (1), (3) wherever defined, the recurrence for $R$,
$R_{-N}w_{-N-1}\ge1$, (4), (6), and
$$
 U_{ii}=t,\qquad v_i^*Vv_i=t,\qquad z_i(V_{ii}-t)=0
$$
on all included sites and internal edges. Use
$.763\le q\le.7681$, $1.275074\le t\le1.2751590669$.
Impose the following rational outer bounds for the bare relation
and crossing. Let $B_N$ and $A_N$ be the sums over $0\le j<N$ of
$q^j/(1-q^{2j+1})$ and $(2j+1)q^j/(1-q^{2j+1})$, respectively.
With $u=.769$, put $d_N=u^N/(1-u)^2$ and
$e_N=d_N(2N+1+2u/(1-u))$. Require
$$
 \begin{aligned}
 A_N&\le 2(1+q)/((1-q)^2t^2)\le A_N+e_N,\\
 (1-q)B_N&\le2 .
 \end{aligned}
$$
The first tail bound follows by geometric summation and the second
line converges to the nonnegative bare slack condition. These are
the [bare price series](ray-edge.md#checking-the-spread-lemma).
Finally require at least one central violation
$$
 \left|\frac{p_1}{q}-1\right|\ge.004,\qquad
 \left|\frac{(1+q)^2 w_0^2}{4q p_1}-1\right|\ge.0015,\qquad
 z_0\ge.0007 .                                                       \tag{8}
$$
Use **or** between the tests. They are closed rational conditions,
miss the bare law, and cover every violation of the box in
[the isolation theorem](ray-tube.md#the-translated-problem)
by the elementary logarithm bounds.

**Theorem.** Global rigidity holds if and only if at least one of
these finite systems is infeasible.

A nonbare whole-line solution has
a site outside the isolation box. Translate it to zero. Equations
(1)–(7) and the series bounds supply feasible data at every length.
Conversely take feasible windows with $N\to\infty$. After a diagonal
subsequence all mass data converge on fixed sites, by (1) and
normalization. The limit obeys the comparison and decay hypotheses
by (1), (3), and $R_i=\sum_{k<i}1/w_k$ by the recurrence and the
uniform growth of $R$. The limiting $q,t$ are the bare pair with
$t\ge t_*$ by the series and crossing. Condition (8) persists.

For the Grams, (4) passes to **restrictions** to any fixed smaller
window with its own $L_\pm$. To see this use $UPU\preceq L_+$,
discarding the omitted columns, and $VL_-V\preceq P$, eliminating
the extra left path by the same resistance bound as before,
this time starting with resistance $R_{-N}$. The first block
passes by compression. Thus on fixed windows the Gram variables
are bounded by (5) and also admit diagonal limits. The actual
grounded Grams of the limiting masses and these limiting variables
are in the very same bounds (5) on every fixed window. Sending
its ends to infinity in (7) forces equality entrywise. Hence the
limiting masses give a nonbare solution. This proves the equivalence.

Each individual test is semialgebraic over the rationals. Inverses
can be expressed by matrix multiplication and definiteness by
principal minors. This proves finite certifiability in the affirmative
case. It does not bound the first successful $N$ or establish that
one exists.
