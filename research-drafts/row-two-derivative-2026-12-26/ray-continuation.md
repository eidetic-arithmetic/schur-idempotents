# Successive spectral boundaries of the two Grams

Jason Gray and Nick Etz · Research note with AI assistance from OpenAI Codex

The first change of inverse on a graded line subtracts one
rank-one array from $Y$. This operation continues indefinitely,
alternating between $Y$ and $X$. At **every** stage the boundary
is governed by a single bilateral shift. At the weight where
one kernel has a nondecaying upper triangle, taking one adjacent
row difference makes it boundedly invertible. This last fact
also gives a direct mass recovery argument.

## The statement

Use the [static rates and tilt convention](ray-spectrum.md#two-rates-and-two-boundaries)
on any [graded line](ray-rigidity.md#two-sided-profiles), without
prices. Thus $x_i=\log(p_i/p_{i+1})$, $h_0=1$,
$h_{i+1}/h_i=e^{u_i}=1+(J_i+z_i)/w_i$ for the static input $J_i$
from the left. Write
$$
             b_m=u+m x\quad (m\ge0).
$$
The underline and overline denote lower and upper uniform long
interval averages. In particular $\underline x>0$,
$\underline{u-x}\ge0$. Take any bounded real list $v$ with
$\underline v\ge0$. For $d_{i+1}/d_i=e^{v_i}$ write
$A(v)_{ij}=d_j A_{ij}/d_i$, on ordinary $\ell^2(\mathbb Z)$.

**Theorem 1.** Starting with $K_0=Y$, $K_1=X$, define
$K_{m+2}$ by removing the leading upper-triangle term of $K_m$
as in (4) below. Then
$$
 \boxed{\quad K_m(v)\text{ is bounded }
  \quad\Longleftrightarrow\quad
  \underline{b_m-v}>0,\quad
  \underline{v-b_{m-2}}>0\ \text{if }m\ge2 .\quad}                   \tag{1}
$$
Whenever bounded, $K_0(v)$ has inverse $K_1(v)$. For $m\ge1$
in the bounded range,
$$
 \boxed{\quad 0\in\operatorname{spec}K_m(v)
    \quad\Longleftrightarrow\quad
    \underline{b_{m-1}-v}\le0\le\overline{b_{m-1}-v} .\quad}         \tag{2}
$$
On the side $\underline{b_{m-1}-v}>0$ the inverse is
$K_{m-1}(v)$ and on the side $\overline{b_{m-1}-v}<0$
it is $K_{m+1}(v)$. For the mass tilt $v=\beta x$, $\beta\ge0$,
the upper boundary is $\sigma_-+m$, the lower boundary for
$m\ge2$ is $\sigma_++m-2$ and the closed interval in (2)
is $[\sigma_-+m-1,\sigma_++m-1]$, intersected with the open
range in (1). Here $\sigma_\pm$ are the extremal ratios of the
static and mass sums from [the first boundary](ray-spectrum.md#two-rates-and-two-boundaries).
Empty ranges are allowed. The corresponding left-hand statements
use transposes. These are successive **different** kernels.
An unbounded tilt of the original Gram remains unbounded.

## The coefficients are one-sided moments

Write $G=(L+s^2 P^{-1})^{-1}$, $d\mu=2\,ds/\pi$.
Let $\eta_l(s)$ be the transmission from $l+1$ to $l$ looking
left. Put
$$
 F_i(s)=\prod_{l<i}\frac{\eta_l(0)}{\eta_l(s)}
       =\sum_{r\ge0} d_{ir}s^{2r},\qquad
 M_{jr}=\int s^{2r} G_{jj}(s) F_j(s)^{-1}\,d\mu .
$$
For each fixed $r$, uniformly on the graded family,
$$
       d_{i0}=1,\qquad d_{ir}\asymp p_i^{-2r},\qquad
                             M_{jr}\asymp p_j^{2r}.                   \tag{3}
$$
Indeed on a grounded past interval ending at $i-1$ the product
with its finite transmissions is
$\det(I+s^2 P_-^{-1/2} L_-^{-1}P_-^{-1/2})$ by elimination.
The positive matrix inside the perturbation is comparable to
$P_-^{-2}$ by [the path form bounds](ray-rigidity.md#entries-seen-from-the-far-right).
Its trace is $O(p_i^{-2})$. The coefficient of degree $r$ in
$s^2$ is bounded above by the $r$th power of the trace divided
by $r!$, and below by the principal minor on the last $r$
sites, of order $p_i^{-2r}$. The products converge on the
positive axis by convergence of the individual transmissions
and the summable bound $\log(\eta_l(0)/\eta_l(s))\lesssim s^2/p_l^2$,
uniform also on finite intervals. The coefficient bounds give
local uniform convergence of the series by subsequences, with
unique limit by the identity theorem. This proves the expansion
and the assertions for $d$. Use $F_j\ge d_{jr}s^{2r}$ for the
upper moment bound and integrate over $[p_j,2p_j]$ for the lower
one, using $G_{jj}\asymp p_j/(p_j^2+s^2)$.

For $m=2n+l$, $l\in\{0,1\}$, set
$$
 a_i^m=h_i p_i^{-l}d_{in},\qquad
 c_j^m=(-1)^l d_{jn} M_{j,n+l}/p_j^{2l},\qquad
 K_{m+2,ij}=K_{m,ij}-a_i^m c_j^m/a_j^m .                            \tag{4}
$$
The superscripts on $a,c$ are indices. Thus
$a_i^m\asymp h_i p_i^{-m}$, $|c_j^m|\asymp1$.
For $m=0$ the subtracted term is exactly
$h_i\psi_j$ in [the first change of inverse](ray-spectrum.md#the-two-positive-solutions-and-the-change-of-inverse).

For every $i<j$ one has
$$
 \begin{aligned}
 K_{m,ij}
   &=\frac{(-1)^l h_i}{h_j(p_i p_j)^l}
     \int s^{2l}G_{jj}\frac{\sum_{r\ge n} d_{ir}s^{2r}}{F_j}\,d\mu ,\\
 (-1)^l K_{m,ij}&\asymp
                 \frac{h_i}{h_j}(p_j/p_i)^m .                        \tag{5}
 \end{aligned}
$$
The formula follows from $G_{ij}=G_{jj}h_i F_i/(h_j F_j)$
and the two Green formulas, with the successive terms removed.
The first remaining moment gives the lower bound. For the upper
bound the numerator series is at most $C_n(s/p_i)^{2n} F_i$,
by the coefficient bounds for $s\le p_i$ and positivity otherwise.
For $j-i\ge n+l+1$, keep the final $n+l+1$ factors of $F_i/F_j$.
Each is bounded by $C_n/(1+(s/p_j)^2)$ by series connection and
adjacent comparability. Integration proves (5). At the shorter
distances use the original Green bounds and the finite list of
rank-one terms.

For $m\ge2$ on the lower triangle $i>j$, the last removed term
has magnitude comparable to
$(h_i/h_j)(p_j/p_i)^{m-2}$. All preceding terms and the original
entry are exponentially smaller in $i-j$. This gives an upper
bound everywhere and a matching lower bound at all sufficiently
large distances. For $m=0,1$ use the original symmetric estimates.
This proves (1). In detail, uniform exponential decay suffices,
and bounded row square sums force such decay of the corresponding
products. Among lengths from the first valid distance to a fixed
large $N$ some product must be at most $1/2$ at every starting
point. Concatenate such pieces and bound a final piece of length
less than $N$ by a uniform constant.

## A bounded inverse at the exact difference weight

Use $A=\operatorname{diag}(a_i^m)$, $(Sf)_i=f_{i+1}$ and
$\Delta=I-S$. Define, in entries,
$$
             F=A^{-1}K_m A,\qquad G_1=A^{-1}K_{m+1} A .
$$
Here $F$ is a matrix, distinct from the scalar product $F_i(s)$.

**Theorem 2.** The operator $\Delta F$ is boundedly invertible with
exponentially decreasing entries in both directions for it and
its inverse. More precisely
$$
         (\Delta F)^{-1}_{ij}
                =\sum_{k\le j}(G_1)_{ik}
                =-\sum_{k>j}(G_1)_{ik}.                             \tag{6}
$$
In particular $G_1$ has zero row sums and is exactly
$(\Delta F)^{-1}\Delta$.

**Proof of both theorems.** Write $c_j=c_j^m$. For $i<j$ one has
$$
 |F_{ij}-c_j|\lesssim(p_j/p_i)^2,\qquad
 |F_{ji}|\lesssim(p_j/p_i)^2,\qquad
 |(G_1)_{ij}|+|(G_1)_{ji}|\lesssim p_j/p_i .                         \tag{7}
$$
These follow from (4) and (5) at the consecutive indices and
the lower-triangle bounds. For $m=0$ one can also keep the
stronger bounds $(h_i/h_j)^2$ and $(h_i/h_j)^2 p_j/p_i$ on
$F_{ji}$ and $(G_1)_{ji}$ respectively. For $m=1$ the bound
on $F_{ji}$ improves to $(p_j/p_i)^4$.

We prove inductively $K_m K_{m+1}=K_{m+1}K_m=I$ in entries.
For $m=0$ this is the Gram identity. At step $m$ conjugate
the current identities to $F G_1=G_1 F=I$. Both products are
absolutely convergent in entries by (7). For fixed $i$ let
$j\to+\infty$ in $(G_1 F)_{ij}/c_j$ to get $G_1\mathbf1=0$.
For fixed $j$ let $i\to-\infty$ in $(F G_1)_{ij}$ to get
$c^\top G_1=0$. Both limits use dominated convergence by (7).
Consequently replacing $F$ by $F-\mathbf1 c^\top$ preserves
both identities. Undoing the conjugation is exactly the next
step of (4).

Let $Q$ be the array in (6). The two sums coincide by the row
identity. Thus $Q$ has the same two exponential bounds as $G_1$
by summing in the appropriate direction. Also
$\Delta F$ has the bounds on the first two terms of (7),
using cancellation of $c_j$. Directly $Q\Delta=G_1$ and
$Q(\Delta F)=I$ by absolute convergence. On the other side
$(\Delta F)Q\Delta=\Delta$ gives $(\Delta F)Q=I$ since
$\Delta$ has dense range on $\ell^2$. This proves (6).

For (2) apply (6) at index $m$ to analyze $K_{m+1}(v)$.
Write $v'_i=v_i-\log(a_{i+1}^m/a_i^m)$. The further tilts of
$Q,\Delta F$ by $v'$ have exponential decay by (7) and (1)
for $K_{m+1}(v)$. For $m=0$ use the stronger lower-triangle
estimates and $\underline v\ge0$. Thus they remain inverses.
We obtain
$$
             K_{m+1}(v)=Q(v')\,(I-W),\qquad
                      (Wf)_i=e^{v'_i}f_{i+1}.                       \tag{8}
$$
The logarithmic increments subtracted in $v'$ differ from
$b_m$ by a bounded coboundary by (3). The [bilateral shift
proof](ray-spectrum.md#proof-by-a-bilateral-shift) gives the
closed spectral annulus with radii
$\exp\underline{v-b_m}$ and $\exp\overline{v-b_m}$.
Hence (8) gives exactly (2). In either strict range the indicated
neighboring kernel is bounded by (1) and is the inverse by the
two entrywise identities. $\square$

The critical difference in (6) is taken **before** using an
operator norm. In particular $F$ itself has a nondecaying upper
triangle even on the geometric line. No periodicity is used in
the cancellation.
