# The signed slope cost from the remaining mass of each covariance row

Jason Gray and Nick Etz · Research note with AI assistance from OpenAI Codex

Use the notation of [the covariance comparison](ray-covariance-payment.md).
On a backward family with bounded gaps between shunts we can
[recover](ray-covariance-payment.md#a-finite-band-determines-every-linear-pairing-on-that-band)
the band $|i-j|\le k$ of $G$ from the linear price equations, for
any $k\ge1$. The first band needs only the current and the contact
and edge conditions. We give an upper bound for the **signed**
loss in (2) there, using the same band. It has zero error for
constant column weight, regardless of how much of the row is
outside the band. The bounds also apply without the gap condition
given the band itself.

## The row budgets

Set
$$
 \pi_{ij}=G_{ij}^2/d_j,\quad b_i=G_{ii},\quad
 r_{ij}=\frac{R_i^2 d_j}{R_j^2 d_i}\quad(i<j),\qquad
 h_i=M'_{ii}-\sum_{|j-i|\le k}\pi_{ij}.
$$
The full covariance gives $Gd^{-1}G^*=M'$. Tilted symmetry gives
$\pi_{ji}=r_{ij}\pi_{ij}$. In particular $h_i$ is exactly the sum
of the unknown entries in row $i$. For $j>i+k$ let
$$
 u_{ij}=\frac1{d_j}\left(
 \frac{M'_{ij}-\sum_{l:\,\max(|l-i|,|l-j|)\le k} G_{il}G_{jl}/d_l}
 {b_j/d_j+b_i R_i/(d_i R_j)}
 \right)^2 .                                                       \tag{1}
$$
Then $0\le\pi_{ij}\le u_{ij}$. In fact the two summands of the
off-diagonal covariance with $l=i,j$ give exactly the denominator
times $G_{ij}$. Every remaining summand is nonnegative by the
[Green representation](ray-rigidity.md#entries-seen-from-the-far-right).
A negative numerator already precludes a solution. For fixed profile
bounds $u_{ij}$ decays uniformly exponentially by $M'_{ij}\le M_{ij}$
and $b_j\ge1/t$. The latter follows from $X_{jj}=t$ and $Y=X^{-1}$.

For any bounded stationary real $f_i$ write
$$
 Q(f)=\mathbb E\sum_j\zeta_i f_j\pi_{ij},\qquad
 Q_k(f)=\mathbb E\sum_{|j-i|\le k}\zeta_i f_j\pi_{ij}.
$$
For example, with $f_i=d_i(1-\omega/d_i^-)$ the slope loss is
$$
 \mathbb E[(d_i^--\omega)\delta_i]
       =Q(f)-\mathbb E\zeta_i(1-\omega/d_i^-).                    \tag{2}
$$
Use bounded stationary real potentials $v_i$ and set
$$
 c_{ij}(v)=\zeta_i f_j-v_i+r_{ij}(\zeta_j f_i-v_j),\qquad
 B_k(f)=Q_k(f)+\inf_v\mathbb E\left[
             v_i h_i+\sum_{j>i+k}u_{ij}(c_{ij}(v))_+\right].
$$

**Theorem 1.** We have
$$
             -B_k(-f)\le Q(f)\le B_k(f).                           \tag{3}
$$
These are the exact extrema given the band, the caps (1), the row
budgets and the ratios $r_{ij}$. The error of either bound is at
most $(\operatorname{ess\,sup} f-\operatorname{ess\,inf} f)
\mathbb E\zeta_i h_i$. In particular the error vanishes if $f$
is constant along each line, even if the constant varies between
lines. The extrema concern a relaxation of the full covariance.

**Proof.** Subtract $v_i$ times the unknown row sum and add $v_i h_i$.
Pair the orientations of every remaining term by stationarity.
The unknown forward entries now have coefficients $c_{ij}(v)$,
giving the displayed upper bound. For exactness allow an independent
stationary scalar field $0\le x_{i,i+n}\le u_{i,i+n}$ at each
$n>k$, generating the reverse entries by the ratios. The product of
these intervals in the weak-star topologies of $L^\infty$ is compact
and convex. The functional with row multipliers just derived is
affine and continuous in the fields by uniform summability, and
affine continuous in $v$ with the norm topology. The compact convex
minimax theorem interchanges supremum in the fields and infimum in
$v$. Taking the infimum first enforces the row budgets almost surely
by localization, since any bounded measurable multiplier at the origin
can be translated. The actual rows show feasibility. Negation gives the
other bound. Row by row, the difference in two tail costs is at most
$\zeta_i h_i$ times the oscillation of $f$ along the line. This proves
the assertions.

One can also impose lower caps. Extend $u$ by reflection with
the ratios and set $u=\pi$ on the band. Subtract
$\sum_{l\ne i,j}\sqrt{u_{il}u_{jl}}$ from $M'_{ij}$, take the
positive part and use this instead of the numerator in (1).
This gives a lower cap by the same off-diagonal equality.
First subtract all these compulsory amounts from the row
budgets and upper caps and include their cost in $Q_k$.

### Eliminate the first omitted distance

A single explicit choice gives an upper bound in (3) without optimization.
For $n=k+1$ set $a_i=\zeta_i f_{i+n}+r_{i,i+n}\zeta_{i+n}f_i$ and
$$
 v_i=\sum_{s\ge0}(-1)^s r_{i,i+sn} a_{i+sn},\qquad r_{ii}=1.
$$
The series converges uniformly by grading. Multiplicativity gives
$v_i+r_{i,i+n}v_{i+n}=a_i$, so $c_{i,i+n}(v)=0$. This is the
unique bounded solution by iteration. At this potential the entire
error of the upper estimate is at most
$\mathbb E\sum_{j>i+n}u_{ij}|c_{ij}(v)|$. For $f=d$ the potentials
can equivalently be calculated as $v_i=\zeta_i d_i+v'_i$, with
right side $(\zeta_i-r_{i,i+n}\zeta_{i+n})(d_{i+n}-d_i)$ for the
recurrence on $v'$. Thus constant parts of the masses cost nothing
in this estimate either.

## Comparing both sides on the same band

Write $P_k$ for orthogonal projection onto the band in trace
$L^2$, and $U_V=V^{-1}$. Use the center $G_c$ in
[the signed identity](ray-covariance-payment.md#the-signed-slope-cost).
On that band define
$$
 b^{(k)}=P_k(G-G_c),\qquad
 \mathcal R_k F=P_k(M F U_V),\qquad
 I_k=\langle b^{(k)},\mathcal R_k^{-1}b^{(k)}\rangle .
$$
The inverse exists by the strict lower bounds for $M,U_V$ on the
fixed family. The least $\|X\|_{Z,V}^2$ with $P_k X=b^{(k)}$ is
$I_k$, attained at $X=M(\mathcal R_k^{-1}b^{(k)})U_V$ by
orthogonality. Equivalently $I_k$ is the supremum over band tests
$F$ of $2\langle F,b^{(k)}\rangle-\langle F,\mathcal R_k F\rangle$.
It increases to the actual square by density.

The entropy and the signed cost should be estimated together.
With $D_0=\tau\log(I+C)-\mathbb E\log(1+\zeta_i/d_i^-)$ one has
$$
 \omega\tau L(A_-)-\mathbb E[(d_i^--\omega)\delta_i]
 =\omega D_0+\mathbb E\zeta_i-Q(d).                                \tag{4}
$$
Indeed $\tau L(A_-)=D_0-\mathbb E\delta_i$. Thus one set of
row potentials for $d$ suffices. The entire contribution of any
constant in $d$ uses only the exact row sum $M'_{ii}$.
The [incoming conductance formula](ray-shunt-drift.md#the-two-rates)
gives $\tau\log(I+C)$ from the masses.

Let $D_k^2$ denote the infimum in
[the sign formula (7)](ray-covariance-payment.md#the-sign-cost-as-a-limit-of-band-tests)
restricted to arrays of band $k$, with zero cost when $a_1\le0$.
On profiles with positive shunts this is finite even at $k=0$
by using the identity matrix as test. It decreases to $d_+^2$.

**Theorem 2.** For any solution with shunts of positive probability
one has, for every $k\ge1$,
$$
 \boxed{\displaystyle
 \mathbb E S_0(H_i)+I_k+
 \alpha\{\omega D_0+\mathbb E\zeta_i-B_k(d)\}
 +(2\ell-1)g\,\mathbb E\zeta_i+\mathcal P
 \ \le\ D_k^2 .}                                                   \tag{5}
$$
This follows by (3), (4), the unmarked lower bound and the
[necessary inequality (10)](ray-exact-payment.md#sharp-cost-for-the-sign-alone).
The left side increases with $k$, since the caps on any remaining
offset can only decrease and fixing more entries restricts the
feasible set. Its limit uses the actual unmarked square and the
exact signed correction, by (3) and $h_i\to0$. The right side has
the sharp limit even at a spectral endpoint. One may use any
single potential, band test for $I_k$ and sign direction to weaken
(5) while keeping the same necessity. For bounded gaps all the
entries of $G$ needed in (5) follow from the prices on the indicated
band. The coefficients can still depend on the entire line.

### A scalar formula at fixed width

Here is a way to evaluate the best right side without selecting
a sign direction. Assume $a_1>0$ and shunts of positive probability.
On the Hilbert space of real trace $L^2$ arrays of band $k$ supported
on the active rows use the inner product
$\langle J,L\rangle_U=\tau J U L^*$. Define a bounded positive
operator $T_k$ and vector $y_k$ there by
$$
 \langle J,T_k J\rangle_U=\tau C J U J^*,\qquad
 \langle J,y_k\rangle_U=\langle J,\sqrt\zeta(G-\ell U)\rangle .
$$
Only the band of $G$ is needed. Write $m_k=\|T_k\|>0$. Then
$$
 D_k^2=\sup_{0\le\lambda<1+1/m_k}
 \lambda\left\{a_1-\left\langle y_k,
       [I+(1-\lambda)T_k]^{-1} y_k\right\rangle_U\right\}.           \tag{6}
$$
The endpoint is included by a limit. In particular taking a few
diagonals is an upper bound on the **entire** original maximum.

**Proof.** In the sign formula let $J=\sqrt\zeta J_1$. These tests
are dense in the stated space by truncating away from zero shunt
and truncating the entries. The three quantities $j_0,j_1,l_1$
become $\|J\|_U^2,\langle J,T_kJ\rangle_U,\langle J,y_k\rangle_U$.
There is no kernel of $T_k$ on this space, since $M$ is strictly
positive and multiplication by $\sqrt\zeta$ is injective there.
The half-space distance formula therefore gives
$$
 D_k^2=\inf_x\left\{\|x\|_U^2:
 \|(I+T_k)^{-1/2}(y_k+T_k^{1/2}x)\|_U^2\ge a_1\right\}.
$$
Indeed take the union over nonzero directions $J$ of
$\langle J,y_k+T_k^{1/2}x\rangle_U\ge
 \sqrt{a_1}\|(I+T_k)^{1/2}J\|_U$ and minimize on each half-space.
The infimum of the resulting continuous quotients over nonzero
directions is unchanged by density.

Put $B=T_k(I+T_k)^{-1}$ and $z=(I+T_k)^{-1/2}y_k$.
Completing the square in
$\|x\|_U^2+\lambda(a_1-\|z+B^{1/2}x\|_U^2)$ gives the expression
in (6) at $x_\lambda=\lambda(I-\lambda B)^{-1} B^{1/2}z$.
Its derivative in $\lambda$ is the constraint deficit there.
If zero is feasible or this deficit vanishes in the interior we
have equality. Otherwise the deficit stays positive. Add to
$x_\lambda$ a multiple of a unit vector from the top $\epsilon$
spectral interval of $B$, oriented to have nonnegative cross
term in the output square. Equality in the constraint costs at
most $a_1/(\|B\|-\epsilon)$ in squared size of the increment,
hence at most $(1-\lambda(\|B\|-\epsilon))a_1/(\|B\|-\epsilon)$
in excess over the dual value. Let $\lambda\uparrow1/\|B\|$
and $\epsilon\downarrow0$. This proves (6).

The comparison still needed is a strict reversal of (5) on
every possible nonbare backward family at some width. Convergence
alone does not prove the reversal.

## Keeping an infinite sign direction with finitely many known diagonals

Truncating the sign direction is optional. For instance use the
entire $J_1=(G_0-\ell U)W$ and the same known band as in (5).
Here is a bound that uses the **same unknown entry** for both the
slope and the direction. Assume $a_1>0$, take a bounded stationary
real $J_1$ with $j_1>0$ in [formula (7)](ray-covariance-payment.md#the-sign-cost-as-a-limit-of-band-tests),
and write
$$
 A=\sqrt{a_1(j_0+j_1)},\quad
 L_k=\langle\zeta J_1,P_kG-\ell U\rangle,\qquad
 e_{ij}=\zeta_i(J_1)_{ij}\sqrt{d_j}
       +\zeta_j(J_1)_{ji}\sqrt{d_i r_{ij}} .
$$
In $c_{ij}(v)$ use $f=\alpha d$. With $R_k$ the left side of
(5) **before** subtracting $\alpha B_k(d)$, a necessary inequality is
$$
\begin{aligned}
 R_k\le{}&\alpha Q_k(d)+\sup_{s\ge0}\left\{
  2s(A-L_k)-s^2j_1\right.\\
 &\quad\left. +\inf_v\mathbb E\left[
 v_i h_i+\sum_{j>i+k}
 \max_{0\le x\le\sqrt{u_{ij}}}
       \{c_{ij}(v)x^2-2s e_{ij}x\}\right]\right\}.                  \tag{7}
\end{aligned}
$$
Indeed $R_k\le\alpha Q(d)+d_+^2$. Bound the sign cost by the
single direction and express its positive-part square as a supremum
over $s$. By positivity,
$l_1=L_k+\mathbb E\sum_{j>i+k}e_{ij}\sqrt{\pi_{ij}}$.
Subtract the row equalities as in (3) and take the displayed
maxima. The sums converge absolutely by exponential decay of the
caps. Only the two endpoints and, for $c_{ij}<0$, the vertex
$s e_{ij}/c_{ij}$ when inside the interval need be tested.
One may restrict to the lower caps as well. For a band direction
$e_{ij}=0$ on the omitted entries and (7) reduces to (5) with
that particular direction. For a general direction the right side
cannot exceed the result of applying the same relaxation separately
to $\alpha Q(d)$ and to $-l_1$, since one may add the two row
multipliers with the appropriate factors.

As $k$ grows the estimate on the right converges to
$\alpha Q(d)+(A-l_1)_+^2/j_1$ for fixed $J_1$ and fixed profile
bounds. In fact using $v=0$ bounds all omitted terms and the
corresponding true tails by $O((1+s)\exp(-c k))$ for some $c>0$.
The negative quadratic restricts every near maximizer to a common
bounded interval. No uniformity in $j_1$ approaching zero is
asserted. This version allows the tail of the bare direction to
enter even the first comparison.

The [polar flow inequalities](ray-polar-flow.md#signed-slope-payment-by-differences-at-the-cuts)
give additional linear constraints on the omitted entries at every
cut. They also give the exact slope pairing by summation of first
differences.
