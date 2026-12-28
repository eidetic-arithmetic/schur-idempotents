# The cost of the joint sign with the full covariance

Jason Gray and Nick Etz · Research note with AI assistance from OpenAI Codex

Use the stationary equations and notation of the
[determinant trial](ray-shunt-entropy.md#where-the-cost-occurs) and
[sharp sign cost](ray-exact-payment.md#sharp-cost-for-the-sign-alone).
Write $Z'=Z+\zeta$, $d=RP$, $d^-=d-\zeta$, $G=R^{-1/2}YR^{1/2}$
and $P_1=G-G_0$. In particular $G^*Z'G=d$ and $G_{ii}=t$ on the
positive set. Throughout, $\langle A,B\rangle=\tau A^*B$ in the real
stationary trace. We work at $t_*\le t\le1.2751590669$.

## Why diagonal covariance fails

**Proposition 1.** Even at $t=t_*$, all price equalities, inverse
Grams, diagonal balance and the diagonal of $G^*Z'G=d$ together
do not imply $U_{\rm free}\ge0$ for any of the three determinant
metrics. In particular they cannot suffice for $U_{\rm free}\ge d_+^2$.

Take the bare Grams $X=A,Y=B$ at the crossing, $q=r_*^2$. Use $R_i=e^{2xi}$,
physical edge weights $1/(R_{i+1}-R_i)$ and $d^-=w(x)I$,
$w(x)=\tfrac12\coth x$, for small $x>0$. Write $G_x$ for the
tilt with coefficients $e^{nx}B_n$ and $Z_x$ for the precision
with diagonal $2w(x)$ and first off-diagonal $-1/(2\sinh x)$.
Use constant
$$
 \zeta=\frac{w(x)-\tau Z_x G_xG_x^*}{\tau G_xG_x^*-1},
 \qquad p_i=(w(x)+\zeta)/R_i,\quad z_i=\zeta/R_i .
$$
The denominator is at least $t^2-1$. The numerator is positive
for sufficiently small $x$, as verified below. These are graded
masses for each fixed $x$. All diagonal prices and edge prices
are $t$ since $b=t$. The shares are $1/2$, giving diagonal
balance. The displayed quotient enforces the diagonal covariance
by translation invariance.

Write $\Lambda$ for the unit path Laplacian. As $x\downarrow0$,
$G_x\to B$ in norm by exponential summability and $Z_x/w(x)\to\Lambda$.
Put
$$
 a=\tau\Lambda B^2-1,\qquad b'=\tau\Lambda B V B-t.
$$
Then the numerator divided by $w(x)$ tends to $-a$. Evaluating
the free trial **by its definition**, the inverse error vanishes,
$\tau\log Z_x=\log(w(x)+1/2)$, and
$$
 U_{\rm free}=\tau Z_x G_x W G_x^*-(t+\alpha)w(x)
  +\alpha\omega\log\frac{1+1/(2\omega)}{1+1/(2w(x))}.
$$
Thus $U_{\rm free}/w(x)\to b'+\alpha a<-.00210$ for
$\alpha=.08,.10,.12$.

For the arithmetic let $D_j=t(1-q)q^j/(2(1-q^{2j+1}))$ for
$j\ge0$ and $D_{-1-j}=-D_j$. This is a translated first
difference of $B$ up to sign, by the [bare formulas](ray-diagonal.md#a-single-site-and-the-two-operator-estimates).
Hence $a=\|D\|^2-1$ and $b'=\langle D,VD\rangle-t$.
Run `python3 -B ray-relaxed-check.py`. The [integer intervals](ray-relaxed-check.py)
use the [crossing bounds](lambert.tex#L74-L78), round outwards
in units of $10^{-50}$ and give for the truncation to $[-80,79]$
$$
 -.045224\le a_{80}\le-.045223,\qquad
 .001507\le b'_{80}\le.001508 .
$$
The omitted $\ell^1$ norm is at most
$1.276\cdot .769^{80}/(1-.769^{161})<2\cdot10^{-9}$.
Since $\|D\|_1=2t$ and $\|V\|\le2t$ by diagonal dominance,
each error is less than $3\cdot10^{-8}$.

These examples fail the full covariance. In fact adding the
trace determinant equality to the diagonal covariance already
forces the full equality. For $J=d^{-1/2}G^*Z'Gd^{-1/2}$ this
would give $\tau J=1$ and $\tau\log J=0$, hence $J=I$ by
faithfulness and $L(s)=s-1-\log s$. For a direct contradiction suppose full covariance held
along $x\downarrow0$. Divide by $w(x)$ and pass to the limit.
Multiplication by $A$ gives $(\Lambda+cI)B=(1+c)A$, where
$c=-a/(\tau B^2-1)<.032$ since $B_1=t/2$. Divide the coefficient
of index $n$ by $B_n$ and let $n\to\infty$. The bare formulas
give $B_n\sim t q^n/2$ and $A_n=O(q^{2n})$, so
$c=q+q^{-1}-2>.069$, impossible. This is an obstruction to a relaxation
only.

## A price bound for the entire maximum

Set
$$
 A_1=G-\ell U,\quad a_1=\tau K N_0+2\mathbb E\zeta_i\Gamma_i,
 \qquad C_1=K^{1/2}M K^{1/2}.
$$
Use center $T_0=P_1$ in $d_+^2$. Thus the mixed sign at $P_1+T$ means
$\|K^{1/2}(A_1+T)W^{1/2}\|_2^2\ge a_1$. If $a_1\le0$
the cost is zero. Assume $a_1>0$. Put $S=G^{-1}$.
Use any [linear price test](ray-polar-test.md#a-linear-test-with-all-prices)
$\langle H,S\rangle+\langle J,G\rangle=p$, including both
tilted symmetry tests. Define
$$
 N(H,J)=d^{-1/2}H (Z')^{1/2}+d^{1/2}J^* (Z')^{-1/2}.
$$

**Theorem 2.** For any bounded stationary real array $B_1$ with
$\|B_1\|_2=1$ and $m=\langle B_1,C_1 B_1\rangle>0$, put
$F=K^{1/2}B_1 W^{1/2}$. Then
$$
 \boxed{\displaystyle
 d_+^2\le
 \frac{\big(\sqrt{a_1}+\ell\langle F,U\rangle-p+
                       \tau|N(H,J-F)|\big)_+^2}{m}.}                 \tag{1}
$$
This is an upper bound using masses and bare data alone. It
bounds every parameter in the concave maximum simultaneously,
including the limiting endpoint. The infimum over these arrays
and all finite-band tests equals the sharp cost for a solution.

**Proof.** By the full covariance $O=d^{1/2}S (Z')^{-1/2}$ is
orthogonal, so
$$
 p-\langle F,G\rangle=\langle N(H,J-F),O\rangle
                       \le\tau|N(H,J-F)|.
$$
Force the projection of $K^{1/2}(A_1+T)W^{1/2}$ onto $B_1$
to be at least $\sqrt{a_1}$. The least cost for this half-space
is $(\sqrt{a_1}-\langle F,A_1\rangle)_+^2/m$, by displacement
along $MFU$ whose squared metric norm is $m$. This proves (1).

Conversely every feasible displacement belongs to one such
half-space. Normalize its nonzero output to obtain $B_1$,
which has $m>0$ since $M$ is strictly positive and the output
is orthogonal to the kernel of left multiplication by $K$.
For this fixed $B_1$, the [density theorem](ray-completion.md#completeness-and-the-remaining-scalar)
approximates $N(0,F)$ in trace norm by $N(H,J)$. Hence $p$
tends to $\langle F,G\rangle$ and the trace norm error tends
to zero. Taking infima proves sharpness without requiring
attainment. For density take the law on the ratio list, on
which the actual grounded Grams are determined. Extra randomness
is unnecessary in the spectral construction of the sharp cost.

One may replace $-p+\tau|N(H,J-F)|$ by $-l$ for any other
price bound $l\le\langle F,G\rangle$. In particular $H$ diagonal and
$J$ supported on active diagonal entries give $p=t\tau(H+J)$.
Neither the sharpness assertion nor the choice of those two tests
alone proves that (1) is small enough to pay from the slope gain.

## The signed slope cost

Use $U_V=V^{-1}$ and $D_V=Z_0(G_0V-I)$,
and take $\Phi$ and $S_0(x)=S(x)$ from the
[shunt threshold, scalar reduction](ray-charge.md#scalar-reduction-with-shunts).
Put
$$
 G_c=M(Z+D_V+\Phi)U_V,\quad
 A_-= (d^-)^{-1/2}G^*ZG(d^-)^{-1/2},\qquad
 A_d=d^{-1/2}G^*ZGd^{-1/2}.
$$
Define $\delta_i=1-(A_-)_{ii}$ and $r_i=\zeta_i/d_i^-$.

**Theorem 3.** The entire constant-metric correction to the unmarked
free value has one signed scalar pairing. More precisely,
$$
\begin{aligned}
 U_{\rm free}
 &= U_{\rm bare}+\alpha\omega\,\tau L(A_-)
               -\alpha\mathbb E[(d_i^- -\omega)\delta_i],\\
 U_{\rm bare}
 &:=\tau Z G V G^*-t\mathbb E d_i^-
 \ \ge\ \mathbb E S_0(H_i)+\|G-G_c\|_{Z,V}^2,                         \tag{2}\\
 1>\delta_i
 &=\frac{\sum_j\zeta_j G_{ji}^2-\zeta_i}{d_i^-}
 \ \ge\ (t^2-1)r_i\ge0 .
\end{aligned}
$$
The only possible loss in the first line comes from columns with
$d_i^->\omega$. Furthermore
$$
 \left(\frac{t^2-1}{t^2}\right)^2\tau L((I+C)^{-1})
 \ \le\ \tau L(A_-)\ \le\ \tau L((I+C)^{-1}),\qquad
 \tau L(A_-)\ge\tfrac12\mathbb E\delta_i^2 .                        \tag{3}
$$
The constants are independent of every grading bound.

**Proof.** The determinant identity of the grounded trial and
$G^*Z'G=d$ give
$$
 \tau\log A_- =\mathbb E\log(1+r_i)-\tau\log(I+C)
 =2\tau\log D+\tau\log Z-\tau\log Z_0-\mathbb E\log(d_i^-/\omega)
$$
where $D=A^{1/2}YA^{1/2}$. Indeed $A_d$ is orthogonally conjugate
to $(Z')^{-1/2} Z(Z')^{-1/2}$, which has the trace distribution
of $(I+C)^{-1}$ by cycling products and continuous approximation.
The change from $A_d$ to $A_-$ is diagonal congruence by
$\sqrt{1+r}$. Substitution in the definition of $U_{\rm free}$
leaves $\alpha\{\tau d^-(A_--I)-\omega\tau\log A_-\}$ in
addition to $U_{\rm bare}$. This proves the first line.
Subtract the completed square for $Z+D_V+\Phi$ from the free
value at metric $V$. The remaining trial is exactly the
unshunted part in the shunt threshold proof, bounded below
by $\mathbb E S_0(H_i)$. That calculation only uses the price
equalities, inverse remainder, profile estimates and
$\mathbb E d_i^-=\mathbb E w(H_i)$,
so the actual Grams may have shunts. The last line follows from
the **column** covariance and $G_{ii}=t$ whenever $\zeta_i>0$.

To prove (3), the difference
$\tau L(T)-\mathbb E L(T_{ii})$ is nonnegative by diagonal Jensen
and invariant under positive invertible diagonal congruence, by
additivity of the trace log. Set $u=-\log(1-\delta_i)$ and
$v=-\log((A_d)_{ii})=u+\log(1+r_i)$. Then
$0\le u\le v\le t^2 u/(t^2-1)$.
The function $L(e^{-u})$ increases for $u\ge0$ and
$L(e^{-u})/u^2=\int_0^1(1-s)e^{-su}\,ds$ decreases.
Compare the two diagonal parts and add their common Jensen gap.
Finally $L(1-\delta)\ge\delta^2/2$ for $0\le\delta<1$.

## A comparison in the masses alone

The two costs in (2) can be compared *together* using one
operator inequality. Put
$$
\begin{aligned}
 D_0&=\tau\log(I+C)-\mathbb E\log(1+r_i),\qquad
 T=(Z')^{-1/2}\zeta(Z')^{-1/2},\qquad A_2=d^{1/2}Wd^{1/2},\\
 R_c&=\mathbb E S_0(H_i)+\tau d V+\tau ZG_c V G_c^*
                   +\alpha\omega D_0+\alpha\mathbb E\zeta_i,\\
 B_2&=N(0,ZG_cV)-N(H',J').
\end{aligned}
$$
Here $(H',J',p')$ is any linear price test. On stationary
arrays over the mass-ratio law with the trace inner product take bounded symmetric
multipliers $L_1,L_2$ for which the following operator is strictly
positive with bounded inverse,
$$
 \mathcal D X=L_1 X+X L_2-A_2 X T .
$$
For instance take $L_1=\|T\|A_2+\epsilon I$, $L_2=0$.
Then
$$
 \boxed{\quad
 U_{\rm free}\ge R_c-2p'-\tau(L_1+L_2)
             -\langle B_2,\mathcal D^{-1} B_2\rangle .\quad}           \tag{4}
$$

Indeed the correction in (2) equals
$\alpha\omega D_0-\alpha\tau\zeta GG^*+\alpha\mathbb E\zeta_i$.
Expand the residual square there using $G^*ZG=d-G^*\zeta G$
and $G=(Z')^{-1/2}O^*d^{1/2}$. The resulting lower bound is
$$
 R_c-2p'-2\langle B_2,O\rangle-\tau A_2 O T O^* .
$$
The last two terms equal
$-\tau(L_1+L_2)+\langle O,\mathcal D O\rangle-2\langle B_2,O\rangle$.
Completing the square proves (4).

**Sharpness of this step.** For fixed masses of a solution and
any fixed admissible $L_1,L_2$, taking the supremum over finite-band
price tests recovers the bound in (2) with its actual square and
signed correction. Indeed the only additional loss is
$\|\mathcal D^{-1/2}(B_2-\mathcal D O)\|_2^2$. The linear tests
are dense also in trace $L^2$. To check this stronger topology,
an $L^2$ annihilator gives the homogeneous equations of the
[reconstruction proof](ray-completion.md#reconstruction-from-the-decaying-end)
entrywise by bounded localization. Its two corresponding arrays
$S,G$ have square summable expected row norms. After undoing the
tilt, symmetry gives exponentially decreasing $L^2$ norms along
the diagonals, since $\sqrt{R_i/R_{i+n}}\lesssim\rho^{n/2}$.
The homogeneous current is zero by sending the right endpoint to
infinity in $L^2$, using $w_{i+n}/w_i\lesssim\rho^n$.
The resulting diagonal is shift invariant and vanishes on
components with a positive shunt. At each fixed distance the
homogeneous recurrence (3) there has unique solution in $L^2$
given the preceding two diagonals, since the product of its
coefficients decays uniformly. On the remaining unshunted
components a constant diagonal propagates at every distance,
so decay forces that constant to vanish too. This proves the
density claim.

If the right side of (4) dominates the right side of (1) for
some tests, (10) of the [sharp cost theorem](ray-exact-payment.md#sharp-cost-for-the-sign-alone)
and strict pure positivity exclude positive shunts. For $a_1\le0$
use zero instead of (1). Finding such tests uniformly, or proving
the comparison directly from (2), remains open. Density does not
supply the required inequality.

## Coupling the two price tests

There is a way to use (1) and (4) without estimating their two
errors separately. Keep $B_1,F,m,H,J,p$ of (1) and all data
of (4). Write
$$
 E=N(0,F)-N(H,J),\quad c=\sqrt{a_1}+\ell\langle F,U\rangle-p,
 \qquad O_c=\mathcal D^{-1} B_2,\quad
 e=\langle E,\mathcal D^{-1}E\rangle .
$$
Denote the right side of (4) by $R_4$.

**Theorem 4.** If $e<m$, then
$$
 \boxed{\displaystyle
 U_{\rm free}-d_+^2\ \ge\
 R_4-\frac{(c-\langle E,O_c\rangle)_+^2}{m-e}.}                     \tag{5}
$$
The correction is the sharp one if the only information retained
about the polar factor is the common quadratic error in (4).
At $e=m$ the same lower bound with zero correction holds if
$c\le\langle E,O_c\rangle$. One may always use the better of
(5) and the separate bounds.

**Proof.** For the actual polar factor, the half-space argument
and the square preceding (4) give simultaneously
$$
 d_+^2\le (c-\langle E,O\rangle)_+^2/m,
 \qquad U_{\rm free}\ge R_4+\|\mathcal D^{1/2}(O-O_c)\|_2^2.
$$
Replace the first square by the supremum over $s\ge0$ of
$2s(c-\langle E,O\rangle)-ms^2$. Subtract and minimize over
unrestricted square-integrable arrays in place of $O$. For
fixed $s$ the minimizing array is $O_c-s\mathcal D^{-1}E$.
The remaining minimum is that of
$R_4-2s(c-\langle E,O_c\rangle)+(m-e)s^2$. This proves both
claims. For example, if $\langle E,O_c\rangle\ge c$ there is
no loss at all from imposing the sign in (5), even if the trace
norm error in (1) leaves a positive cost.

### A finite band determines every linear pairing on that band

On a stationary law where every line has a positive shunt almost
surely, take any $k\ge1$. The trace $L^2$ closure of the polar
price tests using symmetry of $G$ through distance $k$, symmetry
of $S$ through distance $k-1$, and the ordinary diagonal, edge
and contact tests contains
$$
      N(H_*,J_*)\qquad
      (\operatorname{band} H_*\le k-1,\quad
       \operatorname{band} J_*\le k).                              \tag{6}
$$
Here band means largest absolute offset. In particular the
coefficients of $H_*,J_*$ need not be price coefficients. This
is a restriction on the offsets of the tests. Their coefficients
can depend on the whole mass list.

Indeed an annihilator obeys $S^*d=Z'G$ and the prescribed
homogeneous relations on the stated bands. The diagonal equation
and the edge tests kill the current by the same right limit
as above. Thus $Y_{ii}$ is constant in $i$ and a shunt sets the
constant to zero. The first off-diagonal of $Y$ vanishes too.
For $2\le n\le k$ one needs symmetry of $X$ only at distance
$n-1$ to propagate the recurrence for $Y$ at distance $n$.
Specifically $XP=LY$ holds at distances through $k-1$, by
undoing the tilt in $S^*d=Z'G$ and using
the symmetry of $X$. The resulting compatibility relation $PLY=YLP$ on
these diagonals uses only the known band of $Y$. The right
limit kills each homogeneous recurrence. Hence $G$ vanishes
through $k$ and $S$ through $k-1$. Orthogonal complementation
gives (6). With uniformly bounded gaps between positive shunts
even closure can be omitted for bounded coefficients. For
$j_i=w_i(Y_{ii}-Y_{i+1,i+1})$ recover the normalized current by
$$
 \frac{j_i}{w_i}=-\sum_{h\ge1}\frac{w_{i+h}}{w_i}
                   \frac{j_{i+h}-j_{i+h-1}}{w_{i+h}} .
$$
The coefficient ratios are stationary and decay geometrically.
Recover the diagonal by a bounded sum up to the next shunt,
and each of the finitely many recurrences by another such series. For arbitrary arrays
one applies these operations to the residuals of the linear
tests. More explicitly, replace each transposed entry by its
prescribed multiple of the forward entry plus its symmetry
residual. The diagonal equations express consecutive differences
of the current in terms of the diagonal and edge residuals
and $z_i$ times the contact residual. At distance $n-1$ the
equation for $PLY-YLP$ acquires the symmetry residuals and
uses only the same coefficients as before. All finite-offset
mass ratios are bounded. Moving the shifts to the other side
of the trace pairing gives bounded test coefficients by absolute
norm convergence. This recovers any prescribed pairing in (6).

In particular for bounded shunt gaps a banded $F$ in (1) allows
$E=0$ with tests on just that band (enlarged to one if necessary).
This applies on the [backward families](ray-pure.md#from-stationary-laws-to-individual-lines)
which suffice to test rigidity. It leaves the choice of direction
and the lower bound on the unmarked side to be made jointly.

### The sign cost as a limit of band tests

For a bounded stationary real finite-band array $J_1$ set
$$
 F_1=\zeta J_1,\quad
 l_1=\langle F_1,G-\ell U\rangle,\quad
 j_0=\tau\zeta J_1 U J_1^*,\quad
 j_1=\tau M F_1 U F_1^* .
$$
On the backward families just described, $l_1$ is an exact
finite-band price pairing minus a known constant by (6). Only
the masses enter $j_0,j_1$, with **no inverse of a shunt mass**.
For $a_1>0$ one has
$$
 \boxed{\displaystyle
 d_+^2=\inf_{J_1:\,j_1>0}
     \frac{(\sqrt{a_1(j_0+j_1)}-l_1)_+^2}{j_1}.}                     \tag{7}
$$
In fact the identity with $l_1$ evaluated directly holds without
the gap restriction.

To see this use $(I+C)^{-1/2}\sqrt\zeta$ instead of $K^{1/2}$
on the output side of the half-space argument. Their squared
norms agree on every vector. Test that output against
$(I+C)^{1/2}\sqrt\zeta J_1 W^{-1/2}$, of squared norm $j_0+j_1$.
The pairing at the center is $l_1$ and the displacement functional
has squared dual norm $j_1$. This gives the indicated upper bound.
These test directions are dense in the space of arrays with
rows supported on the active set, in trace $L^2$. Indeed the
closure of the range of left multiplication by $\sqrt\zeta$
is that space, finite bands are dense before multiplication and
the other factors are bounded isomorphisms there. Normalize
and approximate the direction of any feasible output. The dual
norm at its direction is strictly positive, so the quotient
is continuous there. Taking the infimum proves (7), even in the
nonattained spectral case.

Consequently one need only find a single finite-band array for
which (7) costs less than the unmarked gain in (2) plus its signed
correction and the strict pure and slack gains in (10) of the
sharp cost theorem. The coefficients may still require infinite
sums along the line. The finite band concerns the offsets of
the linear price tests, not a finite observation window.

For [a comparison at each width](ray-signed-transport.md#comparing-both-sides-on-the-same-band)
use the remaining covariance in each row to bound the signed
term and the projection of the unmarked square onto the known band.
