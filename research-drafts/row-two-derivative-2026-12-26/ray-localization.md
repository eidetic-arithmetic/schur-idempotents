# Localized rigidity and the cost of a late contact

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

The issue is a moving active set. A singleton may be missing, available
at zero mass, or active. At zero mass there need be no equation at all.
We give a stability theorem that does not track this set, even in the
linearization. Its two inputs are isolation of a whole-line solution
and absence of a bounded solution of its *one-sided* linearized
inequalities. A compactness argument then gives exponential localization,
with a cost for contact at an individual site. The constants in this
note are existential. The explicit cutoffs in [the physical
iteration](ray-depth.md) are separate.

## The estimate

Use the [incidence equations](ray-rigidity.md#two-sided-profiles) on
$\mathbb Z$, with $p_i,w_i>0$, $z_i\ge0$, $P=\operatorname{diag}p$,
$L=\sum_i w_i v_i v_i^*+\operatorname{diag}z$ and
$v_i=\delta_i-\delta_{i+1}$. Put
$$
 XPX=L,\qquad Y=X^{-1},\qquad
 (c_i,a_i,b_i)=(X_{ii},v_i^*Yv_i,Y_{ii})
$$
using the positive solution by grounded exhaustion. For a reference
price $t\in[t_*,1.2751590669]$ use the [bare law](lambert.tex),
$q=q_t,\ d=2q/(1+q),\ b^0=t-g$, and
$\sigma=\log(q_{t_*}/q)$. In particular $g\ge1.14\sigma$,
$.763<q<.7681$. Write
$$
 x_i=(D_i,V_i,e_i)=
 \left(\log\frac{p_{i+1}}{q p_i},
       \log\frac{w_i}{d p_i}-\tfrac12D_i,\frac{z_i}{p_i}\right).
$$
Use the closed box $B$ given by $|D|\le.005,\ |V|\le.001,\
0\le e\le.0008$. Distances and vector norms here use the maximum norm.

**Theorem 1.** Fix any uniform comparison and decay constants
$w_i\asymp p_i\asymp p_{i+1},\ 0\le z_i\lesssim p_i,\
p_{i+k}\le M r^k p_i$ for $k\ge0$, $r<1$. For *arbitrary* such
lists put
$$
 \epsilon_i=\max\{|c_i-t|,|a_i-t|,\min(e_i,(t-b_i)_+),
                         \operatorname{dist}(x_i,B)\}.
$$
There are $C<\infty$ and $0<\theta<1$ uniform in the list, price and
site, such that
$$
 \boxed{\quad |x_i|+|b_i-b^0|\ \le\
 C\sup_j\theta^{|j-i|}\epsilon_j .\quad}                         \tag{1}
$$
In particular, any contact $b_i\ge t-\delta$ costs
$g-\delta$ on the right, even if $z_i=0$. The minimum in
$\epsilon$ permits *arbitrarily high* singleton prices at positive
mass and ignores the singleton price entirely at zero mass.

This is an interior estimate on any interval. If the ratios are in
$B$ there and the three price defects are at most $\eta$, at distance
$k$ from the complement the right side is at most $C'(\eta+\theta^k)$.
In particular a contact on a ray with exact spine equations and
$b_i\ge t$ wherever $e_i>0$ is impossible more than
$O(1+\log^+(1/g))$ sites past entry, for $g>0$. At the critical
price the mass and both ratio errors still decay exponentially.
An arbitrary past at the entrance is allowed as described below.

## An abstract principle

Consider centered bounded sequences $x$ in a compact alphabet, with
parameters in a compact space, and a nonnegative, shift-equivariant
defect $\epsilon$ continuous for local convergence. Take a closed
shift-invariant family of pairs of parameters and sequences. Suppose

1. the only lists with zero defect everywhere are centered at zero,
2. for sequences of such pairs with $a_n=|x^{(n)}_0|>0$ tending to
   zero and $|x^{(n)}_j|\le 2a_n\exp(o(1)|j|)$ (the rate independent
   of $j$), the defects cannot be $o(a_n)$ at every fixed site.

Then $|x_i|\le C\sup_j\theta^{|j-i|}\epsilon_j$ for some $C,\theta$
as in (1). Indeed if the assertion fails, center a failure at zero
with rate $\theta=\exp(-1/n)$ and factor $n$. Choose $k$ maximizing
$\theta^{|k|}|x_k|$ and recenter there. The maximum exists by
boundedness and is positive. In the new coordinates
$$
 |x_j|\le a_n e^{|j|/n},\qquad
 \epsilon_j\le (a_n/n)e^{|j|/n},\qquad a_n=|x_0|.
$$
Local compactness and the first hypothesis force $a_n\to0$.
The second hypothesis now gives a contradiction. This argument
also works for any finite number of components and any compact
space of extra labels. It is important to recenter before taking
the tangent. A defect divided by an error at the original observation
site need not give bounded normalized profiles.

## The two tests at the bare law

Local compactness follows by taking limits of the ratios with
$p_0=1$. Continuity of all three prices follows from [the Green
bounds](ray-rigidity.md#entries-seen-from-the-far-right). The first
hypothesis is the [translated neighborhood theorem](ray-tube.md#the-translated-problem)
with one small strengthening. Its estimates give
$f_3=t-b-g\le-g$ at every positive site if we assume just $b\ge t$
there. This is precisely the inequality used to exclude positive
shunts in all four ranges. With zero shunts its final bare comparison
applies unchanged.

Here are the details of passing to the tangent. On lists in $B$ the
prices have derivatives in the ratio coordinates with coefficients
bounded by $C_0\alpha^{|j-i|}$, $\alpha<1$, continuous at each fixed
offset under local convergence. One can use
[the differentiated Green formula](ray-linear.md#the-response-at-the-bare-profile)
with the elementary change from $d_i$ to $V_i$. For clarity, for
$i=0$ each remote site $j$ contributes before the partial sums at most
$$
 C_1\int_0^\infty(1+s^2)(p_j+s^2/p_j)
       \sum_{\ell=j,j+1}|(G(s)v)_\ell|^2\,ds,
 \qquad G=(L+s^2P^{-1})^{-1},
$$
where $v=\delta_0$ or $v_0$, and we take $p_0=1$. For $j\le-3$
the responses are $O(p_j^{-1}\min(1,s^{-4}))$, and for $j\ge3$
they are $O(\min(1,(p_j/s)^4))$ by the last two series factors
and the diagonal bound. Explicitly, towards the right the last
two propagation factors at frequency $s$ are each at most
$\min(1,Cp_j^2/s^2)$ from the frequency shunts. Towards the
left the product is at most $C/p_j$ by the static left
voltage bound, and the first two factors next to the source
gain $O(s^{-4})$ for $s\ge1$ relative to their zero-frequency
values. See [the two product bounds](ray-rigidity.md#entries-seen-from-the-far-right).
Thus the integrals are $O(1/p_j)$ on the
left and $O(p_j^2)$ on the right. The partial sums for $D$ go
toward the nearer infinity on the corresponding side, preserving
exponential decay. Local coefficients follow directly by fixing
$p_0$ and differentiating, so the column response never differentiates
the frequency shunt at zero. These bounds also justify passage from
finite windows. The same estimates hold for the common compact
comparison class with its own constants. Log interpolation in
$p,w$ and linear interpolation in $e$ preserve such bounds.

Consequently for the sequences in the second hypothesis, upon
passing to a subsequence, $x^{(n)}/a_n$ converges locally to a bounded
list $u$ of central norm one. The scaled price differences from
each list's own bare reference converge to its limiting derivative
on $u$, by integrating along the segment in ratio coordinates and
using the exponential majorant. Write $J$ for the derivative of
$(c,-a,-b)$. Then
$$
 (Ju)_1=(Ju)_2=0,\qquad u_3\ge0,\qquad
 (Ju)_{3,i}\le0\quad\text{wherever }u_{3,i}>0 .                  \tag{2}
$$
Indeed at such a site $t-b\le o(a_n)$ and $g\ge0$.
If the limiting price is strictly above $t_*$ then $u_3=0$,
since the limiting bare slack is positive.

**At the crossing.** Take the finite triangular changes $W,S$ of
[the quantitative calculation](ray-depth.md#a-local-form-of-the-three-price-estimates)
and put $v=S^{-1}u$. Write
$P'=(.00055,.000065,.0008)$ and $l=\max_j\|v_j/P'\|_\infty$.
The third component is unchanged. The first two rows of $WJu$ are
zero and the third is unchanged by (2). Apply estimate (3) there
at $\sigma=0$ to $\xi v/l$, divide by $\xi/l$ and let $\xi\downarrow0$.
We obtain
$$
 |v_{1,i}|\le5\cdot10^{-7}l,\qquad
 |v_{2,i}|\le4\cdot10^{-8}l,\qquad
 .228v_{3,i}\le6\cdot10^{-7}l
$$
(the third bound is automatic when that component vanishes).
These contradict the definition of $l>0$. No derivative of a
choice of active set was taken.

## Removing the weight on the bare spine

At a strictly positive gap only the two spine variations remain.
We give the argument for their injectivity because positivity of
a mass-weighted Hessian by itself need not control bounded changes
of ratios on an infinite line.

Number alternating column and edge sites by $i$, with masses
$m_{2k}=q^k,\ m_{2k+1}=dq^k$. Use variations $h_i$ of
$\log(m_i/m_{i-1})$. These are just $V_k+D_k/2$ at $2k+1$ and
$D_k/2-V_k$ at $2k+2$. The cumulative spine prices of
[the continuation calculation](sided-rays.tex#L187-L221) have
derivative $-m_i^{-1}\sum_j K_{ij}h_j$ with symmetric $K$ and
$K_{i+2,j+2}=q K_{ij}$. Indeed the extra term in the derivative
vanishes at the reference, and the identity for each single cut
follows by using the ideal geometric input further left. A terminal
sum of price derivatives is absolutely convergent by the preceding
bounds and geometric decay, also for bounded $h$. In particular (2)
implies $Kh=0$ in these coordinates.

The input needed from the old enclosures is just
$$
 K_{ii}>0,\qquad
 \sum_{j\ne i}|K_{ij}|s^{j-i}\le K_{ii},\qquad s=199/200.          \tag{3}
$$
To see this use the first continuation step at its starting point
with ideal input, $u=0,\ y=0$ in
[the velocity equation](sided-rays.tex#L291-L337).
The normalized input is a mixture with atom $1-q>.23$ at zero
by the series recurrence and spectral exhaustion. Thus the last
two ranges of [the middle cut table](sided-middle.tex#L145-L154)
apply, including the [additional enclosures](sided-middle.tex#L365-L438)
with the [same velocity convention](sided-high.tex#L358-L381).
The calibration has the ideal amplitude by uniqueness. Equivalently
one may approximate the ideal past by finite grounded geometric
pasts and take the limit on fixed rows. Vary the tail velocities
independently over their symmetric intervals of radii
$\delta s^{j-64}$, keeping the others fixed. The width in row $i$
gives (3) first over $64\le j\le N$. Translate any finite set of
indices into this range by an even shift, then exhaust it.
The positive diagonal is the tested denominator at the ideal
input. This argument needs no uniform strict margin in the
off-diagonal bound.

**Weight removal lemma.** For any such symmetric two-periodic-up-to-scale
kernel with (3), the only bounded solution of $Kh=0$ is zero,
provided $0<s<1$, $0<r=\sqrt q<1$ and all finite principal
submatrices are positive definite.

To prove it write $K_{ii}=r^i k_i$ with $k_i>0$ of period two.
Group the nonnegative coefficients $|K_{ij}|/K_{ii}$ for $j\ne i$
by the two parities into a matrix $M(z)$, weighting by $z^{j-i}$.
By symmetry and even translation,
$$
 k_a M_{ab}(z)=k_b M_{ba}(1/(rz)).
$$
Thus $M(s)$ has row sums at most one and $M(1/(rs))$
has spectral radius at most one. The same is true for $M(1)$
by Hölder interpolation, applied to the sums of products along
paths of length $n$ and then taking $n$th roots. In fact the
radius at $1$ is strictly below one. We apply Perron theory only
to this finite matrix of parity sums. Its support is symmetric,
so distinct components give disjoint diagonal blocks.
On each irreducible block
containing an edge, a nonzero coefficient at displacement $j-i$
has a reverse edge at the opposite displacement. If a diagonal
parity entry is nonzero it contains both displacements, so Hölder
is strict there. If there are only cross edges, equality would
require a single displacement from even to odd and its reverse.
This gives disjoint two-site blocks, whose off-diagonal
products after row normalization are strictly below one by positive
definiteness. In the other cases strictness follows by interpolating
positive Perron vectors at the two endpoints and using strictness
in at least one row, or by the scalar geometric mean in the
single-pair case. Isolated parities with zero block have radius
zero. In detail, for an irreducible block take positive right
Perron vectors $u,v$ at $s,z_1=1/(rs)$ and use the componentwise
vector $u^{1-a}v^a$ at $s^{1-a}z_1^a$, $0<a<1$. Hölder on each
row indexed by the individual displacements bounds the image by
the same vector. Equality requires the two sequences of weighted
summands to be proportional. Two different displacements to the
same parity have different ratios $(s/z_1)^{j-i}u_b/v_b$, so one
row is strict unless we are in the single-pair case. Pairing with a
positive left Perron vector gives strict spectral radius. All row
sums converge by Hölder at the indicated endpoints.

Taking the suprema of $|h|$ by parity proves the assertion.

For the spine, positivity on finite supports also follows directly
from [trace curvature](ray-rigidity.md#the-trace-deficit). A finite
variation of log ratios gives a bounded log mass variation $H_i$
which is zero far left and eventually constant on the right. Compare
$m_i$ with $m_i\exp(\lambda H_i)$. Their squared distance in that
result divided by $\lambda^2$ has a positive limit for a nonzero
variation, by adjacent comparability and the summable right tail.
The price pairing divided by $\lambda^2$ tends to
$-\sum_i m_i H_i\dot g_i$ for alternating site prices $g_i$,
by the derivative bounds. Summing by parts in the cumulative
equations identifies this with $(2/\pi)h^TKh$. All constants in
the curvature comparison are uniform on this short path.

This proves the second hypothesis. The abstract principle gives
(1) for $x$ alone. The derivative majorant, integrated between
the bare and actual lists, gives the $b$ estimate by increasing
$\theta$ toward one and summing the resulting geometric series.

## Physical inputs and imperfect equations

At a cut on a physical ray keep the right masses and adjoin a
geometric left half scaled to the first retained column. The result
has common comparison and decay constants when the retained ratios
are in $B$. If the physical input has $p_0/J_0(0)\le C_0$ and
$J_0(s)\ge J_0(0)$, the three prices differ at site $k\ge1$ by
$O(.778^k)$ by [resistance contraction](ray-depth.md#errors-from-changing-the-past).
For a larger initial bound the same proof works, since only the
initial difference changes. The minimum defining the defect is
1-Lipschitz in the singleton price. At earlier sites simply bound
the artificial list's defects by a constant. Thus for $i\ge1$,
with actual price errors $\epsilon_j$ on the retained half,
$$
 |x_i|+|b_i-b^0|\le C\left(\theta^i+
                \sup_{j\ge1}\theta^{|i-j|}\epsilon_j\right) .       \tag{4}
$$
Increase $\theta$ if necessary. This proves the assertion about
entry without requiring a model of the past. Errors tending to
zero give convergence. Arbitrary errors bounded by a sufficiently
small fixed multiple of $g>0$ still give strict slack eventually,
even if the spine ratios never converge. For exclusion of positive
mass under approximate complementarity use $b_i\ge t-o(g)$ on its
support. A small minimum defect alone permits small positive masses.

## One finite observation controls the future

Keep the compact comparison class of Theorem 1. This time set
$$
 D^{\rm err}_i=\max\{|c_i-t|,|a_i-t|,\min(e_i,(t-b_i)_+)\}.
$$
There is no distance-to-box term.

**Theorem 2.** There exist $L<\infty$ and $\delta>0$ such that
if $D^{\rm err}_i\le\delta$ on $[-L,\infty)$ and $e_i\le\delta$
on $[-L,-1]$, then $x_i\in B$ for every $i\ge0$. In particular
$$
 |x_i|+|b_i-b^0|\le C\left(\theta^i+
       \sup_{j\ge0}\theta^{|j-i|}D_j^{\rm err}\right)\qquad(i\ge0).  \tag{5}
$$
The same holds for physical rays with the comparison and decay
bounds throughout the segment and thereafter and a common initial
resistance bound as in (4), allowing a longer initial block.

Thus one observation of the shunts alone, with no restriction on
the oscillation of the backbone, suffices for loss of all later
contacts after a logarithmic transient if $g>0$ and the price
defects vanish. Conversely a nonbare whole-line solution of the
zero-defect equations must have $e_i>\delta$ somewhere in every
block of length $L$ sufficiently far to the left, even at $g=0$.

We prove two facts about exact solutions (zero $D^{\rm err}$).

### An unshunted line is geometric

Good cuts with static incoming conductance $J_i(0)\ge c w_{i-1}$
occur arbitrarily far left, using $c=.18$ for $\sqrt q\ge.876$
and $.193$ otherwise. Indeed let $V$ be the edge-by-column
difference matrix and $U=\operatorname{diag}(\sqrt w)VY P^{-1/2}$.
This is an isometry by $YLY=P$, first on finitely supported vectors.
The symmetric dilation of $V\circ U$ has norm at most $4/\pi$,
the bare path bound, and sends the alternating list of square
roots of masses to $t$ times itself entrywise by $LY=XP$ and
the edge prices. No global summability of this list is needed.
The [finite-interval Chebyshev argument](sided-middle.tex#L164-L191)
on $2k$ columns from $j$ with intervening edges, using degree
$2k-1$ at the middle edge, gives
$$
 w_{j+k-1}\le C w_{j-1}
 \operatorname{sech}^2((2k-1)\operatorname{arcosh}(t\pi/4)).
$$
If there are no good cuts from $j+1$ through $j+k$, the series
recursion gives $w_{j+k-1}\ge J_{j+k}(0)\ge(1-c)^kJ_j(0)$
with $J_j(0)\asymp w_{j-1}$. The strict decay comparison in
the same cut table contradicts this for large $k$.

At each good cut take the [bare continuation](sided-middle.tex#L195-L251)
with identical past. Its input has the required mixture form by
grounded exhaustion. The enclosures include the endpoints of these
parameter ranges, using just the spine conclusion at $t=t_*$.
Both lists have finite total mass to the right, so the
[finite-distance price pairing](ray-rigidity.md#the-trace-deficit)
vanishes. Indeed the masses on the left coincide and spine prices on
the right agree. Thus the continuation equals the actual tail.
Its uniform geometric asymptotics as the cut tends to $-\infty$
give $x=0$ everywhere.

### No departure from a bare past

Suppose $x_i\to0$ as $i\to-\infty$. We show that the whole
line is bare. We need to cross the square-root mass weight
before applying trace curvature.

If $g>0$ then far left the shunts vanish by continuity. Translate
so this holds for $i\le0$. For either value of the gap,
set $x$ to zero for $i>0$, retaining all its coordinates for $i\le0$.
We can make the modified global sup norm as small as desired.
The spine price errors of this modified profile at $i\le-2$ are
$O(.78^{-i})$. Indeed in units $p_i=1$ the incoming conductance
from the right at zero changes by at most a constant times $p_0$.
Series maps have derivative at most one. The two local resolvent
factors give $O((1+s^2)^{-2})$, integrable even with the extra
$s^2$ for the column, as in the
[right exterior estimate](ray-linear.md#why-a-solution-cannot-leave-to-the-right).
This bounds the positive part of $t-b$ on the positive support as
well. The errors at the remaining sites are bounded.

Use weights $m_i'=\min(R,\beta^{-i})$, $R\ge1$ and $\beta=1.15$,
in **column** units. If $g>0$ the linear spine map has a bounded
left inverse in this weighted supremum norm, independently of $R$.
Indeed the strict interpolation argument after (3) gives spectral
radius less than one for $M(z)$ at every interior point of
$(s,1/(rs))$. We need $1$ and $\sqrt\beta<1.073$, both interior
since $1/(rs)>1.14$. Two alternating steps give one column.
The off-diagonal iteration of the row-normalized system therefore
has a Neumann inverse with absolute row sums bounded at both
weights by the sums of powers of the two parity matrices. The
kernels are identical, so the clipped weight works by
$m_i'/m_j'\le\max(1,\beta^{j-i})$ in column units. Changing to
alternating indices costs only a bounded parity factor. Forming
the cumulative right side sums forward with mass ratios $m_j/m_i$
in alternating units, summable also after multiplication by
$\beta^{(j-i)/2}$ since $r\sqrt\beta<1$. The local change between
$h$ and the log variables is invertible with a bounded shift.

At $g=0$ use the [inverse convolution](ray-linear.md#the-response-at-the-bare-profile)
in its coordinates $(D,d_i-d,e)$, $d_i=w_i/p_i$. Write $f=t-b$.
The third row of the inverse equation reads $e=h*f+u$ with
$h_0>5$, $\sum_{k\ne0}\max(1,\beta^k)|h_k|<4$.
Here $u$ is bounded in weighted norm by a constant times the
spine errors plus the nonlinear remainder. If $f_i<0$ use
$e_i\ge0$. If $f_i\ge0$ and $e_i=0$ use the equality with zero
left side. Otherwise use the prescribed positive part error. Hence
$$
 (h_0-4)\|f\|_{m'}\le\|u\|_{m'}+
           h_0\|\mathbf1_{e>0} f_+\|_{m'}.
$$
Applying the full inverse bounds the entire displacement by a
constant times the same errors and remainder. No upper bound on
$b_i$ at a positive shunt is needed.

In both cases the remainder has norm at most
$o(1)\|x\|_{m'}$ as the unweighted size tends to zero. Indeed
in a small ball $.758<p_{i+1}/p_i<.778$, so even the slower
derivative majorant $.778^{|j-i|}$ is summable after the weight
change. Continuity at each finite set of shifts and integration of
the derivative give the claim. Absorb this term. The exterior
errors have bounded weighted norms independent of $R$, so letting
$R\to\infty$ gives $x_i=O(\beta^i)$ at the left end.

Scale the bare masses to match asymptotically there by summing
the log errors. The squared mass distance of
[Corollary 3](ray-rigidity.md#the-trace-deficit) is finite since
$q\beta^2>1$ and the right tails are summable. The pairing against
bare is nonpositive, with terms $z_i(b^0-b_i)\le0$ at positive
shunts and zero on the spine. Thus all masses agree.
If $x_i$ is merely in $B$ on a left half-line, every backward
limit is bare by Theorem 1, so the same proof applies.

### From a block to a half-line

If the assertion fails take $L\to\infty$ and $\delta\to0$.
Centered at any sites tending away from both ends of the observed
block, a limit is an unshunted exact line, hence bare. Thus on
its middle third the displacements tend uniformly to zero.
Take the first exit from $B$ after this third. A limit centered
at that exit is exact and in $B$ at every strictly negative site.
By no departure it is bare, impossible since at least one absolute
coordinate at the exit is bounded below by the corresponding
positive radius. This also proves the physical version, since
after adjoining a geometric past the additional price errors
decay exponentially with distance from the initial cut. Equation
(5) follows from (1) or (4). If such blocks occurred arbitrarily
far left then every site would be in $B$, proving the converse.


## Stability for weighted forks

A useful distinction is between the finite choice of an entrance
and the dynamics after it. Even an infinite number of independent
continuous perturbations is allowed in the latter. Here is one
application to Schur multiplication.

**Theorem 3.** Fix a word passing the [simultaneous continuation
test](fork-coverage.md) inside a lower cylinder and let $m$ be its
length. Take the fork with this prefix. In the underlying signed
incidence matrix multiply each row and column by a nonnegative real
number, with equal multipliers on the two short tips and on the
two short arm rows respectively. There is $\eta>0$ such that

* the column multipliers and the multipliers of edges and prescribed
  singleton rows can be chosen arbitrarily in $[1-\eta,1+\eta]$,
* each singleton row after $m$ can have **any** multiplier in
  $[0,1+\eta]$, independently, zero meaning absent.

There is a common $N$ such that changing **all** singleton
multipliers from $N$ on leaves the norm unchanged. In a common
optimal factorization all those rows have uniform strict slack.
Every maximizing probability puts zero mass there. The constants
can be taken common to any finite collection of verified words.
With unit spine, column and prescribed multipliers and arbitrary
optional multipliers in $[0,1]$, one can take $N=1570$ directly
or [$N=m+939$ with moving cuts](ray-envelope.md).
The statement concerns memory of the singleton choices. The
infinite sequence of edge and column multipliers still matters.

**Proof.** Denote the multipliers of columns and rows by $s_i$
and $l_v$. Use the same variables $p_i,w_v,z_i$ as in the box,
now for the masses *after* multiplication by $s_i^2,l_v^2$,
respectively. Set the corresponding original row mass to zero at
a zero multiplier. In the column, edge and prescribed singleton
equations replace $t$ respectively by
$t/s_i^2,t/l_v^2,t/l_v^2$. In the optional update at a positive
multiplier replace the residual $b_i-t$ by $b_i-t/l_v^2$.
At zero take the unavailable branch of the
[reverse projection](fork-continuation.md#coupling-consecutive-upper-bounds).

All equality tests are stable for small $\eta$. Indeed the box is
unchanged, its price coordinate stays positive and bounded, the
linear maps have bounded absolute row sums and the successful
inclusion tests have uniform strict margins, including on the
repeated rows. The equality perturbations cost $O(\eta)$ in sup
norm. In an optional row the additional direct change
$t(1-l_v^{-2})$ is bounded **above** by $O(\eta)$ even when
$l_v$ approaches zero. Other changes in that row come only from
the equality equations. This uses the identity optional block of
$W$ and is why no positive lower bound on the optional multipliers
is necessary. In particular, the same upper-face tests work.
Continuity for each fixed set of multipliers is enough for the
product fixed point argument.

To check the discount, the equality factors already give an upper
bound $t$ on the scaled fork with no optional rows. Removing the
diagonal scalings costs at most $(1-\eta)^{-2}$ in norm. Hence
$$
 t\ge (1-\eta)^2 t_{\rm low},\qquad
 t_{\rm low}=1.27507412558577642586>t_* .
$$
Use the [rational separation](rank-three.tex#L217-L227).
Decrease $\eta$ so this exceeds both $t_*$ and the stored
discount floor $t_0$. The discount vanishes, so all optional
conditions hold. At positive effective shunt mass we have
$b_i=t/l_v^2$. The original row masses are summable even without
a lower bound on $l_v$, since $z_i/l_v^2=z_i b_i/t$ there and
$Y$ is bounded. The identities $\operatorname{Tr}PX=\operatorname{Tr}LY$
and $\operatorname{Tr}\sqrt{P^{1/2}LP^{1/2}}=\operatorname{Tr}PX$
now give equality of the original totals and the matching trace
lower bound, as in the [price lemma](rank-three.tex#L274-L301).
This identifies the true norm. It is at most $(1+\eta)^2 M$
by the comparison with every ray column from 12 marked, using
$M<1.2751590669$. Decrease $\eta$ again to stay in the price
interval of Theorem 1.

The geometric band tests used only the box and the tested price
radius. They therefore still place the tail in $B$ from $m+48$
with normalized input resistance at most 12. The price defects
there are $O(\eta)$, because on positive shunts
$b_i\ge t/(1+\eta)^2$. The preceding strict lower bound on $t$
gives a fixed positive minimum of $g$ for all sufficiently small
$\eta$. Apply (4), first shrinking $\eta$ and then choosing $N$
large. This gives $(1+\eta)^2 b_i<t$ with a common positive
margin at all $i\ge N$. Thus all allowed future rows fit the same
columns with slack, and their removal preserves the trace lower
bound. Equality in the Hilbert--Schmidt product inequality
precludes positive test mass there for any optimizer.

Finally if only the optional multipliers vary in $[0,1]$, positive
shunts satisfy $b_i\ge t$ exactly. The [physical iteration](ray-depth.md#iteration-on-the-physical-ray)
uses only this implication when bounding the shunts from above.
The preceding larger-gap step also gives strict slack directly.
Thus the same nine iterations give the stated explicit $N$.
In this restricted case the same observation applies to the
[weighted improvement](ray-fade.md#returning-to-the-actual-ray),
giving $N=1336$ with its additional estimate. Retaining the
input bound at each earlier cut gives the further improvement in
[the moving-cut proof](ray-envelope.md), which assumes only the
one-sided inequality just established. $\square$

The reduction to finitely many records is used only for admission
of the unweighted masks and its open stability here. Neither
(1) nor (5) assumes a fork, a periodic pattern, a stationary law
or convergence of the actual ratios. These results leave a distinct
question about the abstract price equations. They do not exclude
a whole-line solution with large shunts in every block and no
realization by one of these entrances.
