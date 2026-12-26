# Finite response of a grounded end under independent changes of weight

A strict price gap on the tail turns the entire switching problem into
one positive definite **finite** matrix. The entries encode the response
of the infinite spine. Freezing that spine could give a different
matrix. We prove the result for a general grounded core and specialize
it to the lower forks. In particular the two short arms may now be
perturbed independently.

## Statement

Use a connected simple bipartite column graph consisting of a finite
core and one ray. After signs the rows are differences along edges and
at most one singleton at each column. Give each column or row $v$ a
nonnegative bounded multiplier $l_v$, multiplying an entry by the two
incident multipliers. Write $m=(p,w,z)$ for **effective** masses,
meaning the original trace test masses times $l_v^2$. In the unscaled
incidence coordinates set
$$
 P=\operatorname{diag}p,\qquad L=\sum w_{ij}v_{ij}v_{ij}^*+
 \operatorname{diag}z,\quad XPX=L,\qquad
 G=(X_{ii},v_{ij}^*X^{-1}v_{ij},(X^{-1})_{ii}).
$$
Here $X$ is positive and $v_{ij}=\delta_i-\delta_j$.
The cost of a vertex is $l_v^2G_v$. We assume a reference solution:

1. All column and edge masses are positive, and a finite nonempty set
   of singletons has positive mass. The totals are finite. All costs
   are at most $t$, with equality at positive mass. A zero multiplier
   has zero mass.
2. The price belongs to $(t_*,1.2751590669]$. The column and edge
   multipliers on the ray tend to one, and the ratios
   $(p_{i+1}/p_i,w_i/p_i)$ tend to $(q_t,d_t)$ of the
   [geometric solution](lambert.tex). Thus $G$ on ray singletons
   tends to $b^0<t$ by local convergence. Allow singleton multipliers
   at most one sufficiently far out, including zeros.

These conditions give $L\asymp P$ by the grounded path estimate
and $X\asymp I$. The [trace equality](rank-three.tex#L274-L301)
identifies $t$ as the norm by taking original masses $m_v/l_v^2$
on the positive support. Singleton rows may be present everywhere.

**Theorem.** In a sup norm neighborhood of the reference weights
there is a common cut beyond which singleton multipliers can be set
independently to *any* values in $[0,1+\eta]$ for some $\eta>0$.
They have no effect on the norm. They have uniform strict slack in a
common factorization. No symmetry, convergence or summability of the
new spine perturbations is required.

The norm is $C^{1,1}$ locally in the weights. It is selected from
finitely many smooth functions according to which of the finitely many
zero-mass ties become positive. The optimizing effective masses, with
one column fixed to set scale, can be chosen locally Lipschitz in core
masses and bounded log ratios. The second-order change due to allowing
the tied rows, compared with omitting them, is the value of a positive
definite quadratic optimization on an orthant, given below. In
particular a tie is not a first-order kink in the norm.

**Application.** A [verified word](fork-coverage.md) satisfies the
hypotheses for *every* choice of optional strengths in $[0,1]$.
Use the [weighted existence proof](ray-localization.md#stability-for-weighted-forks)
with all prescribed and spine multipliers one, and
[the cutoff](ray-envelope.md). The ratio convergence follows also from
the physical iteration, or from taking translated limits in the box.
The upper bound is strict by comparison with the maximal fork. The
same cut $m_{\rm word}+939$ works for sufficiently small independent
perturbations, including on the short arms. Indeed at the reference
all sites from that cut have $G_v<t$ with a uniform margin by
convergence. For uniformity over the optional weights before the cut,
cover their finite cube by finitely many open neighborhoods, choosing
a smaller common tolerance by compactness. Take a finite minimum again
over any finite collection of records. This application needs the
entrance calculation only at the unperturbed weights.

## Smoothness on the ray

Number the alternating tail vertices (columns and ordinary rows)
starting at a column beyond the last tie. Use as variables the log
ratios of consecutive alternating masses, including the first ratio
to a fixed choice of adjacent core mass, in $\ell^\infty$. Keep all
earlier masses individually, with one column fixed. Singletons of
zero mass enter as ordinary real coordinates only at the finite ties.
We allow these coordinates either sign while solving the equations.
In a small ball the grounded estimate $L\asymp P$ persists, since
the finite signed part can be absorbed using paths to a fixed positive
ground. The tail has common comparison and geometric decay bounds.
The mass map into $\ell^1$ is smooth by summability of exponential
tails times every power of the index.

Here are details that ensure smoothness of the entire price map into
$\ell^\infty$. A single assertion about entrywise smoothness would
not suffice. For each output take an interval of radius $n$ in column
units, including both endpoints of an edge test. Include the whole
core if reached. At artificial ends retain the outgoing edges to
ground. These restrictions have uniform form comparison, by zero
extension. In units of the tested column the entries of the local
mass list are exponentials of sums of $O(n+1)$ bounded coordinates,
with a bounded finite part. Thus on a complex parameter ball of
radius $c/(n+1)$ the relative perturbation of the positive forms
$L$ and $P^{-1}$ is small, uniformly also on the windows containing
the core. For these windows first separate the signed terms at fixed
sites and use the same absorption bound. Scalar normalization by the
tested mass is made before continuing to complex arguments.

The finite outputs are holomorphic and uniformly bounded on those
balls. Indeed in the resolvent integral use
$A=L+s^2P^{-1}$, with real part dominating a constant times the
unperturbed form. Local entries of $A^{-1}$ are $O((1+s^2)^{-1})$ by
diagonal comparison. This handles row prices. For the column use
$1-s^2(A^{-1})_{ii}=(LA^{-1})_{ii}$ in local units, with bounded
incident coefficients. The same statements for edge tests use
comparable adjacent units. Hence derivatives of every fixed order
$k$ have norms $O_k((1+n)^k)$ by Cauchy estimates and polarization.

On a smaller **real** ball the difference of successive window
outputs is $O(\alpha^n)$ for some $\alpha<1$. For the right exterior
the change in load is at most the cut edge mass in local units.
For the left exterior the resistance discrepancy is at most the
sum of reciprocal masses up to the cut, in the same units. Propagation
to the test is nonexpansive by the series laws, with the first
common edge included to bound both compared left inputs away from
zero at the test. A signed perturbation in the fixed core costs only
a uniform factor: the left input after the core is positive, bounded
below at zero by the grounded comparison and increasing in $s^2$
by the variational formula. When a window includes the core the two
left inputs agree. In either case the diagonal or edge response
difference has the additional factor $O((1+s^2)^{-2})$ from the
two resolvents at the test, as in the
[exterior estimates](ray-depth.md#errors-from-changing-the-past).
For a test in the fixed core use the principal matrix on the core
with its right load added and the rank-one resolvent identity.
For a column the factor $s^2$ is harmless. These estimates also
prove convergence to the actual prices.

For clarity, for an order $k\ge1$ the $k$th forward difference
along a real unit direction with step $h$ bounds the directional
derivative of the successive-window difference by
$O_k(h^{-k}\alpha^n+h(1+n)^{k+1})$, by Taylor's formula.
Take $h=\alpha^{n/(2k)}$ for large $n$ and polarize. Thus all
derivative differences are uniformly summable with exponential
tails, proving smoothness. In particular the first derivative has
exponentially small absolute row tails in the ratio coordinates:
the finite outputs only see coordinates in the window, up to a
fixed enlargement. At the reference, translated rows of this
derivative converge in absolute row norm to the whole-line bare
derivative, by first holding the window fixed.

## The only null variation is scaling

Put $E(m)=2\operatorname{Tr}PX$. For two nearby lists, with
primes denoting the second and $Y=X^{-1}$, the exact identity
$$
 m'\cdot G(m)-E(m')
 =\operatorname{Tr}P'(X-X')Y(X-X')\ge0                              \tag{1}
$$
follows by expansion and $L'=X'P'X'$. This also holds at signed
ties. The two inequalities imply $dE=G\cdot dm$. Consequently
$-dm\cdot dG$ is symmetric and nonnegative as a form on coordinate
variations, by differentiating and using the sum of the two deficits.

If the form vanishes on a variation, the two deficits are
$o(\epsilon^2)$ along its straight coordinate path of length
$\epsilon$. For each fixed column this gives
$\|(X'-X)\delta_i\|=o(|\epsilon|)$ by (1) and the uniform inverse
bound. Expanding $X'P'X'$ entrywise yields
$$
                         \dot L=X\dot P X.                            \tag{2}
$$
We spell out why this forces scaling even with a variation on a
zero-mass row. Write $f_i=\dot p_i/p_i$, of at most linear growth.
Use the positive harmonic function $h$ of
[the finite-core argument](ray-rigidity.md#realization-on-a-finite-core),
normalized at a ray entrance $a$ beyond all shunts. The estimates
there use connectivity, a positive ground and decay, independently
of the prices. In particular $Lh=0$, $h_i\asymp 1/p_i$ on the tail
by the series law, and for fixed $k$ as $j$ tends to infinity
$$
 \frac{p_k X_{kj}}{p_a X_{aj}}\to h_k,\qquad
 \left|\frac{p_k X_{kj}}{p_a X_{aj}}\right|\lesssim h_k .
$$
For fixed $i$ the sum $\sum_k |X_{ik}|h_k(1+|k|)$ is finite by
[the off-diagonal estimate (4)](ray-rigidity.md#entries-seen-from-the-far-right),
assigning bounded indices on the core. Divide the distant zero
entries in (2) by $p_a X_{aj}$ and pass to the limit. This gives
$X(fh)=0$, hence $L(fh)=0$. The double sum is absolute since
$\sum_j |X_{kj}|h_j(1+|j|)\lesssim h_k(1+|k|)$ by the same
estimate in both directions. On the finite retained core the
Dirichlet solution given the value at $a$ is unique. Therefore
$fh=f_a h$ there, and the equation at $a$ and the forward recurrence
extend this equality everywhere. Hence $f$ is constant. Off-diagonal
entries of (2) fix every edge variation, then the diagonal fixes
all singleton variations, with the same scale. The fixed column
removes this last direction.

## Inverting the equality equations

Let $A$ be the set of all positive reference masses, $T$ the
finite set of zero-mass ties. Since $t>0$ and $G$ is bounded, equality $l_v^2G_v=t$ bounds the multipliers on both sets away from zero. A zero multiplier is strictly slack.
Set $a_v=l_v^{-2}$ for $v\in A\cup T$. Keep the tie masses
$u=(z_v)_{v\in T}$ as additional parameters and solve
$$
                       G_A=\tau a_A .                                \tag{3}
$$
The unknowns are the mass coordinates on $A$ apart from the fixed
column, and one scalar $\tau$. We prove that their derivative in
(3) is an isomorphism onto the finite core equations and the
bounded tail equations.

Injectivity is immediate from the preceding section. Indeed
$m\cdot dG=0$ by $E=m\cdot G$, so a null variation has
$\dot\tau=0$ since $\sum_A m_v a_v>0$. Hence the quadratic
form vanishes, as the tied masses are fixed.

For surjectivity, on the alternating tail first replace an output
list $b_i$ by
$$
            \frac{\pi}{2m_i}\sum_{j\ge i}m_j b_j .
$$
This fixed transformation is boundedly invertible on $\ell^\infty$
by geometric decay and first differences. By the row convergence
proved above, the tail-to-tail block now differs by a compact operator
from the compression of the whole-line derivative at the geometric
law. Indeed for each fixed number of forward terms in the sum the
rows converge in absolute norm, and the omitted tail is uniformly
geometric. A matrix whose absolute row norms tend to zero is the norm
limit of finite-output matrices.

The limiting block is $-K_{ij}/m_i^\circ$ in consecutive log
ratios, with $m^\circ$ the bare alternating masses and $K$ the
[symmetric cumulative kernel](ray-localization.md#removing-the-weight-on-the-bare-spine).
Its diagonal is bounded away from zero. After division by the diagonal
the absolute off-diagonal matrix has powers with summable row norms
by the strict two-parity spectral radius bound there at weight one.
The same holds after compression, since it only removes paths.
Thus the compressed block has a bounded Neumann inverse. The finite
input and output counts are equal because the unknown price replaces
the fixed column. All cross blocks have finite rank. This proves
Fredholm index zero and hence surjectivity.

The implicit function theorem now gives smooth functions
$m_A(l,u),\tau(l,u)$, keeping the original positive masses positive
by the chosen coordinates. All strict inequalities persist off
$A\cup T$ when the perturbations are small. On the late tail this
uses the uniform sup norm continuity of the singleton prices and
their strict separation even at unit multiplier, so the entire
interval $[0,1+\eta]$ works simultaneously there.

## The finite switching problem

Define the slack in effective units
$$
    s(l,u)=\tau(l,u)a_T-G_T(m(l,u)),\qquad
    M=\partial_u s(l^0,0),\qquad D=\sum_A m_v^0 a_v^0 .
$$
Here the superscript zero denotes reference values. The matrix $M$
is symmetric positive definite. In fact vary only $u$ at the
reference. The identity $m\cdot dG=0$ again gives $\dot\tau=0$.
The pullback of the symmetric negative price derivative form
$-dm\cdot dG$ to the tie directions is then exactly $du^T M\,du$,
strictly positive by (2) and the fixed column.

It remains to solve
$$
          u\ge0,\qquad s(l,u)\ge0,\qquad u\cdot s(l,u)=0.              \tag{4}
$$
For a small fixed $\alpha>0$ the map
$u\mapsto [u-\alpha s(l,u)]_+$ is a uniform contraction on a small
closed Euclidean ball about zero, after restricting the parameters.
Indeed $\|I-\alpha M\|_2<1$ and projection is nonexpansive. The
image of zero tends to zero. This yields a Lipschitz solution.
For any subset of $T$ one may instead solve equality there with
the other masses zero, smoothly by the corresponding principal
minor. At a solution of (4) at least one of these finitely many
smooth branches applies, also when the positive set changes.
The resulting factors and trace test certify the true norm by
the same trace equality as at the reference. Strict slack excludes
positive mass in any optimal test by equality in the Hilbert space
factorization bound.

For a differential along any such branch at a feasible point,
$$
                 d\tau=-\tau\,\frac{m\cdot da}{m\cdot a},             \tag{5}
$$
where only $A\cup T$ enters. This follows by pairing the
differentiated equalities with $m$. All branches selected arbitrarily
close to a point are feasible there by continuity, and agree there
in mass by local uniqueness in (3) and (4). Thus they have the
same differential (5). Taylor expansion of the finite list proves
Fréchet differentiability even at a switch. The formula is locally
Lipschitz in the dual norm by the $\ell^1$ mass estimate. This
proves the asserted regularity.

Finally let $\epsilon=\|l-l^0\|_\infty$ on $A\cup T$, and put
$b=s(l,0)$. For the solution $\widehat u$ of the linearized
complementarity problem with slack $b+M\widehat u$,
$$
 \begin{aligned}
 u&=\widehat u+O(\epsilon^2),\\
 \tau(l,u)-\tau(l,0)
 &=D^{-1}\max_{v\ge0}\{-b\cdot v-\tfrac12 v^T Mv\}
       +O(\epsilon^3).
 \end{aligned}                                                       \tag{6}
$$
The first estimate uses the contraction and Taylor expansion of $s$.
For the second, work at fixed $l$ without enforcing (4) along the
segment from $0$ to $u$. The relation $m\cdot dG=0$ gives
$(m\cdot a)d\tau=u\cdot ds$ there. Integration gives the increase
$u^TMu/(2D)+O(\epsilon^3)$, equal to (6) by complementarity.
When only one row is tied, the leading gain is therefore
$[{-b}]_+^2/(2DM_{11})$. The scalar $\tau(l,0)$ is the exact norm
when the tied rows are omitted, since all other inequalities persist.
This identifies the first cost of a switch without any hypothesis
of strict complementarity at the old optimizer.
