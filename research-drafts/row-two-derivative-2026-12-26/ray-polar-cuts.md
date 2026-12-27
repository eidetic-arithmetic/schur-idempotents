# Removing all singleton branches from the mass Hessian

Jason Gray and Nick Etz · Research note with AI assistance from OpenAI Codex

One Cholesky factorization puts even a fully marked line on an
alternating path. Varying the factor introduces an extra variable
at every ordinary edge. It pays a **positive local square**. The
remaining subtraction is a positive kernel with strictly positive
entries on the cuts of that path. This gives a comparison with
a tridiagonal Green matrix and local equations for the two
[singularity fields](ray-obstruction.tex#L82-L126).

## Factors and cuts

First use a finite interval $1,\ldots,n$, $n\ge2$, with positive
column masses $p_i$ and positive edge masses $w_i$, and $L$ a
positive definite tridiagonal matrix with off-diagonals $-w_i$.
Use $z=L\mathbf1$, even allowing signed entries. As usual
$P=\operatorname{diag}p$, $XPX=L$, $X>0$, $Y=X^{-1}$.
Factor $L$ starting from the right. The factor has a bond of
squared magnitude $u_0$ at column 1 on a left boundary row.
Each edge row has two bonds $\alpha_i=2i-1,\ \beta_i=2i$ at
$i,j=i+1$ with squared magnitudes
$$
 u_{\alpha_i}=w_i e^{-d_i},\qquad u_{\beta_i}=w_i e^{d_i}.
$$
The two signs on an edge are opposite. The $u$'s incident to
a column sum to its entry of $\operatorname{diag}L$, so these
equations are just backward elimination. With $i(e)$ the column
of bond $e$, set $c_e^2=p_{i(e)}u_e$. The signed bidiagonal
matrix $C$ of the $c_e$ has $CC^\top=P^{1/2}LP^{1/2}$ with
columns of the network indexing rows of $C$.

On this one path use the [matching probabilities and covariances](ray-matching.md#matching-coordinates)
$P_e(s),\Sigma_{ef}(s)$ for activities $c_e^2/s^2$ and put
$$
 m_e=\int P_e(s)\,d\mu,\qquad T=\int\Sigma(s)\,d\mu,\qquad
 d\mu=2\,ds/\pi.
$$
A cut $a$ is the gap between bonds $a$ and $a+1$. Put
$(D x)_a=x_a-x_{a+1}$, and let $J$ insert one variable per edge
at its cut $\alpha_i$, with zero at the other cuts. Define a
symmetric matrix on cuts by its upper triangle,
$$
 G_{ab}=(-1)^{a+b+1}\sum_{e\le a,\ f>b}T_{ef}\qquad (a\le b).
                                                                    \tag{1}
$$
Use $v_i=\dot p_i/p_i$, $l_i=\dot w_i/w_i$, $\delta_i=\dot d_i$,
$\theta_e=\dot u_e/u_e$ and
$$
 x_e=v_{i(e)}-\theta_e,\quad
 \xi=(x,\delta),\quad F=(D,-4J),\quad
 M=\operatorname{diag}\big((m_e/2)_e,(2w_i Y_{ij})_i\big).
$$
These variables are free modulo the common scaling of all masses.
Indeed $\theta_{\alpha_i}=l_i-\delta_i$,
$\theta_{\beta_i}=l_i+\delta_i$, so
$v_j-v_i=x_{\beta_i}-x_{\alpha_i}+2\delta_i$ determines $v$ up
to its initial value.

## The positive kernel and its local upper bound

**Theorem 1.** The negative Hessian of
$2\operatorname{Tr}(P^{1/2}LP^{1/2})^{1/2}$ in the original
masses, evaluated on this variation, is
$$
 \boxed{\displaystyle
       \xi^\top Q\xi=\xi^\top M\xi-(F\xi)^\top G(F\xi) .}             \tag{2}
$$
All entries of $G$ are strictly positive, and in quadratic form order
$$
 0\preceq G\preceq B^{-1},\qquad
 B=F M^{-1}F^\top
 =D\operatorname{diag}(2/m_e)D^\top+
                J\operatorname{diag}(8/(w_iY_{ij}))J^\top .          \tag{3}
$$
In particular the upper comparison is the Green matrix of a
path with killing at alternate cuts and Dirichlet ends. The
comparison concerns the operator order, with no entrywise upper
bound asserted.

**Proof.** Use $E=2\operatorname{Tr}|C|$. Its derivatives in
$\log c_e^2$ are $m_e$ with Hessian $T$. Scaling gives
$T\mathbf1=m/2$. The first derivative in the original variables
is the list of column, edge and singleton prices. In particular
$$
 \sum_{e:\,i(e)=i}m_e=p_i X_{ii},\qquad
 m_{\alpha_i}=u_{\alpha_i}Y_{ii}-w_iY_{ij},\qquad
 m_{\beta_i}=u_{\beta_i}Y_{jj}-w_iY_{ij}.
$$
For example changing $\log u_{\alpha_i}$ alone changes the
diagonal at $i$ at rate $u_{\alpha_i}$ and the off-diagonal at
rate $-w_i/2$.

Vary $p,u$ at constant log rates. Write $y_e=v_{i(e)}+\theta_e$.
The ordinary second derivative along this path is $y^\top T y$.
The gradient paired with the acceleration of the original masses
is
$$
 \sum_e m_e(v_{i(e)}^2+\theta_e^2)+2\sum_i w_iY_{ij}\delta_i^2 .
$$
Indeed the extra term on an edge is $w_iY_{ij}$ times
$\theta_{\alpha_i}^2+\theta_{\beta_i}^2-2l_i^2$.
Subtracting the second derivative gives
$\xi^\top M\xi-y^\top(T-\operatorname{diag}(m/2))y$.
The matrix in parentheses annihilates constants. Writing $y$
as a constant plus left steps of heights $D y$ gives precisely
(1) since $(F\xi)_a=(-1)^{a+1}(D y)_a$.

The nuclear norm is convex in the amplitudes themselves. On
an affine amplitude variation with rate $\dot c_e/c_e=y_e/2$,
the second derivative is
$y^\top(T-\operatorname{diag}(m/2))y$, proving $G\succeq0$.
For the upper bound the trace is jointly concave in the original
masses by minimization of $\operatorname{Tr}(P X+L X^{-1})$
over $X>0$. Thus (2) is nonnegative. At prescribed $g=F\xi$ the
minimum of $\xi^\top M\xi$ is $g^\top B^{-1}g$, proving (3).

To see the strict entry signs use the
[path product rule](ray-matching.md#conditional-probabilities-and-propagation).
At fixed frequency write $o_e=P_e/(1-P_e)$ and form the two lists
$$
 L_e^-=P_e-o_e L_{e-1}^-,\qquad L_e^+=P_e-o_e L_{e+1}^+
$$
from zero initial data outside the two ends. Each lies in
$(0,P_e]$ by $P_e+P_{e+1}<1$. The covariance at $e<f$ is
$(-1)^{e+f}P_eP_f\prod_{e<k<f}o_k$. Thus
$$
 G_{ab}=\int L_a^-
       \Big(\prod_{a<k\le b}o_k\Big)L_{b+1}^+\,d\mu\qquad (a\le b).
                                                                    \tag{4}
$$
This proves the entrywise assertion. $\square$

## The graded line and the strict comparison

Use the [graded bounds](ray-rigidity.md#two-sided-profiles), now
with nonnegative shunts. Take $k$ to be the nonincreasing positive
solution of $Lk=0$ with the
[right static transmissions](ray-escape.md#two-positive-solutions-for-the-column-gram)
$k_{i+1}/k_i=e^{-d_i}$. The factorization above uses exactly these
$d_i$ since the two incident squared entries sum to $L_{ii}$.
Omit the left boundary bond and keep the same indexing for
$i\in\mathbb Z$. All three types of positions (bonds, cuts and
edges) use the weight $p_i$ of their cell. Neighboring choices
are equivalent.

**Theorem 2.** On this line (2) holds for finite support $\xi$
with the physical variation taken zero far to the left and
proportional to the masses far to the right. Uniformly in the
graded bounds, for some $\epsilon>0$,
$$
    Q\succeq\epsilon M,\qquad
    0\preceq G\preceq(1-\epsilon)B^{-1}.                             \tag{5}
$$
Here $B$ acts from the space with squared norm $\sum |a_i|^2/p_i$
to the space with squared norm $\sum p_i |g_i|^2$, and the form
comparison for $G$ uses the latter space. No price constraints
are needed.

**Proof.** We record the estimates for the limits. Use principal
intervals with both exterior edges retained at ground.
The right eliminations converge at fixed sites by the static
series and parallel rules, with $0\le d_i\lesssim1$. The
amplitudes at column $i$ are comparable with $p_i$, including the
left boundary bond. Probabilities at interior bonds converge at
each $s>0$ by the two derivative formulas above with $Y$ replaced
by the resolvent $(L+s^2P^{-1})^{-1}$, obtained by differentiating
the logarithmic determinant. Use $P_e\le\min(1,c_e^2/s^2)$.
Integration gives $m_e\asymp p_{i(e)}$ by using frequencies in
$[A p_{i(e)},2A p_{i(e)}]$ for the lower bound with $A$ a large
fixed constant. Indeed the probability of a neighboring bond
then stays below $1/10$, and conditional on the two neighbors
being absent the occupation has odds $c_e^2/s^2$.
Also $Y_{ij}\asymp1$ on adjacent columns by the Green estimates.

For $e$ to the left of $f$ the covariance in absolute value
is $P_f(1-P_f)$ times the product of the regressions
$P_a/(1-P_{a+1})$ from $a=e$ through $f-1$. Across an edge
row the factor is
$$
 \frac{P_{\alpha_i}}{1-P_{\beta_i}}
       = e^{-d_i}\frac{G^s_{i,j}}{G^s_{j,j}}
       \le \frac{h_i}{h_j},\qquad j=i+1 ,
$$
where $G^s=(L+s^2P^{-1})^{-1}$ and $h$ is the increasing static
solution on the full line. The equality follows by substituting
the bond formulas and $w_i G^s_{ii}G^s_{jj}=G^s_{ij}(1+w_iG^s_{ij})$.
The inequality uses monotonicity of the left load under grounding.
All other regressions are at most one. For bonds or cuts in cells
$i\le j$ this proves
$$
 |T_{ef}|,\ |G_{ab}|\ \lesssim\ p_j(p_j/p_i).                        \tag{6}
$$
Indeed $h_i/h_j\lesssim p_j/p_i$, and summing the tails in (1)
costs a bounded factor by geometric decay. Formula (4) or the
alternating sums in its proof retain strict positivity on the
line. These estimates justify exhaustion and the indicated
bounded operators. The form of $B$ is comparable with
$\sum |a_i|^2/p_i$ since the second term controls alternate cuts
and differences control the rest.

For finite support $\xi$ reconstruct $v,l$ as above. The physical
variation $y=(\dot p,\dot w,\dot z)$ has finite squared norm
$\sum |y_i|^2/p_i$. The finite formula passes to this variation
by (6) and the [physical Hessian bounds](ray-obstruction.tex#L464-L504).
More explicitly one can keep the same $\xi$ in the interior and
use zero cut variables beyond its support. On the left all
variations then vanish, and on the right this just scales the
masses, including the exterior connection, by a common rate.
The finite Hessian forms converge on fixed supports and the
tail error tends to zero by the uniform bound in the indicated
physical norm.

The negative physical Hessian controls $\sum |y_i|^2/p_i$ by
[Gram recovery (10)](ray-rigidity.md#a-uniform-estimate-on-finitely-many-diagonals)
at exponent $1/2$. Indeed its value is
$2\operatorname{Tr}P\dot X Y\dot X$ by differentiating $XPX=L$,
and the finite diagonals of $\dot L-X\dot P X$ in (10) are
controlled by this value as in the
[trace deficit proof](ray-rigidity.md#the-trace-deficit).
This argument also allows signed variations at absent shunts.

To see that this controls $\xi$, write $r_i=e^{-d_i}$ and
$U_i=w_i k_i k_{i+1}\delta_i$. Differentiation of the two
incident entries of $L$ gives
$$
 U_{i-1}-U_i=k_i^2\big(
 \dot z_i-(r_i-1)\dot w_i-(r_{i-1}^{-1}-1)\dot w_{i-1}\big).          \tag{7}
$$
Sum to the right. Since $k$ is nonincreasing,
$\sqrt{p_i}|\delta_i|\lesssim\sum_{j\ge i}
\sqrt{p_j/p_i}\,|y_j|/\sqrt{p_j}$, allowing one neighbor shift
in the bound. Thus $\sum p_i|\delta_i|^2$ is controlled, and
$x$ follows from $v,l,\delta$. This proves the first bound of
(5). Density and the same constrained minimum as in Theorem 1
prove the second. $\square$

## Two local equations for the remaining obstruction

For use on a nonbare minimal family with a uniformly positive
singleton fraction somewhere in every block of fixed length, put
$$
 (N\xi)_i=w_i(1-r_i)x_{\alpha_i}
       +w_{i-1}(1-r_{i-1}^{-1})x_{\beta_{i-1}}
                   -w_i\delta_i+w_{i-1}\delta_{i-1}.
$$
This equals $\dot z_i-v_i z_i$ by differentiation.
Here $k_{i+n}/k_i$ decreases at least geometrically over long
intervals, since $d_{i-1}\ge\log(1+z_i/w_{i-1})$.

**Corollary 3.** For either [necessary field](ray-obstruction.tex#L82-L126)
write $b'_i$ for the physical variation of the inverse diagonal,
and set $g=F\xi,\ a=Gg$. Then
$$
 \begin{aligned}
 M\xi&=F^\top a-N^\top b',\\
 g&=B a-FM^{-1}N^\top b',\\
 N\xi&=N M^{-1}F^\top a-N M^{-1}N^\top b',\\
 z_i b'_i&=0,\qquad b'_i (N\xi)_i\ge0.                              \tag{8}
 \end{aligned}
$$
In particular the only nonlocal operation in these equations is
the **same** kernel $G$ in both cases. All the coefficients of
$F,M,N$ are local once the transmissions and adjacent Green
integrals are known. The last operator $NM^{-1}N^\top$ is
tridiagonal with nonpositive off-diagonals.

**Proof.** Use (7) summed from the right to define $\delta$.
For bounded ratio variations this gives bounded $\delta$ by
subtracting a common rate $v_i$ at the observation site. In the
right side of (7) that rate cancels by the undifferentiated
factorization, and the other rates grow at most linearly with
distance. For bounded absolute variations it gives bounded
$p_i\delta_i$ by the decay of $k_j/k_i$. Thus $\xi$ is bounded
in the first case and $p_i\xi_i$ in the second case. Formula
(6) allows both in every row of (2).

Test (2) by a finite support $\xi'$ with associated physical
variation $y'$, zero far left and proportional to the masses
far right. In the ratio case the pairing with the negative
Hessian equals $-\sum_i b'_i(N\xi')_i$ by the physical price
equations and $z_i b'_i=0$. In the absolute case use the
transpose equation in the obstruction, since $y'$ has compactly
supported ratio variations and its third ratio variation is
$(N\xi')_i/p_i$. This use of the transpose includes the cut
equation. To justify the pairing, truncate $\xi$ and use the
polarized identity of Theorem 2. In the ratio case anchor $v$
at zero, shifting by a common rate if needed, which has zero
price derivative. The reconstructed rates in column units grow
at most linearly, and the test masses decay geometrically on
the right. In the absolute case reconstruct from the left.
The absolute variations stay uniformly bounded since
$\sum_{j<i}1/p_j\lesssim1/p_i$, and the price variation of
$y'$ decays exponentially in both directions by locality in
the ratios. These bounds give convergence on the physical
side and (6) on the cut side. This proves the first equation.
Apply $F$ and $N$ after inversion of $M$ to obtain the other
two. The signs are precisely those of the obstruction.
$\square$

The strict inequality (5) does not by itself settle (8).
A nonzero bounded ratio field need not have finite squared
norm with weights $p_i$. For an absolute field the other end
can fail. A comparison retaining the local terms in (8) after
changing the growth rate remains open.
