# Two formulas for the Hessian in the individual cuts

Jason Gray and Nick Etz · Research note with AI assistance from OpenAI Codex

A cut here separates a single column from a single row of the
incidence graph. We give the full cut Hessian in two ways. Its
off-diagonal at any two cuts factors through their path in a
matching model. Alternatively the entire matrix is a compression
of a single positive operator involving the **third** power of a
Sylvester inverse. In the latter formula, projecting to symmetric
matrices *before* resistance weighting gives a coercive form.
The difference between the two orders is an explicit commutator.

## The individual cuts of a tree

Let the support of a real matrix $C$ be a finite bipartite forest
with strictly positive masses $p_i,w_u$ on the two classes. On
each bond $e=(i,u)$ take $C_{iu}=c_e\sqrt{p_i w_u}$ with $c_e$
a fixed nonzero real. For log rates $v_i,l_u$ set
$$
       x_e=v_i-l_u,\qquad Z_{iu}=x_e C_{iu}.
$$
Use zero elsewhere in $Z$. All bond lists occur since there is
no cycle. The quadratic form $\mathcal H$ is the negative Hessian
of $2\operatorname{Tr}\sqrt{CC^*}$ **in the masses**, evaluated on
the variations $(p_i v_i,w_u l_u)$. By componentwise homogeneity
it depends only on $x$.

At frequency $s>0$ put $d\mu=2\,ds/\pi$. Give a matching the product
of activities $C_{iu}^2/s^2$ on its bonds. Write $P_e$ for the
occupation probability, $o_e=P_e/(1-P_e)$ for its odds. Delete
$e$ and define $r_{i|e}=p_i M_{i|e}/s$ where $M_{i|e}$ is the
vacancy probability at $i$ in its component. Use $w_u$ for the
other endpoint. Write
$$
 \ell_{i|e}=-s\,\partial_s\log r_{i|e}.
$$
Then $o_e=c_e^2 r_{i|e}r_{u|e}$, and $|\ell_{i|e}|\le1$. Indeed
the recursion at a vertex of mass $p$ is
$$
 r_{i|e}^{-1}=s/p+\sum_{f=ij,\ f\ne e} c_f^2 r_{j|f}.
$$
It follows by conditioning on the incident bonds, and its
logarithmic derivative gives the bound by induction.

**Theorem 1.** Write $\mathcal H=x^*Kx$. For distinct bonds $e,f$
of one tree, let $i,j$ be their two *outer* endpoints, away from
one another. Let $(e,f)$ in a product denote the bonds strictly
between the specified two. Then
$$
 \begin{aligned}
 K_{ef}&=\int P_eP_f\prod_{b\in(e,f)}o_b\ \ell_{i|e}\ell_{j|f}\,d\mu,\\
 K_{ee}&=\int P_e(1-P_e)\ell_{i|e}\ell_{u|e}\,d\mu\\
       &=\int \left[P_e^2+P_e(1-P_e)
                       (1-\ell_{i|e})(1-\ell_{u|e})\right]\,d\mu .
 \end{aligned}                                                       \tag{1}
$$
Different trees give zero. In particular a cut at a leaf has
diagonal $\int P_e^2\,d\mu$.

**Proof.** By the [matching determinant formula](ray-matching.md#matching-coordinates)
the objective integrates the logarithm of the matching partition
function. To vary only $x_e$, scale all masses of the outer
component at $e$, with sign $+1$ for a column endpoint and $-1$
for a row endpoint. For two distinct cuts these components are
disjoint. The mixed derivative in log scales therefore already
equals the mixed derivative on affine mass paths. Integrating
out an outer component multiplies the partition function by an
internal factor, and changes the activity towards the path by a
factor proportional to $r_{i|e}$. Scaling all its masses by
$\exp t$ amounts to substituting $s\exp(-t)$, giving the derivative
$\ell_{i|e}$. Thus before the orientation signs and the Hessian
minus sign, the mixed integrand is the matching covariance
times the two derivatives.

At adjacent bonds the covariance is $-P_eP_f$. Through each
interior bond it factors into the two covariances divided by
the variance there, by conditional independence given a binary
indicator. Its magnitude is exactly the factor before the
derivatives in (1). Its sign alternates with the number of
steps between the bonds, canceling the other three signs.
For the diagonal take the mixed derivative on *opposite*
components of the same cut. They give opposite bond increments.
Only $\log(1+o_e)$ couples them, giving the second line of (1).
Finally $-sP_e'=P_e(1-P_e)(\ell_{i|e}+\ell_{u|e})$ and
$\int -sP_e'\,d\mu=\int P_e\,d\mu$. This gives the last line.
Differentiation is legitimate on compact sets of positive masses
by the finite matching sum, with bounded logarithmic derivatives
at zero frequency and $O(s^{-2})$ at infinity. $\square$

## The symmetric projection

Suppose $C$ has full row rank. Use the column class as the first
index, and set
$$
 A=(CC^*)^{1/2},\qquad Q=A^{-1}C,\qquad
 \mathcal S W=A W+W A,\qquad H=ZQ^*,\qquad W=\operatorname{sym} H.
$$
Write $\operatorname{sym} H=(H+H^*)/2$ and
$\operatorname{skew} H=(H-H^*)/2$. Matrices are real.
Introduce the self-adjoint positive definite operator
$$
 \mathcal G W=4 A(\mathcal S^{-3} W)A,\qquad V=\mathcal G W.
$$
Thus in a basis diagonalizing $A$, the multiplier on the pair
of eigenvalues $a,b$ is $4ab/(a+b)^3$.

**Theorem 2.** With these definitions
$$
   \mathcal H=\langle W,V\rangle,\qquad
   (Kx)_e=C_{iu}(V Q)_{iu},\qquad
   \ker K=\{x:\operatorname{sym}(ZQ^*)=0\}.                          \tag{2}
$$
The inner product is the Frobenius one.

Indeed write $v,l$ also for diagonal matrices. Then
$$
 W=\tfrac12\mathcal S(v-QlQ^*),\quad
 D=A v A-C l C^*,\quad
 V=2\mathcal S^{-2}D.
$$
The first identity uses $H=v A-A QlQ^*$, and the last follows
by substitution. To verify the Hessian set $P=\operatorname{diag}p$,
$X=P^{-1/2}A P^{-1/2}$ and $L=P^{-1/2}CC^*P^{-1/2}$.
Differentiating $XPX=L$ gives
$P^{1/2}\dot X P^{1/2}=-\mathcal S^{-1}D$. The negative mass
Hessian equals $2\operatorname{Tr}P\dot X X^{-1}\dot X$ by
[the mass derivative identity](ray-transport.md#relation-to-the-hessian).
In the eigenbasis its value is
$\sum_{a,b}|D_{ab}|^2/[ab(a+b)]$ with multiplicities, proving the
first equality. Polarize and use the symmetry of $V$ to get the
second. Strict positivity of the scalar multiplier gives the
kernel. The calculation of the quadratic form also holds for
general full row rank $C$ on those bond lists that are vertex
differences. On a forest we used surjectivity for the individual
readout.

## Positivity after changing the order

Let $R$ be a positive diagonal matrix on columns satisfying
$\operatorname{sym}(R A^2)\succeq0$. In particular for a path of
columns with signed difference rows and optional shunts we can
use the resistance to the left, with positive initial resistance
and increments equal to reciprocal edge conductances, provided
the initial ground carries at least unit current at that resistance.
This follows by writing $\operatorname{sym}(RL)$ as the Laplacian
with weights $w_{ij}(R_i+R_j)/2$ plus the row sums, which are
nonnegative. Congruence by $P^{1/2}$ gives the asserted condition.

**Theorem 3.** The correction from weighting the bond at its column
to weighting the symmetric projection is exact and satisfies
$$
 \begin{aligned}
 \sum_{e=(i,u)} R_i x_e(Kx)_e
   -\tfrac12\langle [R,\operatorname{skew}H],V\rangle
 &=\langle R W,V\rangle\\
 &\ge \tfrac34\operatorname{Tr} R V A V.
 \end{aligned}                                                       \tag{3}
$$
Consequently the corrected form has precisely the same kernel
as $K$. The same result holds with $R^{-1}$.

**Proof.** The raw weighted expression is $\langle R H,V\rangle$
by (2). The symmetric part of $R\operatorname{skew}H$ gives the
commutator in (3). The inverse scalar multiplier expands as
$$
 \frac{(a+b)^3}{ab}=\frac{a^2}b+3a+3b+\frac{b^2}a .
$$
Hence
$$
 4 W=A^2 V A^{-1}+3 A V+3 V A+A^{-1} V A^2.                         \tag{4}
$$
All four terms contribute nonnegatively. In detail
$\operatorname{sym}(RA)\succeq0$ since
$$
 A=\int A^2(A^2+s^2 I)^{-1}\,d\mu
$$
and after congruence by $A^2+s^2 I$ the required integrand has
symmetric part $A^2 R A^2+s^2\operatorname{sym}(R A^2)$.
Also $\operatorname{sym}(R A^{-1})\succeq0$ by congruence.
Each term now uses a positive semidefinite symmetric part on the
left and a positive right factor. Keep the third term to obtain
(3). For the reciprocal weight use congruence by $R^{-1}$. $\square$

The change of order matters even on two columns. Take $P=I$,
one difference row and both shunts, all of mass one. Let
$R=\operatorname{diag}(1,2)$, $v=(1,-1)$ and take log rates
$0,\sqrt3,-\sqrt3$ on the difference row and the two shunts.
Since $A$ has eigenvalues $1,\sqrt3$, one gets
$A v A=\sqrt3 v=C l C^*$, so $x\in\ker K$. But multiplying the
bond rates by their column weights takes this vector out of the
kernel. Indeed if $v'=(1,-2)$ and the new difference rate is
zero, both shunt rates must be $\sqrt3 v'_i$. Then
$(A v' A)_{12}=A_{11}A_{12}(1-2)\ne0$. The symmetric part of the
raw weighted form is therefore indefinite, since a positive
semidefinite form would kill this zero vector. This example only
concerns the finite unrestricted form. It satisfies no requirement
of being a two-sided price solution.
