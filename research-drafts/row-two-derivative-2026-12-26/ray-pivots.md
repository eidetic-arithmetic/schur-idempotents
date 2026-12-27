# A supporting functional for the entire future at a cut

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use the [two-sided profile bounds and Grams](ray-rigidity.md#two-sided-profiles).
In particular $X P X=L$, $Y=X^{-1}$, the matrices $X,Y$ are bounded
and bounded below, and for $i<j$ we have
$$
 |X_{ij}|\lesssim(p_j/p_i)^2,\qquad |Y_{ij}|\lesssim p_j/p_i .
$$
This note requires no smallness or convergence of successive ratios.
The first two sections need no price equations either.

Break the line into the two halves $D=(-\infty,i]$, $R=[i+1,\infty)$.
Subscripts on matrices denote principal blocks or the indicated
rectangular blocks. Use $e_D,e$ for the two unit endpoint vectors and
$w=w_i$ for the mass of the cut edge. For either half $H$ define
$$
 S_H^2=I-Y_H^{-1/2}X_H^{-1}Y_H^{-1/2},\qquad f_H=Y_H^{1/2}e_H,
 \qquad
 r_H(a)=e_H^*(X_H-a Y_H^{-1})^{-1} e_H,\qquad 0\le a<1 ,
$$
where $e_R=e$. Write $b_H=\|f_H\|^2$. By block inversion,
$$
 U=Y_D^{-1/2}Y_{DR} Y_R^{-1/2},\qquad
 UU^*=S_D^2,\qquad U^*U=S_R^2.
$$
Thus $S_H^2$ is positive trace class with norm below one, using the
entry estimates and lower form bounds. Furthermore
$$
 r_H(a)=f_H^*\frac{I-S_H^2}{I-a(I-S_H^2)} f_H.
$$

## A scalar function from the future masses

Define on $R$
$$
 B=X_R P_R X_R,\qquad N=L_R-B=X_{RD}P_D X_{DR}\succeq0,
 \qquad
 G(x)=\frac1w\min_{e^*v=1} v^*(N+xB)v,\qquad 0<x\le1.                    \tag{1}
$$
Minimize on $\ell^2(P_R)$. Both $B$ and $L_R$ are comparable to $P_R$
as forms. For $B$ this follows because $X_R$ and its inverse are bounded
on $\ell^2(P_R)$. Indeed $0\le (X_R^{-1})_{jk}\le(Y_R)_{jk}$ entrywise,
by the inverse series for a positive matrix with nonpositive
off-diagonals, applied also to its principal submatrix.
After conjugation by $P_R^{1/2}$ the entry bounds for both operators
are summable by the geometric mass estimate. For $L_R$ we may now
use $B\preceq L_R\lesssim P_R$. This proves existence and uniqueness
of the minimizer $v_x$. Also
$$
 G(1)\ge1,\qquad
 G(1)=1\quad\Longleftrightarrow\quad z_j=0\quad(j\in R).
$$
Indeed the grounded cut edge already contributes $w$ to the form.
Equality requires the constant vector one, which belongs to $\ell^2(P_R)$.

There is a positive finite measure $\nu$ on $[0,1)$ with
$$
 G(1)-G(x)=\int\frac{1-x}{1-a(1-x)}\,d\nu(a),\qquad
 \int\frac{d\nu(a)}{1-a}\le G(1).                                          \tag{2}
$$
For the proof give $\ell^2(P_R)$ the $L_R$ inner product and
represent $B$ by a bounded operator $T$ with $cI\preceq T\preceq I$
for some $c>0$. Split off the unit vector parallel to the Riesz
representative of $v\mapsto e^*v$. Write the blocks of $T$ as
$d,u^*,u,A$, with $d$ scalar. Schur complementation with $y=1-x$ gives
$$
 G(x)/G(1)=1-y d-y^2 u^*(I-y A)^{-1}u.
$$
Hence $\nu/G(1)$ has an atom $d-u^*A^{-1}u$ at zero, together with the
spectral measure of $A^{-1/2}u$ for $A$. Positivity of $G(x)$ and
monotone convergence give the bound in (2), ruling out an atom at one.

## Two exact frame identities

Set
$$
 h(a)=(X_R-aY_R^{-1})^{-1}e,\qquad k(a)=Y_R^{-1}h(a).
$$
Then
$$
 \boxed{\quad
 \frac{P_R}w=\int h h^*\,d\nu,\qquad
 \frac{L_R}w-G(1)ee^*=\int a\,k k^*\,d\nu.\quad}                          \tag{3}
$$
Both integrals converge in trace norm.

### Injectivity across the cut

We first show $X_{DR}$ is injective. Put
$$
 K=P_D^{1/2} X_{DR},\qquad
 A=P_D^{1/2}X_D P_D^{1/2},\qquad T=P_R X_R.
$$
Here $K$ and $P_D^{1/2}K$ are Hilbert-Schmidt by the entry estimates.
Take $A$ as a form on the domain of $P_D^{1/2}$.
It has a positive lower bound and compact inverse since
$P_D^{-1/2}$ is compact. The cross equation in $XPX=L$ is
$$
                 A K + K T=-w\sqrt{p_i}\,e_D e^* .                       \tag{4}
$$
Testing first against finite vectors and using the form core justifies
this as an operator identity, including the range inclusion for $K$.
The bounded operator $T$ is similar to a nonnegative self-adjoint
operator via $X_R^{1/2}$.

The vector $e_D$ has nonzero projections on infinitely many eigenspaces
of $A$. If it had finite spectral support, their sum $V$ would be finite
dimensional and would contain the range of $K$ by (4), since
$\lambda+T$ is invertible at every eigenvalue $\lambda$ of $A$.
On finite vectors in $V$ the tridiagonal matrix
$P_D^{1/2} L_D P_D^{1/2}$ agrees with $A^2+K P_R K^*$,
by testing against the individual coordinate vectors.
It would map such vectors into $V$. Its successive powers on $e_D$
span all finite vectors by the nonzero adjacent entries, a contradiction.

Now $Kf=0$ implies $e^*(\lambda+T)^{-1}f=0$ at infinitely many
$\lambda\to\infty$ by (4). Analyticity in $1/\lambda$ near zero yields
$e^* T^m f=0$ for every $m\ge0$. Equation (4) then also gives
$K T^m f=0$ for all $m$. Consequently
$e^*(P_R L_R)^m f=0$ since $P_R L_R=T^2+P_R K^*K$.
Tridiagonality and the nonzero adjacent entries force $f=0$.

### The common singular basis

Write $C=Y_D^{-1/2}Y_{DR}$ and
$\Lambda=C X_R C^*=S_D^2(I-S_D^2)^{-1}$. From $Y L=P X$
and $X_{DR}=-Y_D^{-1/2} C X_R$ we obtain
$$
 C L_R-w f_D e^*=Y_D^{-1/2}P_D X_{DR},\qquad
 C N=-\Lambda(C L_R-w f_D e^*).
$$
The entry estimates justify the products with $P_D$.

By injectivity, $S_R^2$ has an orthonormal eigenbasis $u_j$ with
eigenvalues $x_j>0$. Put $s_j=\sqrt{x_j}$, $l_j=Uu_j/s_j$,
$\alpha_j=l_j^* f_D$ and $\beta_j=u_j^* f_R$.
These are real coordinates. Applying $l_j^*$ to the second identity gives
$$
 (N+x_j B)Y_R^{1/2}u_j=w s_j\alpha_j e.
$$
By strict positivity of the form the number $\beta_j=e^*Y_R^{1/2}u_j$
cannot vanish. Thus
$$
 Y_R^{1/2}u_j=\beta_j v_{x_j},\qquad
 G(x_j)\beta_j=s_j\alpha_j.                                               \tag{5}
$$
In particular $G(S_R^2)f_R=U^* f_D$.

Write $G[x,y]$ for the divided difference, with the derivative on
the diagonal. The minimizer equation $(N+x B)v_x=wG(x)e$ implies
$$
 v_x^* B v_y/w=G[x,y],\qquad
 v_x^* L_R v_y/w= G(y)+(1-y)G[x,y].
$$
Continuity at $x=y>0$ follows by inversion of coercive forms in
$\ell^2(P_R)$. With $D_x=1-a(1-x)$, formula (2) gives
$$
 G[x,y]=\int\frac{d\nu}{D_x D_y},\qquad
 G(y)+(1-y)G[x,y]=G(1)+\int \frac{a(1-x)(1-y)}{D_x D_y}\,d\nu.
$$
Apply these to the entries of $Y_R^{1/2} B Y_R^{1/2}$ and
$Y_R^{1/2} L_R Y_R^{1/2}$ in the basis $u_j$ using (5).
For the first matrix multiply on both sides by $I-S_R^2$ to get
$Y_R^{-1/2}P_R Y_R^{-1/2}$. The coefficient of $Y_R^{-1/2}h$
at $u_j$ is $\beta_j(1-x_j)/D_{x_j}$. This proves both identities
in (3) by conjugation. For trace norm convergence, sum the nonnegative
diagonal terms first in this basis and use $\operatorname{Tr} P_R,
\operatorname{Tr}L_R<\infty$.

## Testing a different half-line

Take any bounded, uniformly positive matrices $X',Y'$ on $R$ with
$Y'\succeq (X')^{-1}$. Define $b'=e^*Y'e$ and $r'(a)$ as above.
Use $\delta$ for the difference from the actual right blocks.
Then
$$
\begin{aligned}
 (1-G(1))\delta b+\int \delta r\,d\nu
 &\ \ge\ (1-G(1))\delta b+
        \int r_R\log\frac{r'}{r_R}\,d\nu\ \ge\
 -\frac1w\operatorname{Tr}\big(P_R\delta X+(L_R-w ee^*)\delta Y\big).
                                                                            \tag{6}
\end{aligned}
$$
For the first inequality use $v-1\ge\log v$. For the second set
$M'=X'-a(Y')^{-1}$. Cauchy-Schwarz and the inverse tangent give
$$
 r_R\log\frac{r'}{r_R}
 \ \ge\ r_R\log\frac{r_R}{h^*M'h}
 \ \ge\ r_R-h^* M'h
 \ \ge\ -h^*\delta X h-a\,k^*\delta Y k .
$$
The integrals are finite by (2), (3) and the bounds
$c\le r',r_R\le C/(1-a)$. Integrate and apply (3).

Suppose the actual column, edge and active singleton prices are all
$t$ and the test prices are at most $t$ on those sites of $R$,
including only edges internal to $R$. Then (6) has nonnegative
right side. The first expression in (6) is exactly
$$
 b'-{f'}^* G({S'}^2) f' - (b_R-Y_{i,i+1})
$$
by (2) and (5), extending $G$ at zero by continuity. The middle
expression is linear in the differences of $b,\log r(a)$.

Vanishing of the middle expression requires $X'=X_R$, $Y'=Y_R$.
Indeed we have equality in the scalar estimates almost everywhere,
so $M'h=e$, and $\delta Y k=0$ for $a>0$ by the inverse tangent.
Hence $\delta X h=0$ almost everywhere. The first identity in (3)
gives $\delta X=0$. The second confines the range of $\delta Y$ to
$\ker(L_R-wG(1)ee^*)$, of dimension at most one since $L_R$ is
injective. Equality in the trace bound gives zero edge costs for
$\delta Y$ on every internal edge. A self-adjoint operator of rank
one with this property would be generated by a constant vector in
$\ell^2(R)$, proving the claim.

For instance the bare reference has no future shunts, so its
fixed measure $\nu$ supports every such half-line with just column
and edge upper bounds. The test may face either direction.

## Equality of stationary logarithmic averages

For the half ending at $j$ write $r_j^-$ for its pivot and
for the half starting at $j$ write $r_j^+$. For $0\le a<1$ set
$$
 \Phi_j(a)=\log\det\left(I+\frac{S_H^2(I-S_H^2)^{-1}}{1-a}\right),
 \qquad H=(-\infty,j].
$$
Then
$$
     \log r_j^-(a)-\log r_j^+(a)=\Phi_{j-1}(a)-\Phi_j(a).                   \tag{7}
$$

Indeed form the full positive block matrix
$M=\left(\begin{smallmatrix}X&\sqrt a I\\\sqrt a I&Y\end{smallmatrix}\right)$.
Let $A_-$ and $A_+$ be the two-by-two Schur complements at $j$ after
eliminating the strict past or the strict future respectively. The
$11$ entries of their inverses are $r_j^-$ and $r_j^+$. With $J$ the
quarter-turn interchanging the two coordinates up to sign,
$M^{-1}=J^* M J/(1-a)$. Compressing the identity to the right half
and eliminating the strict future on both sides gives
$A_-^{-1}=J^* A_+ J/(1-a)$. Therefore
$r_j^-/r_j^+=(1-a)/\det A_-$.

To compute this determinant compare $M_H$ with the operator $M_0$
on the same half obtained by replacing $X_H,Y_H$ by the direct
sums of the strict past blocks and the scalar one at $j$.
All changes have finite rank. Eliminating the strict past gives
$\det(M_H M_0^{-1})=\det A_-/(1-a)$. Eliminating instead the first
coordinate on all sites gives
$$
 \det(M_H M_0^{-1})
 =\det\big((X_H Y_H-a I)(X_0 Y_0-a I)^{-1}\big)
 =\exp(\Phi_j-\Phi_{j-1}).
$$
Here the first equality is block triangular factorization with the
two diagonal factors $X_H$ and $Y_H-a X_H^{-1}$, using multiplicativity
and invariance under conjugation for the relative determinants.
The second uses the trace-class perturbations of $I$ after division
by $1-a$. This proves (7).

For a stationary law with uniform profile bounds the $\Phi_j(a)$
are uniformly bounded at each fixed $a<1$. Thus the two endpoint
variables $b,\log r(a)$ have identical means on the two sides of
every cut. For a periodic profile the same holds upon averaging over
one period. The supporting functional in (6), however, depends on
the cut, so (7) alone does not imply that reflection gives equality
in (6).
