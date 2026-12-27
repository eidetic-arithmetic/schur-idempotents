# The nodes of the pivot comparison

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use the half-line notation and scalar admissible function of [the pivot test](ray-pivots.md). This note gives an exact comparison with the square root, including a sign obstruction to one attempt at rigidity. A companion identity for nonsymmetric profiles is proved at the end.

## The bare case

Use the bare profile with column ratio $0<q<1$. Fold at the cut between $-1$ and $0$, indexing both halves by $i=0,1,\ldots$ outward. Write $X$ for either diagonal half-block of the bare column Gram, $-H$ for the cross-block, $P=\operatorname{diag}(q^i)$ for the right masses and $P_-=q^{-1}P^{-1}$ for the left masses. The cut weight is $w=2/(1+q)$. For $x>0$ extend the definition (1) of the pivot test by the same minimum,
$$
 G(x)=w^{-1}\min_{v_0=1}v^*(H P_- H+x X P X)v .
$$
Define, at indices $i\ge0$,
$$
 Q_i=q^{2i+1},\quad r_i=\prod_{m=1}^i\frac{1-q^{2m-1}}{1-q^{2m}},\qquad
 u_i=q^{i/2}r_i\sqrt{1-Q_i},
 \qquad C_{ij}=\frac{u_i u_j}{1-Q_iQ_j}.
$$
Use $Q$ also for the diagonal matrix. Let $\eta_j,s_j$ denote respectively the decreasing eigenvalues of $C$ and $Q^{1/2}C Q^{1/2}$, for $j\ge1$.

**Theorem.** Both sequences are strictly positive and summable, and
$$
 1=\eta_1>s_1>\eta_2>s_2>\cdots.
$$
The $s_j$ are exactly the singular values of the normalized cross-block $U$ in the pivot test. For all $s>0$,
$$
 \boxed{\quad
 \frac{G(s^2)-s}{G(s^2)+s}
   =\prod_{j\ge1}\frac{s-\eta_j}{s+\eta_j}\frac{s-s_j}{s+s_j}.\quad}             \tag{1}
$$
Thus $G(x)-\sqrt{x}$ changes sign at *every* bare positive singular node $x=s_j^2$, going from positive to negative. It has one additional zero in each intervening gap, with the opposite crossing.

For example, take a second profile at the same common column and edge price, with the bounds of the pivot test. No shunt price hypotheses are needed. For its half-blocks $D,R$, write $S_D,S_R,f_D,f_R$ as in the pivot test. Applying the bare support to both sides gives
$$
 b_D+b_R-t\ge f_D^*G(S_D^2)f_D+f_R^*G(S_R^2)f_R .
$$
The edge equation gives $b_D+b_R-t=2f_D^*U f_R\le f_D^*S_D f_D+f_R^*S_R f_R$. Here $G(0)=0$ by the positive zeros tending to zero in (1) and continuity from above. Hence profiles whose positive singular values at a single cut all lie in $\bigcup_j [\eta_{j+1},s_j]$ give equality in both support inequalities, forcing both halves to be bare by the equality case there. The cross-block is then fixed as well. Indeed, after reflection the two positive operators $S_D,S_R$ are equal with simple positive eigenvalues and trivial kernel, so $U$ acts by a sign at each eigenvalue. Every coefficient of the common endpoint vector is nonzero by the pivot test. Equality in the displayed arithmetic-geometric mean bound forces all signs to be positive, giving exactly the bare cross-block. The [mass recovery identities](ray-cuts.md#consequences-for-the-ray-equations) now apply. The alternating signs in (1) show why a direct Loewner comparison on the whole unit interval cannot yield this conclusion for arbitrary spectra.

### A half-line Cauchy matrix

We claim that the operator $K=H X^{-1}$ has entries
$$
 K_{ij}=\frac{Q_i r_i q^j r_j(1-Q_j)}{1-Q_i Q_j}.                       \tag{2}
$$
Use the [bare product formula](ray-recover.md#a-positive-reconstruction-of-the-column-ratios). The full symbol is $\kappa g(z)g(1/z)$, where
$$
 g(z)=\prod_{m\ge1}\frac{1-q^{2m-1}z}{1-q^{2m}z},\qquad
 \frac{1}{g(z)}=\sum_{j\ge0}q^j r_j z^j,
 \qquad -g_{j+1}=\frac{Q_j(1-q)r_j}{1-q^{2j+2}}.
$$
Here $g_j$ are the coefficients of $g$. Both expansions follow by multiplying the equations from the argument change $z\mapsto q^2 z$ and comparing coefficients. With $T(g)$ the lower triangular convolution by these coefficients,
$$
 X=\kappa T(g)^*T(g),\quad
 H=\kappa (-g_{i+j+1})_{ij} T(g).
$$
The factors have bounded triangular inverses. Thus
$K_{ij}=\sum_{k=0}^j(-g_{i+k+1})q^{j-k}r_{j-k}$. This gives (2) at $j=0$. For $j>0$ substitute (2) in
$K_{ij}=(-g_{i+1})q^j r_j+K_{i+1,j-1}$ and use the first-order recurrence for $r_j$.

### Two factorizations

Set $D=\operatorname{diag}\sqrt{1-Q_i}$, $C_1=D^{-1} C D$ and $K_1=Q C_1$. Then
$$
 C_1=P^{-1/2}P_- K P^{-1/2},\quad
 K_1=P^{1/2} K P^{-1/2},\qquad K_1^* C_1=C_1^* Q C_1 .
$$
All these operators are trace class by absolute summability of their entries. The cross equation $X P_- H+H P X=w e e^*$, with $e$ the first basis vector, gives
$$
 C_1+K_1^*=b b^*,\qquad b=\sqrt w P^{-1/2} X^{-1} e .
$$
Indeed $X^{-1}e$ is proportional to the first column of $T(1/g)$, so $b\in\ell^2$. The products can first be checked on finite vectors, using (2). The change of variables $v\mapsto P^{1/2}Xv$ is an isomorphism $\ell^2(P)\to\ell^2$ by the same triangular factors and their coefficient bounds. Thus
$$
 \frac1{G(s^2)}=b^*(s^2 I+K_1^* C_1)^{-1}b,\qquad
 s^2 I+K_1^* C_1\pm s b b^*=(s I\pm K_1^*)(s I\pm C_1).
$$
Take Fredholm determinants after division by $s^2$ and divide the minus case by the plus case. The rank-one formula gives the left side of (1). Multiplicativity and cyclicity give the right side.

### Spectra and interlacing

The relation
$$
 C-Q C Q=u u^*
$$
follows from the entries. In particular $C=\sum_{m\ge0} Q^m u u^* Q^m$ is positive and injective. Indeed the moment conditions from a null vector annihilate every polynomial on the distinct nodes $Q_i$ with summable signed weights. Polynomial density implies that each weight is zero. The same conclusions hold for $Q^{1/2} C Q^{1/2}$. The min-max principle, applied also to $C^{1/2} Q C^{1/2}$ and $C^{1/2} Q^2 C^{1/2}$, gives
$$
 \eta_j>s_j>\lambda_j(Q C Q)\ge\eta_{j+1}.
$$
Strictness follows from $0<Q\le qI$.

For clarity, put $A=X^{-1/2} H X^{-1/2}$. The matrix $H$ is positive because $H_{ij}=-X^0_{0,i+j+1}$ is a positive mixture of geometric rank-one matrices, by the bare coefficient formula and geometric expansion of its two denominators. Here $X^0$ is the full Gram. Its uniform positivity gives $\|A\|<1$. By block inversion,
$Y_R=X^{-1/2}(I-A^2)^{-1} X^{-1/2}$ and the cross-block of the full inverse has the same representation with an extra factor $A$. This gives the singular values of $U$ as the eigenvalues of $A$. The operator $K$ is boundedly similar to $A$, and $K$ and $K_1$ have the same Fredholm determinant coefficients, by the equality of all corresponding finite principal minors and trace-norm convergence of compressions. Thus the singular values are $s_j$. Finally $G(1)=1$ by the constant potential in the unshunted future. Since $s_1<1$, (1) and interlacing force $\eta_1=1$. This proves the theorem.

## Both directions at an arbitrary cut

For the halves $D,R$ of a general whole-line profile use $G_R$ of (1) in the pivot test, and define $G_D$ by the same minimization in $\ell^2(P_D)$ with the halves exchanged. The definition on that space retains grounding at the left infinity. The calculation below concerns only the scalar functions, with no claim of a supporting functional from the infinite-mass side.

**Proposition.** There is a strictly positive analytic function $c(x)$, $x>0$, such that
$$
  G_D(x)G_R(x)-x=c(x)\det(I-S_D^2/x)^2 .                               \tag{3}
$$
Thus both sides determine the same singular nodes by the points of equality. No price equalities are needed.

**Proof.** Put
$$
 K_D=-X_{DR} X_R^{-1},\quad K_R=-X_{RD} X_D^{-1},\quad
 T=P_D^{1/2} K_D P_R^{-1/2},\quad V=P_R^{1/2} K_R P_D^{-1/2},
$$
and define the two endpoint vectors
$$
 a=\sqrt w P_D^{-1/2}X_D^{-1} e_D,\qquad
 b=\sqrt w P_R^{-1/2}X_R^{-1} e_R.
$$
These vectors are square summable by the entry bounds of the pivot test, and $T,V$ are trace class. For the latter, the rectangular matrix with entries
$(p_i/p_j)^{1/2}X_{ij}$ across either cut direction is absolutely summable by the direct Gram bound. Compose with the bounded operator $P_R^{1/2} X_R^{-1} P_R^{-1/2}$ or its left analogue. The bounds for both this operator and the same one with $X_R$ replacing $X_R^{-1}$ follow by summing the diagonals, using $0\le (X_R^{-1})_{ij}\le Y_{ij}$ and geometric decay.

The cross equation gives $T+V^*=a b^*$. Change variables on the two halves as in the bare case. Then
$$
 \frac1{G_R(x)}=b^*(T^*T+xI)^{-1}b,\quad
 G_D(x)=\min_{a^*v=1}\big(\|b-T^* v\|^2+x\|v\|^2\big).
$$
Without the constraint the minimum is $x/G_R(x)$ at $v_*=(TT^*+xI)^{-1} T b$. The cost of imposing the constraint is exactly
$$
 \frac{(1-a^*v_*)^2}{a^*(TT^*+xI)^{-1}a}.
$$
By $TV=T b a^*-TT^*$, the rank-one determinant identity gives
$$
 1-a^*v_* = \det(I-TV/x)/\det(I+TT^*/x).
$$
The finite principal minors of $TV$ and $K_D K_R$ coincide by diagonal conjugation. Both products are trace class, so they have the same Fredholm determinant coefficients. Finally $K_D K_R$ is similar to
$I-X_D^{-1/2} Y_D^{-1} X_D^{-1/2}$ by block inversion, and this in turn is unitarily equivalent to $S_D^2$. This proves (3), with
$$
 c(x)=\frac{G_R(x)}{\det(I+TT^*/x)^2\ a^*(TT^*+xI)^{-1}a}.
$$

At a left cut where $P_D$ has infinite total mass, (3) does not assert that $G_D(x)=x/G_R(x)$ away from the nodes. In fact their difference there is always strictly positive.
