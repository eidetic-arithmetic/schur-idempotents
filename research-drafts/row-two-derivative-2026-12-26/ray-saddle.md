# A saddle point test on edges of a graded line

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use [the linearized transmission formula](ray-scatter.md) with a
bounded absolute mass variation, or a bounded variation of the
ratios as in [the obstruction](ray-obstruction.tex). Assume zero
flux in the two edge components and the indicated sign at singleton
sites. The first-order system below gives a local test with only
two scalar constraints per edge. It permits nonsymmetric operators
and two independent signed quadratic forms per site. No inversion of
the possibly singular two by two local matrix $N_e$ is required.

## The system

Take real $\mathcal H=L^2((0,\infty),2\,ds/\pi)$, with its inner product
denoted by $\langle\ ,\ \rangle$. Write
$$
 G=(L+s^2P^{-1})^{-1},\qquad A_i=G_{ii},\qquad
 h_i=-1-s(\log A_i)',\qquad g_i=\delta\log A_i-x_i h_i,\qquad
 x_i=\delta\log p_i.
$$
Here $A_i,g_i\in\mathcal H$. The prime denotes the frequency
derivative. Put $\zeta_i=\delta z_i-x_i z_i$. At an edge $e=ij$,
$j=i+1$, set
$$
 f=(\delta\log w_e-x_i,\delta\log w_e-x_j)^\top,\qquad
 g=(g_i,g_j)^\top,\qquad \lambda=\frac{G_{ij}^2}{A_i A_j},
 \qquad k=\frac{\lambda}{1-\lambda^2}.
$$
Use the two by two matrix multiplier $K$ on $\mathcal H^2$,
the map $U:\mathbb R^2\to\mathcal H^2$ and the matrix $N$ on
$\mathbb R^2$ given by
$$
\begin{aligned}
 K&=\frac{1}{1-\lambda^2}
   \begin{pmatrix}1+\lambda^2&-2\lambda\\-2\lambda&1+\lambda^2\end{pmatrix},
 & U_{ii}&=-w_e A_i+k(2+h_j),& U_{ij}&=-k h_j,\\
 N_{ii}&=\int k(1-\lambda-h_i h_j-h_i+h_j)\,d\mu,
 & N_{ij}&=\int k h_i h_j\,d\mu ,
\end{aligned}                                                       \tag{1}
$$
with endpoint interchange for the remaining entries. Let $C_e=K g-2U f$.
Then
$$
 N f+U^*g=0,\qquad
 C_{i-1,i;i}+C_{i,i+1;i}=-2\zeta_i A_i,\qquad
 \langle A_i,g_i\rangle=\delta b_i,\qquad
 \zeta_i\delta b_i\ge0.                                             \tag{2}
$$
The semicolon selects the endpoint component.

To verify this, take $r,l,F,D,J$ from the transmission formula, so
$g=r+l$, $l=\lambda J r+F f$, $D f+F^*r=0$.
Therefore
$$
 U=(I+\lambda J)^{-1}F,\qquad
 r=(I+\lambda J)^{-1} g-U f,\qquad
 C_e=r-l,\qquad N=D-F^*U .
$$
These identities give (2), including the middle relation by the
junction rule in the transmission formula. For (1), in its notation
put $a=a_i^*,b=a_j^*$. Then $\lambda=ab$,
$w_e A_i=a/(1-\lambda)$ and
$$
 1+h_i=\frac{(1-a)m_i+\lambda(1-b)m_j}{1-\lambda}.
$$
Substitution gives the entries of $U$ and of the integrand for $N$.
For instance the $(i,j)$ integrand is
$\pi_i\pi_j(1-m_i)(1-m_j)-F_{ii} U_{ij}-F_{ji} U_{jj}=k h_i h_j$.

In particular these equations are the stationary equations in $f$
and $g$ for a local quadratic form with a linear singleton term.
The edge contribution is
$$
 \tfrac12\langle g,K g\rangle-2\langle g,U f\rangle-f^\top N f ,
$$
and the site term is $2\zeta_i\langle A_i,g_i\rangle$.
Stationarity here uses finite-support tests. The full sum need not
be finite. While $K$ is positive definite, this representation
does not require $N$ to be positive definite.

## A test with signed quadratic forms

Use site scales $R_i\asymp1/p_i$ for ratio variations and
$R_i\asymp p_i$ for absolute variations. Choose uniformly bounded
operators $W_i,S_i,T_i$ on $\mathcal H$, with
$$
 W_i A_i=\gamma_i A_i,\qquad\gamma_i\ge0,\qquad
 S_i=S_i^*,\qquad T_i=T_i^*,\qquad T_i A_i=0 .
$$
The $W_i$ may be nonsymmetric. Define
$$
 B_{e,k}=\langle g_k,W_k C_{e;k}\rangle+
        \epsilon_{e,k}\big(\langle g_k,S_k g_k\rangle+
                           \langle C_{e;k},T_k C_{e;k}\rangle\big),
 \qquad \epsilon_{e,i}=1,\quad \epsilon_{e,j}=-1.                    \tag{3}
$$

**Proposition.** Suppose for some uniform $c>0$ every edge satisfies
$$
 R_i B_{e,i}+R_j B_{e,j}
 \ge c R_i\left(\|g\|_{\mathcal H^2}^2+p_i|f|^2\right)                \tag{4}
$$
for all $g\in\mathcal H^2,f\in\mathbb R^2$ with $Nf+U^*g=0$.
Then (2) admits only the zero field in the indicated variation class,
apart from common scaling in the ratio case. The same conclusion
holds if one also imposes $\langle A_k,g_k\rangle=0$ in (4) at
endpoints known to have $\delta b_k=0$. At endpoints with
$\zeta_k=0$ identically, both restrictions involving $A_k$ on the
operators $W_k,T_k$ may be omitted.

**Proof.** At a site the $S$ contributions cancel. The $T$ contributions
cancel too because the two vectors $C$ sum to a multiple of $A_i$.
The remaining contribution there is
$-2\gamma_i\zeta_i\delta b_i\le0$ before multiplying by the site scale.
The same proof works at the sites covered by the last assertion.
On each edge $\|K\|\lesssim1$ and $\|U\|\lesssim\sqrt{p_i}$
by the uniform bounds in the transmission formula. Hence
$|B_{e,k}|\lesssim\|g\|^2+p_i |f|^2$. Replacing every $R_i$
by $R_i\exp(-\delta|i|)$ therefore preserves (4) with half its
constant for sufficiently small $\delta>0$. With the new weights
all edge terms are summable by the same bounds on the actual states.
Summing forces $g=f=0$, and then (2) gives $\zeta=0$.
This leaves only a common scaling, impossible for a nonzero
absolute field since $p_i$ is unbounded to the left. $\square$

The $T$ term is useful at singular $N$. Without it (4) fails
on $g=0$, $f\in\ker N\setminus\{0\}$. With it one may gain directly
on this subspace through the projections of $U f$ perpendicular to
the two vectors $A_k$.

## Reduction to finitely many frequency integrals

Take $W_k-I,S_k,T_k$ of finite rank. For instance choose an orthonormal
list starting with $A_k/\|A_k\|$. Use matrices on its span, with zero
first column in $W_k-I$ and zero first row and column in $T_k$.
The degrees of freedom in these matrices enter (4) linearly.

Put $D_R=\operatorname{diag}(R_i,R_j)$. Taken as a multiplier
on $\mathcal H^2$, $\operatorname{sym}(D_R K)$ has diagonal entries
$R_k(1+\lambda^2)/(1-\lambda^2)$ and off-diagonal
$-(R_i+R_j)\lambda/(1-\lambda^2)$. Its determinant equals
$$
 \frac{R_i R_j (1-(R_i/R_j)\lambda^2)(1-(R_j/R_i)\lambda^2)}
      {(1-\lambda^2)^2}.
$$
Thus it dominates a fixed positive multiple of $R_i I$ whenever
$\max(R_i/R_j,R_j/R_i)\sup_s\lambda^2$ is uniformly below one.
This holds for either power $R_k=A_k(0)^{\pm1}$. Indeed
$A_k(0)\asymp1/p_k$, the product $\lambda$ decreases in frequency,
and $G_{ij}(0)\le\min(A_i(0),A_j(0))$ by the maximum principle.
So $\max(R_i/R_j,R_j/R_i)\lambda(0)^2\le\lambda(0)$, uniformly
below one. It also holds for either power of the unshunted resistance
$\sum_{l<k} 1/w_l$, since the left transmission factor at $s=0$
is at most the ratio of those resistances from $i$ to $j$.

Choose $c>0$ so that $H=\operatorname{sym}(D_R K)-cR_i I$
is uniformly positive in these units. Let $M:\mathcal H^2\to\mathbb R^d$
collect the components of both $U^*g$ and $U^*D_R g$, each measurement of $g$ or
$K g$ used by the finite-rank terms, and any endpoint constraints
$\langle A_k,g_k\rangle$. In particular the measurements include
those of $g$ against the ranges of $W_k-I$ and those of $K g$
against the ranges of $(W_k-I)^*$. The second pair of components
accounts for $-2\langle g,D_R U f\rangle$ when the two site
scales differ. Then the difference in (4) is
$$
                    \langle g,H g\rangle+Q(M g,f)
$$
for an explicit finite quadratic form $Q$. With
$D=M H^{-1} M^*$, (4) is equivalent to
$$
                   \xi^\top D\xi+Q(D\xi,f)\ge0                     \tag{5}
$$
for all $\xi\in\mathbb R^d,f\in\mathbb R^2$ satisfying the linear
constraints with $M g$ replaced by $D\xi$. Indeed the orthogonal
decomposition in the $H$ inner product is
$g=H^{-1}M^*\xi+g_0$, $M g_0=0$. The discarded summand contributes
only $\langle g_0,H g_0\rangle$. This proves (5) without needing
independence of the measurements or nonsingularity of $N$.
The entries of $D$ are ordinary one-dimensional integrals using
the pointwise inverse of a two by two matrix.

This is a conditional reduction. A choice satisfying (4) for
all physical solutions has not been established.
