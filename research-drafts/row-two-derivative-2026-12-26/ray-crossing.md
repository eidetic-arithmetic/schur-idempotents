# Complementary singular values and the two support weights

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

For the two orientations in [the exchange inequality](ray-exchange.md)
there is an exact relation between the two cut functions. This note
computes their linear bounds at the bare reference and shows where
the two weights agree up to constant factors. The factors at the two
kinds of endpoints differ, even at the critical price.

Keep $W,\widehat W,M_i,F_i,r,r^\dagger,U_i,\widehat U_i$ from that
inequality. In a cut matrix use indices $0,1,\ldots$ measuring
distance from the cut, so the left side is reflected. Write $M_i'$
for $M_i$ with column zero removed. For stationary laws assume
uniform exponential decay of $W$, as holds for the whole-line
profiles. Use a superscript $0$ for the same-price bare reference.

## The complementary formula

For **any** orthogonal $W$, and $0<x\le1$,
$$
 \widehat F_i(x)=x\, e^*(xI+(1-x)M_i M_i^*)^{-1}e,                       \tag{1}
$$
where $e$ is now the unit vector at the first row.
Indeed the complement of $\widehat M_i^*\widehat M_i$ in the
identity is $K K^*$ for $K=W_{[i-1,\infty),[i,\infty)}$.
Split its first row $m^*$ from the remainder $J=W_{RR}$.
Schur complementation in $I-(1-x)K K^*$ gives
$$
 \widehat F_i(x)=1-(1-x)m^*(I-(1-x)J^*J)^{-1}m.
$$
Use $J^*J=I-M_i^*M_i$, $m=M_i^*e$ to get (1).
No Fredholm index assumption is needed.

For $0<u<1$ define a function taking values zero and one by
$$
 \theta_i(u)=\#\{\lambda(M_i^*M_i)>u\}
                  -\#\{\lambda((M_i')^*M_i')>u\}.
$$
Here and below eigenvalues count multiplicity. Interlacing gives
the stated range. Put $\theta=\mathbb E\theta_i$. Then
$$
 \mathbb E\log F_i(x)=\log x+
            \int_0^1\frac{(1-x)\theta(u)}{x+(1-x)u}\,du,\qquad
 \mathbb E\log\widehat F_i(x)=\log x-\mathbb E\log F_i(x).                \tag{2}
$$
For the first formula integrate the derivative of
$\log(1+(1/x-1)u)$ in the
[determinant ratio](ray-angles.md#determinants-of-neighboring-restrictions).
For the second, (1) gives the opposite ratio for a row deletion.
The reduced matrix in that ratio is $M'_{i-1}$, so the expected
log determinants cancel by stationarity. The determinants at each
fixed $x>0$ have uniformly bounded logarithms by the Hilbert-Schmidt
bounds.

## Two positive Hankel matrices

We next give the bare calculation. Write $P=\operatorname{diag}(q^j)$,
$P_-=q^{-1}P^{-1}$ on $j\ge0$ and
$$
 X=X_R^0,\qquad B=Y_R^0,\qquad H=-X^0_{DR},\qquad
 C=X^{-1}H,\qquad B^{-1}=X-H C .
$$
Let $V$ take first differences with exterior value zero, and set
$J_p=\sqrt w P^{1/2}V$. This maps $\ell^2(P)$ isomorphically onto
$\ell^2$, by summing the geometric series for the conjugated
difference. Put $M=M^0$, $M'= (M^0)'$. Then
$$
 M J_p=-P_-^{1/2}H,\quad
 L_R=J_p^*J_p=X P X+H P_- H,\quad
 X P_- H+H P X=w ee^*.                                                   \tag{3}
$$
Here $L_R$ is the bare right Dirichlet form and $e$ on either
half denotes its endpoint. All the identities can be used on
$\ell^2(P)$ by the [weighted bounds](ray-pivots.md#a-scalar-function-from-the-future-masses).
For example $P_- H$ maps this space boundedly to $\ell^2$ since
$H_{jk}=O(q^{2(j+k)})$. The operator $X$ is invertible on
$\ell^2(P)$, so $\|M\|<1$ by the first two identities.

Both $-M$ and $-M'$ are positive injective Hankel matrices.
Indeed by (3) and the [first-difference kernel](ray-recover.md#L158-L167),
with $n=j+k+1$,
$$
 (-M)_{jk}=\frac{t(1-q)}{(1+q)\sqrt w}\,
                      \frac{q^{3n/2-1}}{1-q^{2n-1}} .
$$
Removing the first column increases $n$ by one. The geometric
expansion gives a positive sum of rank-one matrices on evaluation
vectors at the distinct points $q^{3/2+2m}$ for $m\ge0$. These span
a dense subspace since a power series vanishing there vanishes
identically. In particular $M$ is symmetric. By (1) we have
$\widehat F^0(x)=x/F^0(x)$.

## Exact interpolation

For $0<u\le1$ write $a=1-u$ and
$$
 h=(X-a B^{-1})^{-1}e,\qquad
 W_1(u)=e^* C h,\qquad W_2(u)=e^* B^{-1}h/r(a).
$$
Thus $r(a)=h_0$. We show below that $W_1,W_2$ are the two positive
weights in the stationary comparison. The following table gives
their ratio precisely at the endpoints of the steps of $\theta^0$.
$$
\begin{array}{c|cc}
 u>0\ \text{in the spectrum of} &\sqrt u\, r(1-u)& W_2(u)/W_1(u)\\ \hline
 M^* M &1/\sqrt{qw}& w\\
 (M')^*M'&1/\sqrt w &qw
\end{array}                                                                 \tag{4}
$$

**First row.** Write an eigenvector as $f=J_p v$.
Then $H P_- H v=u L_R v$ and $X P Xv=a L_R v$.
Combining these with (3) gives
$$
            P_- H v=uw v_0 h,\qquad P X v=aw v_0 C h .
$$
Indeed $P X v=(a/u)C P_-H v$, and the matrix on $P_- H v$ in
the cross equation becomes $(X-a B^{-1})/u$. This computation
uses $P X v\in\ell^2$. Thus $v_0\ne0$, and we set it to one.
By positivity of $-M$, $M f=-\sqrt u\, f$. Now (3) gives
$$
        P_- H v=\sqrt{wu/q}\,Vv,\qquad h=Vv/\sqrt{qwu}.
$$
This proves the first entry. Since $X$ is Toeplitz and $H$ is
its negative reflected cross-block, $(X Vv)_0=(Xv)_0+(Hv)_0$.
Also $(Hv)_0=1/r(a)$. Taking first coordinates in
$(X-a B^{-1})h=e$ yields
$$
           a W_2(u)=(Xv)_0=aw W_1(u)
$$
as desired.

**Second row.** Write $f=J_p v$ for the vector obtained by
prepending zero to an eigenvector of $(M')^*M'$. Thus $v_0=0$.
Since the eigenvector equation holds off the first coordinate,
for some $\mu$ we have
$$
 H P_- H v=u L_R v+\mu e,\qquad X P X v=a L_R v-\mu e.
$$
The cross equation now has zero right side. It follows that
$P_- H v=-C P X v$, hence $P X v=-\mu h$ by subtracting the
two displayed equations with coefficients $a,-u$. In particular
$\mu\ne0$. Moreover $P_- H v=\mu C h$.
Write $f_+,v_+$ for the vectors with the zero first coordinate
deleted. Then $f_+=\sqrt q J_p v_+$, $M f=-\sqrt u\,f_+$ and
$(M f_+)_0=-(Hv_+)_0=(Xv)_0$. Thus
$$
 \mu=\sqrt w\,(M^* M f)_0=-\sqrt{wu}\,(Xv)_0
                 =\sqrt{wu}\,\mu r(a),
$$
using symmetry of $M$. Finally the first coordinates of $P_- H v$
and $X P X v$ give
$$
 \mu W_1(u)=\sqrt{wu}\,v_1,\qquad
                  -\mu (Xh)_0=-awq v_1-\mu.
$$
Since $(Xh)_0=1+a r(a) W_2(u)$, we get
$W_2(u)=wq W_1(u)/(r(a)\sqrt{wu})=wq W_1(u)$, proving (4).

Every positive eigenvalue of $M^*M$ is simple because the first
coordinate never vanishes. The two spectra strictly interlace
away from zero by compression and the distinct values in (4).
The support of $\theta^0$ up to null sets is therefore the
union of intervals with lower endpoints from the second row and
upper endpoints from the first.

## The sharp constants

The bare function $F^0$ equals $G$ of [the node formula](ray-nodes.md).
It takes the value $s_j$ at $s_j^2$ for the normalized bare
cross-block singular values $s_j$. With the
[endpoint weights](ray-pivots.md#the-common-singular-basis) $\beta_j^2$,
(1) of the exchange note therefore gives
$$
 U^0=\sum_j\beta_j^2(1-s_j)=b^0-Y^0_{-1,0}=t/2.
$$
For the other orientation, let $\alpha_i$ denote the spectral
measure of $M_iM_i^*$ at row zero. By (1), $\nu_{\widehat F_i}$
is the pushforward of $u\,d\alpha_i(u)$ by $u\mapsto 1-u$.
Consequently
$$
      \widehat U_i=\int_{(0,1]}\frac{d\alpha_i(u)}{r(1-u)} .
$$
At the bare matrix (4) makes the integrand $\sqrt{qwu}$.
Hence $\widehat U^0=\sqrt{qw}\,(-M)_{00}=qwt/2$, proving sharpness.

## The second family of nodes

Here is a calculation of the reciprocal pivot needed to identify
the second weight. Let $\xi=H e$, $H_1$ be $H$ with first column
deleted, and put $T=X^{-1/2}H_1 X^{-1/2}$, $k=X^{-1/2}\xi$.
As for $-M$, the [bare coefficients](ray-recover.md#L158-L167)
exhibit $H_1$ as a positive injective compact Hankel matrix.
The two halves separated by a **single site** give $\|T\|<1$,
by positivity with a uniform lower bound of the full Gram.
Let $\kappa$ be the spectral measure of $k$ for $T$. Set
$$
 \sigma=\frac1{b^0}\delta_1+\frac{1+y}{1-y}\,d\kappa(y).
$$
Then
$$
 \begin{aligned}
 r^\dagger(a)&=\int\frac{d\sigma(y)}{u+a y^2},&
 W_2(u)&=\int\frac{y\,d\sigma(y)}{u+a y^2},&
 F^0(y^2)&=y\quad\text{for }\sigma\text{-almost every }y .
 \end{aligned}                                                             \tag{5}
$$

For the first two formulas take the Schur complement at zero in
$X-aB^{-1}=u X+a H X^{-1}H$. The leading diagonal, tail-column
and tail-block after conjugating the tail by $X^{-1/2}$ are
$$
   u t+a\|k\|^2,\qquad (-u+a T) k,\qquad u I+a T^2 .
$$
The corresponding leading entries in $B^{-1}$ are $t-\|k\|^2$
and $-(I+T)k$. Thus $1/(u r(a))$ and $e^* B^{-1}h/r(a)$ are
$t$ plus the respective integrals against $\kappa$ of
$$
 \frac{a-u+2a y}{u+a y^2},\qquad \frac{-2u-u y+a y}{u+a y^2}.
$$
These are $-2/(1-y)$ plus $(1+y)/((1-y)(u+a y^2))$ times $1,y$
respectively. The common constant after subtraction is
$t-2k^*(I-T)^{-1}k=1/b^0$, by eliminating both halves in the
full Gram at the middle site. This proves the first two formulas.

For the last assertion take $H_1 v=y X v$ with $0<y<1$.
Put $P_{--}=q^{-2}P^{-1}$ and note the identities
$$
 X P_{--} H_1+H_1 P X=q^{-1}\xi\xi^*,\qquad
 H P_- H=H_1 P_{--}H_1+q^{-1}\xi\xi^* .
$$
The first is the zero cross-block of the bare Laplacian between
the two halves separated by the middle site of mass $q^{-1}$.
The second splits off that site in (3).
Substitution of the eigenvector gives
$$
 (y^2 X P X+H P_- H)v=(1+y)q^{-1}\xi\,\xi^*v.                            \tag{6}
$$
Write $N=P_-^{1/2}H X^{-1}P^{-1/2}$ and $J=W^0_{RR}$. This
$J$ is invertible since $J J_p=P^{1/2}X$ and both sides on
the right of $J=(P^{1/2}X)J_p^{-1}$ are isomorphisms in the
weighted spaces. Hence $M=-N J$ and $J^*J=I-M^*M$.
Testing (6) after the change of variables $v\mapsto P^{1/2} X v$
gives
$$
 1/(1+y)=e^* N(y^2 I+N^*N)^{-1}N^*e.
$$
Indeed the transformed vector is nonzero and the left form in
(6) is positive definite after the change. From $M=-N J$ one
has $N N^*=M M^*(I-M M^*)^{-1}$. Thus the last displayed right
side is
$$
  \frac{1-\widehat F^0(y^2)}{1-y^2}.
$$
It follows that $\widehat F^0(y^2)=y$ and so $F^0(y^2)=y$.
At $y=1$ the same conclusion is immediate. Compactness and
injectivity of $T$ prove the last assertion in (5).

## Linear tests for stationary laws

The two quantities in (2) give
$$
 \begin{aligned}
 \mathbb E L_i&\le\mathbb E U_i\le
                   t/2-\int_0^1 W_1(u)(\theta-\theta^0)(u)\,du,\\
 \mathbb E\widehat L_i&\le\mathbb E\widehat U_i\le
                   qwt/2+\int_0^1 W_2(u)(\theta-\theta^0)(u)\,du .
 \end{aligned}                                                             \tag{7}
$$
Here $L_i,\widehat L_i$ are the
[alternating boundary costs](ray-exchange.md#alternating-scalar-recursions).
For actual prices with $z_j(b_j-t)=0$ and $g^0=t-b^0\ge0$ there is
also the stronger necessary condition
$$
 \boxed{\quad
 \int_0^1 W_1(u)(\theta^0-\theta)(u)\,du\ \ge\
 (b^0-t/2)\,\mathbb E\log(1/\rho_i)
            +g^0\,\mathbb E\sum_{j\ge i}\frac{z_j}{w_{i-1}} .
 \quad}                                                                    \tag{8}
$$

To prove (7) use
$$
 \begin{aligned}
 U_i&=\sum_j\beta_j^2(1-F_i(s_j^2)),\\
 \widehat U_i&=\int\frac{1-\widehat F_i(y^2)}{1-y^2}\,d\sigma(y),
 \end{aligned}
$$
with the derivative at $1$. These follow from (1) in the exchange
note and (5). Apply $v-v_0\ge v_0\log(v/v_0)$ at the bare values of
the two functions. Equation (2) gives the announced upper bounds,
since
$$
 W_1(u)=\sum_j\frac{\beta_j^2(1-s_j^2)s_j}{u+(1-u)s_j^2},
 \qquad W_2(u)=\int\frac{y\,d\sigma(y)}{u+(1-u)y^2}.
$$
For the first formula diagonalize $X^{-1/2}H X^{-1/2}$ as in
[the spectral identification](ray-nodes.md#spectra-and-interlacing).
The squared components of $X^{-1/2}e$ in that basis are
$\beta_j^2(1-s_j^2)$ by block inversion. The atom at $1$ in
the second formula is included by taking the limit in (2).
This is legitimate since $x\le\widehat F_i(x)\le1$.
All integrals are finite, since the integral in $u$ of
$y/(u+(1-u)y^2)$ is bounded uniformly for $0<y\le1$.

For (8) use the first line of (7) in
[the actual mass test](ray-exchange.md#testing-the-actual-masses).
Dividing by $w_{i-1}$ and averaging gives
$$
 \mathbb E\sum_j\beta_j^2 F_i(s_j^2)/\rho_i
          \le b^0-t/2-g^0\,\mathbb E\sum_{j\ge i}z_j/w_{i-1}
$$
by stationarity and the edge equation. Repeat the same logarithmic
test with $F_i/\rho_i$ to obtain (8).

These restrictions on $\theta$ do not settle the sign for all
stationary laws. In particular the values of $W_2/W_1$ in (4) show
that no single constant multiplier can make the difference of the
two weights vanish at both kinds of endpoints. The two cuts in the
exchange test are coupled. Treating the two singular value counts
as independent would lose (2).
