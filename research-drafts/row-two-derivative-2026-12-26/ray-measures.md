# The endpoint measures of an actual line

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Take an [actual whole-line profile](ray-rigidity.md#two-sided-profiles)
with $X P X=L$ and $Y=X^{-1}$. The first part does not impose
any price equations. We determine the change between the two
endpoint measures of each of the
[orthogonal cut matrices](ray-exchange.md). This also gives a
second logarithmic support inequality. Both inequalities price the
**same** tail, even though the second uses a pivot from the left.

Cut immediately before $i$. Write $D=(-\infty,i)$, $R=[i,\infty)$,
and denote the endpoint unit vectors of the two halves by $e_D,e_R$.
For $J=D,R$ use the **actual** pivot
$$
 r_J(a)=e_J^*(X_J-aY_J^{-1})^{-1}e_J,\qquad 0\le a<1.
$$
Use $d_j=w_{j-1}/\rho_j$ from
[right elimination](ray-angles.md#right-static-elimination), and put
$$
 a_i=\sqrt{d_i/p_i},\qquad c_i=\rho_i\sqrt{d_i/p_{i-1}},\qquad
 m_i=-W_{i-1,i},\qquad l_i=W_{ii}.
$$
Let $M=M_i=W_{DR}$ and $\widetilde M=\widehat M_{i+1}$, so
$\widetilde M=-W_{[i,\infty),(-\infty,i]}^*$. The one-step offset
in the second cut matters. Orient each half outward from its cut.
Write $\alpha,\beta$ for the spectral probability measures of
$M M^*,M^*M$ at the respective first coordinates, and
$\widetilde\alpha,\widetilde\beta$ for those of $\widetilde M$.
As usual the spectral parameter $u$ is a squared singular value.

**Theorem 1.** The endpoint measures give no mass to zero, and
$$
 \boxed{\quad
   d\alpha(u)=u c_i^2 r_D(1-u)^2\,d\beta(u),\qquad
   d\widetilde\beta(u)=u a_i^2 r_R(1-u)^2\,d\widetilde\alpha(u).
 \quad}                                                                     \tag{1}
$$
In particular the two orientations give
$$
 \begin{aligned}
 c_i m_i &= \int\frac{1}{r_D(1-u)}\,d\alpha(u),\\
 l_i/a_i &= \int u\,r_R(1-u)\,d\widetilde\alpha(u).
 \end{aligned}                                                              \tag{2}
$$
In both cases the signed endpoint matrix entry is the integral of
$\sqrt u$ against the geometric mean of the two spectral measures.
Equivalently the usual Cauchy bound from the two endpoint means
of $\sqrt u$ has an exact deficit. For example
$$
 \int\sqrt u\,\frac{d\alpha+d\beta}{2}-m_i
       =\tfrac12\int\sqrt u\,
                  (1-c_i\sqrt u\,r_D(1-u))^2\,d\beta(u).
$$
On a bare line the two measures in each pair coincide. This is
also an interpretation of [the interpolation constants](ray-crossing.md#exact-interpolation).

## Injectivity on the weighted spaces

Write $H=-X_{DR}$, $B=X_R$, $A=X_D$, $P_+=P_R$, $P_-=P_D$.
Let $J$ on $R$ take $v$ to
$(\sqrt{d_j}(v_j-\rho_j v_{j-1}))_{j\ge i}$, with exterior value
zero. It is an isomorphism from $\ell^2(P_+)$ to $\ell^2$ by
the forward series. With $U=W_{RR}$ we have
$$
 M J=-P_-^{1/2}H,\quad U J=P_+^{1/2}B,\quad
 J^*J=L_R=B P_+ B+H^* P_- H,\quad
 A P_- H+H P_+ B=w_{i-1}e_D e_R^*.                                      \tag{3}
$$
These identities extend to $\ell^2(P_+)$ by the
[entry estimates](ray-pivots.md), including boundedness of
$P_-H$ to $\ell^2$. In particular $U$ is invertible and
$\|M\|<1$.

Here are details ensuring that singular expansions miss no endpoint
mass. In the [Sylvester argument](ray-pivots.md#injectivity-across-the-cut)
it is useful to distinguish **two** weightings:
$$
 K=P_-^{1/2}H P_+^{-1/2},\quad K_0=K P_+=P_-^{1/2}H P_+^{1/2},
 \qquad A_0=P_-^{1/2} A P_-^{1/2},\quad B_0=P_+^{1/2} B P_+^{1/2}.
$$
Thus $K$ is compact, $A_0$ is strictly positive with compact inverse,
$B_0$ is compact, positive and injective, and
$$
               A_0 K_0+K_0 B_0=\gamma e_D e_R^*,\qquad
               \gamma=w_{i-1}\sqrt{p_{i-1}p_i}.
$$
This is an operator identity by (3), using the form definition of
$A_0$ on the domain of $P_-^{1/2}$. The vector $e_D$ has infinite
spectral support for $A_0$ by the same argument as in the cited
proof. Indeed a finite supporting subspace would contain the range
of $K_0$ and, starting from $e_D$, every coordinate by tridiagonality
of $A_0^2+K_0 K_0^*=P_-^{1/2} L_D P_-^{1/2}$ on those vectors.

To prove injectivity of $K$ set $T=P_+ B_0 P_+^{-1}$, which is
bounded by the weighted estimates for $B$. Then
$$
 A_0 K+K T=(\gamma/p_i)e_D e_R^*,\qquad
 T^2+P_+ K_0^*K=P_+^{3/2} L_R P_+^{-1/2}.
$$
Both identities follow first on finite vectors, using $K_0=K P_+$ and
$K_0^*K=P_+^{1/2}H^*P_- H P_+^{-1/2}$.
The first extends by closedness of $A_0$, the second by boundedness,
with the tridiagonal entries on its right given by the displayed
product. If $Kf=0$, taking eigencomponents on the left gives
$e_R^*(\lambda+T)^{-1}f=0$ at arbitrarily large $\lambda$.
Consequently $e_R^* T^n f=0$ for all $n\ge0$, and $K T^n f=0$
by the equation. The second identity and the nonzero neighboring
entries then force $f=0$.

In the other direction, $K^*g=\lambda_0 e_R$ implies $g=0$.
Indeed $K_0^*g=p_i\lambda_0 e_R$, and $e_R$ has infinite
spectral support for $B_0$ since otherwise $K_0^*$ has finite
rank by the Sylvester equation, contradicting injectivity of
$K_0=K P_+$ just proved using injectivity of $K$ and $P_+$. Thus $\gamma e_D^*(A_0+s)^{-1}g=p_i\lambda_0$ at infinitely
many $s\downarrow0$. Analyticity and passage to $s\to\infty$ imply
$\lambda_0=0$ and $e_D^* \Pi g=0$ for every eigenprojection $\Pi$
of $A_0$, by residues. Each such $\Pi g$ is killed by $K_0^*$ by the
adjoint equation. It is therefore an eigenvector, if nonzero, of
$A_0^2+K_0 K_0^*$ vanishing at the first coordinate, which
tridiagonality precludes. Here the tridiagonal identities involving
$A_0$ need only be tested against single coordinates by $XPX=L$.

Consequently $M$ and its first-column deletion $M'$ are
injective with dense range. Indeed $M=-K P_+^{1/2}J^{-1}$ and
$P_+^{1/2}J^{-1}$ maps the subspace with zero first coordinate
onto itself. Write $Z$ for $U$ with first column deleted.
It is an isomorphism onto a closed subspace of codimension one,
and
$$
 Z^*Z=I-(M')^*M',\qquad \widetilde M^*\widetilde M=I-ZZ^* .
$$
Thus $\widetilde M$ is injective, with squared singular values
those of $M'$ together with one simple extra value $1$.
For density, write $N=W_{D,(-\infty,i]}$, so
$NN^*=I-M'(M')^*$ and
$\widetilde M\widetilde M^*=I-N^* N$. If $N^*N$ fixes a vector
then its image under $N$ is fixed by $NN^*$, hence zero by
density of the range of $M'$. This proves density also for
$\widetilde M$.

## Endpoint ratios for a singular pair

Let $0<u<1$, $a=1-u$, and take $f=Jv$ a unit eigenvector of
$M^* M$ at $u$. Write $g=-M f/\sqrt u$. Then
$$
 H^* P_- H v=u L_R v,\qquad B P_+ B v=a L_R v.
$$
Exactly as for [the bare first row](ray-crossing.md#exact-interpolation),
substitute $P_+ B v=(a/u) B^{-1} H^* P_- H v$ into (3) and use
$Y_D^{-1}=A-H B^{-1}H^*$ to get
$$
       P_- H v=u w_{i-1}v_i (A-aY_D^{-1})^{-1}e_D .
$$
Thus $v_i\ne0$ and
$g_0/f_0=\sqrt u\,c_i r_D(a)$, with subscript zero denoting the
endpoint. Squaring proves the first formula in (1).

For the other one start with a unit eigenvector $f$ of
$(M')^* M'$ at $u$ and let $g=-M'f/\sqrt u$. Take $v$ with
$Jv=(0,f)$, so $v_i=0$. Testing off the first coordinate gives
$$
 H^* P_- H v=u L_R v+\mu e_R,\qquad B P_+ B v=a L_R v-\mu e_R .
$$
In particular
$$
 \mu=-\sqrt{u d_i}\,(M e_R)^*g,\qquad
 P_+ B v=-\mu(B-aY_R^{-1})^{-1}e_R .
$$
For the last identity use (3) to write $P_-H v=-A^{-1}H P_+ B v$
and subtract the displayed equations with coefficients $a,-u$.
We have $\mu\ne0$ by positivity. Now the unit vectors
$$
         \widetilde f=Z f/\sqrt a,\qquad
         \widetilde g=N^*g/\sqrt a
$$
give a singular pair for $-\widetilde M$ at $\sqrt u$. Indeed
$-\widetilde M Z=-N^* M'$ by orthogonality. Their first
coordinates are $(P_+^{1/2}B v)_i/\sqrt a$ and $(M e_R)^*g/\sqrt a$,
respectively. Thus
$$
          \widetilde f_0/\widetilde g_0=\sqrt u\,a_i r_R(a).
$$
This proves the formula on $(0,1)$. In both calculations
nonvanishing of a fixed first coordinate also proves simplicity.

For $u=1$ take $\widetilde f$ proportional to
$U^{-*}e_R=\sqrt{d_i}\,P_+^{-1/2} B^{-1} e_R$
and $\widetilde g=-\widetilde M\widetilde f$. This gives the
same ratio by taking the first entries and using
$\widetilde g_0=(Ue_R)^*\widetilde f$. The density and
injectivity proved above dispose of $u=0$. The two matrix
elements now follow by summing the signed products of first
entries times the singular values. This proves Theorem 1.

## The two logarithmic supports

**Theorem 2.** Let $X',Y'$ be any other bounded, strictly positive
mutually inverse whole-line pair with bounded inverses. Write $r'_J$
for its pivots. Use $v_j=e_j-e_{j+1}$, $b_j=Y_{jj}$, primes for
test data, $\delta$ for test minus actual, and set
$$
 \mathcal C=
 \sum_{j\ge i}\left[p_j\delta X_{jj}
             +w_j v_j^*(\delta Y)v_j+z_j\delta b_j\right].
$$
All pivots inside the integrals below are evaluated at $1-u$.
Then
$$
\begin{aligned}
 d_i\int u r_R\log(r'_R/r_R)\,d\widetilde\alpha
    &\ge -\mathcal C+d_i(1-\rho_i)\delta b_i,\\
 p_{i-1}\int r_D^{-1}\log(r_D/r'_D)\,d\alpha
    &\ge -\mathcal C+w_{i-1}(1-\rho_i)\delta b_{i-1}.
\end{aligned}                                                              \tag{4}
$$
In particular the right sides for the same-price bare reference,
under all three actual price equations, are
$$
 g^0\sum_{j\ge i}z_j+
 \begin{cases}
    d_i(1-\rho_i)(b^0-b_i),\\
    w_{i-1}(1-\rho_i)(b^0-b_{i-1}),
 \end{cases}
 \qquad g^0=t-b^0 .
$$
The tilts by $\rho_i$ are static. The integral weights in (4)
use the complete cut operators.

**Proof.** For the first line use
[the right pivot inequality](ray-pivots.md#testing-a-different-half-line).
In its notation $G=F_i/\rho_i$ and $w_{i-1}/\rho_i=d_i$.
The measure $\nu_{F_i}$ is $u\,d\widetilde\alpha$ transported to
$a=1-u$, by applying
[the complementary formula](ray-crossing.md#the-complementary-formula)
twice, since $\widehat{\widehat W}_{jk}=W_{j-1,k-1}$.

To prove the second line set $X_s=X+s\delta X$, $Y_s=Y+s\delta Y$
for $0\le s\le1$. Then $Y_s\succeq X_s^{-1}$. For $0\le a<1$ put
$$
 Q_s(a)=\left[b_{i-1,s}-
  h_s^*((Y_s)_R-a((X_s)_R)^{-1})^{-1}h_s\right]^{-1},
 \qquad h_s=(Y_s)_{RD} e_D .
$$
Here $b_{i-1,s}=(Y_s)_{i-1,i-1}$. The denominator is the infimum
over $y\in\ell^2(R)$ of
$$
         (e_D+y)^*Y_s(e_D+y)-a\,y^*((X_s)_R)^{-1}y .
$$
Expressions mixing the two halves use the natural extensions by
zero. Each expression is concave in $s$ by operator convexity of
inversion, so the infimum is concave as well. At $s=0,1$ block
inversion as in [the exchange proof](ray-exchange.md#two-choices-of-trial-pair)
gives
$$
         Q_0(a)=1/((1-a)r_D(a)),\qquad
         Q_1(a)=1/((1-a)r'_D(a)).
$$
Thus the denominator stays positive, and $Q_s$ is log convex.

Apply the [general Hilbert space inequality](ray-exchange.md#a-general-hilbert-space-inequality)
to $\widehat W$ at the cut before $i$. Take the full difference
matrix $V$ with rows $e_j^*-\lambda\rho_j e_{j-1}^*$, $0<\lambda<1$,
and the trial pair
$$
    (V Y_s V^*)_R,\qquad (V^{-*}X_s V^{-1})_R .
$$
As in the exchange proof take diagonal amplitudes $\sqrt{d_j}$
and rows $\sqrt{p_{j-1}}(\lambda\rho_j e_j-e_{j-1})^*$ restricted
to $R$. Internal costs against the second matrix are
$p_{j-1}(X_s)_{j-1,j-1}$. The boundary term is at most
$p_{i-1}\int Q_s\,d\nu_{\widehat F_i}$, by freeing the same
constraint in the proof of (5) there. This only uses the given
definition of $Q_s$. Let $\lambda$ increase to one. The other terms
converge by summability and we get
$$
\begin{aligned}
 p_{i-1}\int Q_s\,d\nu_{\widehat F_i}
 &\ge 2\sum_{j\ge i}\left(l_j\sqrt{d_j p_j}
                        +\rho_j m_j\sqrt{d_j p_{j-1}}\right)\\
 &\quad-\sum_{j\ge i}\left[p_j(X_s)_{jj}+
                 d_j(e_j-\rho_j e_{j-1})^*Y_s(e_j-\rho_j e_{j-1})\right].
\end{aligned}                                                              \tag{5}
$$
At $s=0$ the right side is $p_{i-1}c_i m_i$, by the diagonal of
the product of $W$ with the full-line difference matrix
whose restriction is $J$ and the formulas
$$
 l_j=\sqrt{d_j/p_j}(b_j-\rho_j Y_{j-1,j}),\qquad
 m_j=\sqrt{d_j/p_{j-1}}(\rho_j b_{j-1}-Y_{j-1,j}).
$$
Indeed $p_j X_{jj}=l_j\sqrt{d_j p_j}+
\rho_{j+1}m_{j+1}\sqrt{d_{j+1} p_j}$ and the second cost is
$l_j\sqrt{d_j p_j}+\rho_j m_j\sqrt{d_j p_{j-1}}$.
The left side is the same by (2), since $\nu_{\widehat F_i}$
is $u\,d\alpha$ transported to $1-u$. This proves equality at
the actual pair **without** requiring the endpoint trials to
come from an incidence problem with shifted rows.

The right side in (5) has derivative
$-\mathcal C+w_{i-1}(1-\rho_i)\delta b_{i-1}$, using
$d_j\rho_j=w_{j-1}$ and the static recursion
$d_j=w_{j-1}+z_j+w_j(1-\rho_{j+1})$. For the left side, subtract
its value at zero and divide by $s>0$. Bound $Q_s$ above by
$Q_0^{1-s}Q_1^s$. The resulting difference quotient decreases
to $Q_0\log(Q_1/Q_0)$ as $s\downarrow0$. Monotone convergence
applies after subtraction from the quotient at one since the two
endpoint integrals are finite. This proves the second line of (4)
and finiteness of its integral. The first integral is finite by
the right pivot proof. This completes the argument.

For the bare profile neither inequality uses a singleton price.
For general profiles the two coefficients of the boundary singleton
changes can differ. The equal stationary means of the unweighted
log pivots do not allow one to cancel the integrals in (4).
