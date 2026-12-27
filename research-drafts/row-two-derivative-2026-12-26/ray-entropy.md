# A mass entropy in the triangular comparison

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use the [upper triangular factors](ray-orientation.md#the-factors)
$$
 X=F F^*,\qquad K=F^{-1},\qquad D=K(I-S),
$$
where $S$ is the forward shift $S_{i,i+1}=1$.
Assume the [whole-line bounds](ray-rigidity.md#two-sided-profiles)
and the price equations
$X_{ii}=v_i^*Yv_i=t$, $z_i(Y_{ii}-t)=0$,
$t_*\le t\le1.2751590669$.
Take expectations under a stationary law up to rescaling.
Use $P,W,Z$ for diagonal matrices with respective entries
$p_i,w_{i-1},z_i$, and $\tau$ for expected central diagonal.

The covariance in [the cut balance](ray-orientation.md#exact-cut-balance-with-masses)
becomes
$$
 U^*U=A A^*+J J^*,\qquad
 U=P^{1/2} F P^{-1/2},\quad A=P^{-1/2}D W^{1/2},\quad
 J=P^{-1/2}K Z^{1/2}.                                                    \tag{1}
$$
All three triangular matrices are bounded with exponential entry
bounds. For $U$ one uses $0<-F_{ij}\le -X_{ij}/F_{jj}$ for $i<j$
by the off-diagonal signs and $X=FF^*$, then
$|X_{ij}|\lesssim(p_j/p_i)^2$.
For $A,J$ the mass ratios suffice.

Here we give an exact second order comparison, including the
contribution from changing the column and edge ratios. In particular
a binary relative entropy appears with coefficient $t$, independently
of the shunt masses.

## The bare test

Use $q$ at the same price, $r=\sqrt q$, $c=(2/(1+q))^{1/4}$ and
$\alpha=q/(1+q)$. Let $F^0,D^0,K^0$ be the bare factors, viewed also
as upper triangular symbols with coefficients indexed by $n\ge0$.
Use
$$
 f(z)=F^0(z/r),\qquad
 T(z)=\operatorname{Re}\frac{f(qz)}{f(z)}
     =\frac{\operatorname{Re}X^0(rz)}{|f(z)|^2},\qquad |z|=1.
$$
Thus $U^0=A^0=f$, by the [explicit coefficients](ray-orientation.md#the-reference-and-the-scalar-weights).
In particular $f_n=r^{-n}F_n^0=c^2 r^n D_n^0$.
The real even multiplier $T$ is uniformly positive. Indeed
$X^0(rz)=f(qz)f(1/z)$ and the real part has its minimum at $1$
by the off-diagonal signs. The product formula there gives strict
positivity. Also $T_0=1$ by analyticity of the quotient.
Write $m_n=(Tf)_n$ for $n\ge0$, and define
$$
 \Gamma_n=\frac12\sum_{k\ge n}(q^{-k}-1)X_k^0,\qquad
 \pi_n=m_n f_n/t .
$$
The upper triangle of a matrix product is denoted by $[\ ]_+$.

**Lemma.** The numbers $\pi_n$ form a strictly positive probability
distribution of mean $\alpha/2$. One has
$$
 [\Gamma(D^0)^*]_n=r^{-n}m_n-F_n^0,\qquad
 [(F^0)^*\Gamma]_n=D_n^0-c^2 r^n m_n\quad(n\ge0).                      \tag{2}
$$

To see this, first
$$
 \sum_{k\ge0}f_k m_{n+k}
 =(|f|^2 T)_n=\tfrac12(r^n+r^{-n})X_n^0 .
$$
This gives the total mass. Applying the upper projection of $(f^*)^{-1}$
on the left shows $m_n<0$ for $n>0$ by the positive coefficients of
$1/f$ and the negative right side there.
For (2) multiply the first proposed equation by $(F^0)^*$ on the
left and the second by $(D^0)^*$ on the right, projecting to the upper
triangle. The discarded strictly lower entries cannot contribute.
Both right sides become $\tfrac12(q^{-n}-1)X_n^0$, since
$(D^0)^*D^0$ has coefficient
$\tfrac12(q^n+q^{-n})X_n^0$ by the [bare edge formula](ray-cuts.md#statements).
The left sides both give $\Gamma_n-\Gamma_{n+1}$.
The two multiplications are injective on upper sequences with
exponential decay, since $1/F^0$ has summable coefficients and
$1/D^0=F^0/(1-z)$ has bounded coefficients.
This proves (2). Also $m_0\ge c+\Gamma_0/c>0$ by (2) and the
bound on $\Gamma$ below. This finishes positivity of $\pi$.

For the mean, vary the bare ratio to $q e^s$ with $T$ fixed.
For the corresponding factors $F(s),D(s)$ and
$c(s)=(2/(1+q e^s))^{1/4}$,
$$
 (r e^{s/2})^{-n}F_n(s)=c(s)^2(r e^{s/2})^n D_n(s).
$$
Multiply the derivative at $s=0$ by $m_n$ and sum.
Equation (2) gives
$$
 \sum_{n\ge0} (n-\alpha/2)m_n f_n
 =\langle F^0,\dot F\rangle-\langle D^0,\dot D\rangle
 +\langle\Gamma,\dot F D^0+F^0\dot D\rangle=0 .
$$
Here the first two terms cancel by equal row and column costs at
every bare ratio. The last vanishes by the fixed product.
All derivatives are justified by the geometric coefficient bounds
in a neighborhood of $q$.

## A comparison with the full variation of the ratios

For a stationary matrix $V$ set $\|V\|_2^2=\tau V^*V$. Use
$\langle\ ,\ \rangle$ for the corresponding real pairing. Put
$$
 E=F-F^0,\qquad H=D-D^0,\qquad
 \mathcal M=t\mathbb E\log\frac{p_i}{
             ((1+q)/2)w_{i-1}(w_i/(q w_{i-1}))^\alpha}.
$$
For two upper factors $B,C$ with nonvanishing reference coefficients
and strictly positive entry ratios, define
$$
 \mathcal B(B,C)=2t\sum_{n\ge0}\pi_n\,\mathbb E\left[
     d\left(\frac{B_{i,i+n}}{B_n^0}\right)
    -d\left(\frac{C_{i,i+n}}{C_n^0}\right)\right],
 \qquad d(u)=u-1-\log u .
$$
Keep the differences together. The off-diagonal entries of $F,D$
are strictly negative. This follows for $F$ from $X_{ij}<0$ and
the triangular signs. For $D$ it follows from the strictly negative
edge inner products at distinct edges by the same triangular argument,
using the Green integrand at positive frequencies.

**Theorem.** The following identity holds without a smallness assumption.
$$
\begin{aligned}
0={}&\mathcal M-\tau T J J^*
  +\tau T (U-f)^*(U-f)-\tau T (A-f)(A-f)^*\\
  &-\|E\|_2^2+\|H\|_2^2-2\langle\Gamma,E H\rangle
  +\mathcal B(U,F)-\mathcal B(A,D).                                     \tag{3}
\end{aligned}
$$
The mixed term satisfies
$2|\langle\Gamma,E H\rangle|\le\|E\|_2\|H\|_2$.
For any bounded stationary diagonal $B$ one may add to the right
$$
 \tau B(U^*U-AA^*-JJ^*).
$$
For example an admissible diagonal correction is
$$
 B_{ii}=\frac{2(1-q)}{1+q}p_i\sum_{k<i}\frac{1+z_k/p_k}{w_k}-1,
$$
which vanishes at the bare profile.

For the proof, pair (1) with $T$ and subtract
$\|F\|_2^2-\|D\|_2^2=0$. Expand the four squares about the bare
factors. At $j=i+n$, the part of the linear term involving
$r^{-n} E_{ij}$ and $c^2r^n H_{ij}$, together with the unweighted
linear terms, contributes exactly
$2\langle\Gamma, E D^0+F^0 H\rangle=-2\langle\Gamma,E H\rangle$
by (2). For the rest use
$$
 (U-f)_{ij}-r^{-n}E_{ij}
 =f_n\left[d(U_{ij}/f_n)-d(F_{ij}/F_n^0)
           +\log\big(r^n\sqrt{p_i/p_j}\big)\right],
$$
and the analogous formula for $A,D$ with logarithm
$\log(r^{-n}c^{-2}\sqrt{w_{j-1}/p_i})$.
The difference of these logarithms has expectation
$$
 n\,\mathbb E\log(q p_i/p_{i+1})
 +\tfrac12\mathbb E\log(c^4 p_i/w_{i-1}).
$$
Summing with weights $2m_n f_n$ gives $\mathcal M$ by the lemma
and $\mathbb E\log(p_i/p_{i+1})=\mathbb E\log(w_{i-1}/w_i)$.
This proves (3). All changes of order are justified by the geometric
bounds. For the differences in $\mathcal B$, the logarithmic part
is bounded by $O(1+n)$ and the other parts after multiplication by
$\pi_n$ are summable by the displayed linear expansion, since
$|m_n|\lesssim q^{3n/2}$ for $n>0$ from the proof of (2).

For the mixed bound use the Hankel pairing in
[the orientation inequality](ray-orientation.md#a-bilinear-comparison).
Here the squared Frobenius norm $\sum_{n\ge0}(n+1)\Gamma_n^2$
is below $.24$. The following rational bounds suffice.
Set $x=.769$, $y=.763$, $C=1.276(1-y)^2/(2y)$.
For $0\le n<32$ use
$$
 |\Gamma_n|\le C\sum_{k=\max(1,n)}^{31}
     \frac{x^k(1-y^k)}{(1-x^{2k-1})(1-x^{2k+1})}+D_{32},
 \quad D_n=\frac{C x^n}{(1-x)(1-x^{63})^2}.
$$
This follows from the bare coefficient formula. For $n\ge32$
use $D_n$ and sum the squares geometrically. Here is an exact
check in Python.

~~~python
from fractions import Fraction as R

x, y = R(769, 1000), R(763, 1000)
C = R(1276, 1000)*(1-y)**2/(2*y)
u = C*x**32/((1-x)*(1-x**63)**2)
total = u*u*(33+x*x/(1-x*x))/(1-x*x)
for n in range(31, -1, -1):
    if n:
        u += C*x**n*(1-y**n)/((1-x**(2*n-1))*(1-x**(2*n+1)))
    total += (n+1)*u*u
assert total < R(24, 100)
~~~

## The mass term and the shunts

Put $\beta_i=w_i/(w_{i-1}+w_i)$.
Then
$$
 \frac{\mathcal M}{t}
  =\mathbb E\left[
      \alpha\log\frac{\alpha}{\beta_i}
       +(1-\alpha)\log\frac{1-\alpha}{1-\beta_i}
       +\log\frac{2p_i}{w_{i-1}+w_i}\right].                                  \tag{4}
$$
The first two terms together are binary relative entropy. If all
singleton prices are constant, the diagonal of $LY=PX$ and the
price equations give $p_i=(w_{i-1}+w_i)/2+z_i$. Then the last term
is at least $z_i/p_i$. In general it also contains the contribution
from the differences of neighboring singleton prices.

At the bare tilt, a unit shunt fraction would have coefficient
$Y^0_{00}$ in the subtracted trace $\tau T J J^*$. In fact, writing
$k(z)=K^0(rz)=1/f(qz)$ gives
$$
 \frac1{2\pi}\int_0^{2\pi} |k(e^{is})|^2 T(e^{is})\,ds
 =\frac1{2\pi}\int_0^{2\pi}
             \operatorname{Re}\big(1/X^0(r e^{is})\big)\,ds=Y^0_{00}.
$$
The last equality uses the convergent Laurent series of the bare
inverse. Thus the direct shunt coefficient in (4) exceeds this
reference value by the bare slack $t-Y^0_{00}$. The subtracted
trace for actual shunts uses the actual triangular inverse and mass
ratios. Controlling that change together with the signed terms
of (3) remains necessary for a general rigidity proof.
