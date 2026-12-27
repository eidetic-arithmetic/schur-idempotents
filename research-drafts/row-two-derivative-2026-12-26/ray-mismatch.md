# Local recovery from three adjacent Green diagonals

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use the bounds, operators, bare ratio $.763\le q\le.769$, $d=2q/(1+q)$ and bare Green function $h$ of [the three-moment test](ray-moments.md). The masses need not satisfy price equations. Write
$$
 G=(L+s^2P^{-1})^{-1},\quad H_i=p_i^{-1}h(s/p_i),\quad
 M_i=\sqrt{\tfrac14+w_i^2 H_i H_{i+1}},\quad
 B_i=w_{i-1}+w_i+z_i+s^2/p_i,\quad
 \Delta_i=H_i B_i-M_{i-1}-M_i.                                      \tag{1}
$$
The difference $\Delta_i$ is the diagonal mismatch in prescribing $H$ and keeping the actual off-diagonals $-w_i$ in the inverse. It is a function of just five local quantities in units $p_i=1$. We use the measure $d\mu=2\,ds/\pi$ and $\ell(y)=y-1-\log y$.

**Theorem.** Define $D_i'= \int \ell(H_i/G_{ii})\,d\mu$ as in the [pressure identity](ray-pressure.md#an-exact-identity-in-both-directions). Uniformly under the profile bounds,
$$
 \boxed{\displaystyle
 |p_{i+1}/p_i-q|^2+|w_i/p_i-d|^2+|z_i/p_i|^2
         \ \lesssim\ \sum_{k=i-1}^{i+1} D_k'/p_k .}                 \tag{2}
$$
The right side also controls the two corresponding backward errors relative to $q^{-1},d/q$. The three integrals can be restricted to $p_i\le s\le 2p_i$.

More precisely, form the local vector
$$
 V_i=(p_{i-1},p_{i+1},w_{i-1},w_i,z_i)/p_i,\qquad
 V^0=(q^{-1},q,d/q,d,0)
$$
and let $V^1$ be the reflection of $V^0$ interchanging the two directions. We have
$$
 \frac1{p_i}\int\Delta_i^2\,d\mu
 \ \asymp\ \frac1{p_i}\int_{p_i}^{2p_i}\Delta_i^2\,d\mu
 \ \asymp\ \min_{j=0,1}|V_i-V^j|^2 .                               \tag{3}
$$
The proof of (3) recovers all five parameters from five high-frequency coefficients at a zero of the mismatch. It also proves nonsingularity there.

## From the local test to (2)

At every edge $i,j=i+1$, eliminating the exterior gives
$$
 w_i G_{ij}=\sqrt{\tfrac14+w_i^2G_{ii}G_{jj}}-\tfrac12 .
$$
Consequently the expression (1) vanishes for the actual diagonals in place of $H$. Since $H_k,G_{kk}\asymp p_k^{-1}(1+s^2/p_k^2)^{-1}$, subtraction gives
$$
 |\Delta_i|\lesssim\sum_{k=i-1}^{i+1}|H_k-G_{kk}|/H_k .
$$
The square of each summand is comparable with $\ell(H_k/G_{kk})$. By (3), the three restricted integrals control the distance to the two reference vectors.

A profile with all three restricted integrals zero has $G_{kk}=H_k$ at all positive frequencies for those three sites, by analyticity. Two adjacent such diagonals already imply $p_{k+1}/p_k=q$. Indeed their Jacobi moments at every order agree with the bare moments in the respective mass units. The [adjacent moment limit (4)](ray-pressure.md#rigidity-from-equality-in-the-pivot-minimization) gives the ratio by comparison of successive norms. That limit uses only the profile bounds and tridiagonality. Thus the reflected vector cannot occur. Compactness now removes the reflected possibility quantitatively. On $|V_i-V^0|\ge|V_i-V^1|$ the three restricted integrals in normalized units have sum bounded away from zero, since otherwise a convergent subsequence of the normalized profiles would contradict the preceding argument. The Green entries are continuous there by grounded exhaustion. On the complementary set (3) already gives (2).

## Five coefficients

Normalize $p_i=1$ and use $y=s^{-2}$. At this site
$$
 H_i=y(1-2y+\mu_2 y^2-\mu_3 y^3+\cdots),
$$
with $\mu_j$ the bare Jacobi moments. We use finite asymptotic expansions only. If $\Delta_i$ vanishes, the coefficient of $y$ gives $w_{i-1}+w_i+z_i=2$. Thus the sum of the two $M$ terms agrees with its reference value. For one neighbor of mass $p$ and connecting weight $w$, write $x=p^2$, $A=w^2p$. The four coefficients of the corresponding $M$ in degrees $2,3,4,5$, taken with alternating signs starting positive, are
$$
 A,\quad 2A(1+x),\quad A[\mu_2(1+x^2)+4x]-A^2,\quad
 A[\mu_3(1+x^3)+2\mu_2(x+x^2)]-4A^2(1+x).
$$
This follows by expanding $\sqrt{1/4+v}=1/2+v-v^2+O(v^3)$.

Order the neighbors so that $x_1\ge x_2$. The first two sums give $S=A_1+A_2$ and $\nu=(A_1 x_1+A_2 x_2)/S$. Their prescribed values and the bare moments are
$$
 S=d^2(q^{-3}+q),\qquad \nu=\frac{q^{-2}+q^6}{1+q^4},\qquad
 \mu_2=4+S,\qquad \mu_3=8+4S+2S\nu
$$
by [the Jacobi formulas](ray-moments.md#a-birth-death-equation-from-the-moments).
Write
$$
 \rho=A_1/S,\quad D=x_1-x_2,\quad u=\rho(1-\rho),\quad v=uD^2,\qquad
 \rho_0=(1+q^4)^{-1},\quad D_0=q^{-2}-q^2
$$
with subscript zero indicating bare values throughout. Then $v_0=(2\rho_0-1)^2=1-4u_0$. The mean and the difference recover $x_1=\nu+(1-\rho)D$ and $x_2=\nu-\rho D$. Substitution in the third sum gives
$$
 v=v_0+k(u_0-u),\qquad k=2S/\mu_2 .
$$
For the last sum, use
$$
 \sum A_j x_j^3/S=\nu^3+3\nu v+u(1-2\rho)D^3,\qquad
 \sum A_j^2 x_j/S^2=(1-2u)\nu-u(1-2\rho)D .
$$
After eliminating $v-v_0$ the remaining equation is
$$
 (1-2\rho)\sqrt{v/u}\,L(u)=H_0+Kk(u-u_0),\quad
 L(u)=\mu_3 v+4S u,\quad
 K=3\mu_3\nu-2\mu_2(1+2\nu),\quad
 H_0=(1-2\rho_0)D_0 L(u_0).                                        \tag{4}
$$

Here are elementary margins on the stated $q$ interval:
$$
 \begin{gathered}
 2.243<S<2.259,\quad 1.406<\nu<1.431,\quad
 23.28<\mu_3<23.51,\quad .718<k<.722,\quad 0<K<53,\\
 .189<u_0<.192,\qquad v_0>.232,\qquad H_0<-3.7 .
 \end{gathered}
$$
For example $S,\nu$ decrease in $q$ by differentiation and $u_0$ increases. Use the endpoint values in the formulas for $\mu_3,k$ and the fact that $K$ increases with $\nu$ at fixed moments, and $2\rho_0-1>.48$, $D_0>1.09$ for $H_0$. It follows that $v=v_0(1-k/4)+k(1/4-u)>.19$, $L$ is decreasing with $L(1/4)>6.66$, and the right side of (4) is negative even at $u=1/4$. Thus $\rho>1/2$. The left side becomes
$$
                    -L(u)\sqrt{v}\sqrt{1/u-4}.
$$
Its derivative is at least $L(u)\sqrt{v}/(2u^{3/2}\sqrt{1-4u})$. For $u\le.22$, use $v>.211$, $L(u)>6.89$ and $1/(2u^{3/2}\sqrt{1-4u})>12.31$ by the maximum at $3/16$ of the denominator. For $u\ge.22$ the last reciprocal is greater than $13.98$. In both ranges the derivative exceeds $53\cdot.722>Kk$. Thus the only solution is $u_0$, and the derivative of the difference is strictly positive there. This gives all five bare quantities up to reflection.

The same triangular calculation proves nonsingularity of the five-coefficient map at both solutions. Indeed the change from the four edge variables to $S,\nu,u,v$ has nonzero Jacobian when $D>0$ and $\rho>1/2$. The coefficient equations solve successively for the incident mass sum, $S,\nu,v$ in terms of $u$, and then $u$ by (4).

The map from these parameters to the function $\Delta_i$ on $1\le s\le2$ is smooth into $L^2$ there. A zero function or a zero first variation on the interval vanishes at every positive frequency by analyticity. The coefficient calculation applies also to variations, since the expansions of $h(s/p)$ may be differentiated at fixed positive $p$ to each finite order in $s^{-2}$. This follows by differentiating the resolvent expansion with an additional moment in the remainder, or the spectral integral directly. Hence the derivative into $L^2$ is injective at both reference vectors. Taylor expansion gives the lower bound in (3) locally, uniformly by compactness in $q$. Compactness away from those vectors and the classification of zeros give it globally. For the upper bound, parameter derivatives of the mismatch are $O((1+s^2)^{-1})$ on a compact box containing the parameters with positive $p,w$. This follows at infinity by the same expansion, and at zero by boundedness of $h$ and $|s h'(s)|\le2h(s)$. Both reference vectors give identically zero mismatch. This proves (3).

## A weighted positive identity

There is also an exact pairing between the residual (1) and the observed Green differences. Take a stationary law up to common mass rescaling, and put
$$
 R_i=\sum_{k<i}1/w_k,\qquad U_i=H_i-G_{ii},\qquad f_i=\Delta_i/H_i .
$$
Here $R_i\asymp1/p_i$ by summing the geometric estimate on the left and retaining the last edge, so $R_{i+1}/R_i=1+1/(w_iR_i)\ge1+c$. Then
$$
 \boxed{\displaystyle
 \mathbb E\int R_i f_i U_i\,d\mu
 \ \asymp\ \mathbb E\frac1{p_i}\int \Delta_i^2\,d\mu
 \ \asymp\ \mathbb E D_i'/p_i
 \ \asymp\ \mathbb E |V_i-V^0|^2 .}                                \tag{5}
$$
Here and below the expectation on a quotient applies to the whole quotient. In particular the first expression is nonnegative, even though its individual integrands can have either sign.

To see this, let $\bar G$ have diagonal $H_i$ and normalized correlations given by products of the adjacent numbers
$$
                 a_i=\frac{w_i\sqrt{H_i H_{i+1}}}{M_i+1/2}.
$$
They are positive and bounded above by a fixed $\gamma<1$, since $w_i^2 H_i H_{i+1}$ is bounded. Its inverse has off-diagonal $-w_i$ and diagonal $(M_{i-1}+M_i)/H_i$, by multiplying with the Markov correlations. Thus
$$
                  U_i=\sum_j G_{ij}\bar G_{ij} f_j .                 \tag{6}
$$
This is the diagonal resolvent identity. One can also telescope the entrywise product by the tridiagonal equations. For each fixed $s>0$ the diagonal entries of both Green matrices are comparable with $(p_i+s^2/p_i)^{-1}$, and $|f_i|\lesssim p_i+s^2/p_i$. Products with either tridiagonal inverse therefore converge absolutely by the geometric correlation bound on $\bar G$ and local comparability, justifying the identity.

Define $m_i=(G_{ii}H_i)^{1/2}$ and $T_{ij}=\sqrt{R_i/R_j}\,G_{ij}\bar G_{ij}/(m_i m_j)$. The normalized correlations of $G$ are also Markov, with adjacent parameters at most $\sqrt{R_i/R_{i+1}}$ by [the transmission estimate](ray-secant.md#the-sign). Thus $|T_{ij}|\le\gamma^{|i-j|}$. Its symmetric part is an average of two Markov matrices whose normalized adjacent parameters are bounded by $\gamma$. Their inverses are uniformly bounded by the tridiagonal formula. Consequently both matrices are uniformly positive definite and
$$
                  \operatorname{sym}T\succeq c I,\qquad \|T\|\le C .
$$
By (6) the two vectors $x_i=\sqrt{R_i}\,m_i f_i$ and $y_i=\sqrt{R_i}\,U_i/m_i$ satisfy $y=T x$. Their squared integrals are comparable with the respective middle quantities in (5) before expectation. The pointwise lower and upper operator bounds imply
$$
      \mathbb E\int x_i y_i\,d\mu\asymp
      \mathbb E\int x_i^2\,d\mu\asymp \mathbb E\int y_i^2\,d\mu.
$$
For detail, apply the operator bounds on $[-n,n]$ to the truncated $x$, integrate and take expectations. The integrals of products are invariant under common scaling since $x,y$ scale by the inverse square root of the mass factor at the corresponding scaled frequency. They are uniformly bounded by (3) and the Green estimates, using the high-frequency expansion $H_i/G_{ii}=1+O((p_i/s)^2)$ for $s\ge p_i$. Thus omitted cross terms have total expected absolute value $O(1)$ by the exponential bound for $T$. Divide by $2n+1$ and pass to the limit. The same argument gives the upper bound on $y$, and Cauchy–Schwarz gives the lower bound. Finally (2) and (3) give the last comparison in (5).

### A purely local forcing term for price profiles

Assume now the price equations at the bare price $t$, and set $g=t-\int h\,d\mu\ge0$. For each site let $B_i^-,B_i^+$ be the two oriented terms
$$
 B_i^\pm=w_{i,i\pm1}-w^\circ_{i,i\pm1}
   -\frac{\sqrt{1/4+w_{i,i\pm1}^2H_i H_{i\pm1}}
     -\sqrt{1/4+(w^\circ_{i,i\pm1})^2H_i H^\circ_{i\pm1}}}{H_i}.
$$
Here $w_{i,i+1}=w_i$, $w_{i,i-1}=w_{i-1}$, and the circled quantities are for a bare star at center mass $p_i$. In particular $H^\circ_{i\pm1}$ uses mass $p_i q^{\pm1}$. Subtracting the two diagonal equations gives $f_i=z_i+B_i^-+B_i^+$. Since $z_i\int U_i\,d\mu=-g z_i$,
$$
 \mathbb E\int R_i(B_i^-+B_i^+)U_i\,d\mu
          =g\,\mathbb E R_i z_i+\mathbb E\int R_i f_i U_i\,d\mu .     \tag{7}
$$
In particular (5) makes the second term quantitatively positive in all ratio errors. The forcing term uses only two adjacent stars at a time. Its needed upper bound does not follow just from (7).
