# A two-site scalar calibration with variable edge ratios

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Consider a stationary law of translated [incidence profiles](ray-rigidity.md#two-sided-profiles) at a fixed price $t$ with
$$
 X_{ii}=v_i^* Y v_i=t,\qquad b_i=Y_{ii},\qquad z_i(b_i-t)=0,
 \quad v_i=\delta_i-\delta_{i+1}.
$$
Write $\tau$ for the expectation of the central diagonal. The profiles need only be stationary up to overall rescaling of their masses. We assume the common bounds (1) of the linked note. All comparisons here use the [unmarked homogeneous profile](lambert.tex#L65-L102), denoted by the subscript $0$. Its slope $h>0$ is arbitrary, $q=e^{-2h}$, and the price $t_0=T(e^{-h})$ need not be $t$. Let $X_0,Y_0$ be its Toeplitz Grams. Our coefficient of order $n$ is the entry $(i,i+n)$. Use
$$
 b_\circ=(Y_0)_{00},\qquad c_\circ=b_\circ-t_0/2,\qquad
 \nu=(X_0^2)_{01},\qquad \theta=\tanh h .
$$

For $H>0$ put
$$
 \omega(H)=\tfrac12\coth H,\quad \chi(H)=\tfrac12\operatorname{csch} H,\qquad
 C(H)=\begin{pmatrix}\omega(H)&-\chi(H)\\-\chi(H)&\omega(H)\end{pmatrix}.
$$
Use $\omega_0=\omega(h)$ and $C_0=C(h)$. Three more fixed two by two matrices are
$$
 J_0=\begin{pmatrix}b_\circ&c_\circ\cosh h\\ c_\circ\cosh h&b_\circ\end{pmatrix},
 \qquad U_0=\begin{pmatrix}b_\circ&c_\circ e^h\\ c_\circ e^{-h}&b_\circ\end{pmatrix},
 \qquad D=(V^{-1})_{\{0,1\},\{0,1\}},
$$
where $V$ is Toeplitz with coefficients $V_n=\cosh(nh)(X_0)_{0n}$. The inverse exists.

## The test

Use the resistance to the left without shunts,
$$
 R_i=\sum_{k<i}1/w_k,\qquad H_i=\tfrac12\log(R_{i+1}/R_i),\qquad
 \zeta_i=z_i R_i.
$$
For a pair $i,j=i+1$, use $H=H_i$ and set
$$
 c_i=Y_{ij}=(b_i+b_j-t)/2,
 \qquad U=\begin{pmatrix} b_i&c_i e^H\\ c_i e^{-H}&b_j\end{pmatrix},
 \qquad C=C(H)+\tfrac12\operatorname{diag}(\zeta_i,\zeta_j),
 \qquad M=C^{-1}C_0 .
$$
Define the scalar
$$
\begin{aligned}
 \Phi_i={}&\operatorname{Tr}\big((2C_0-C_0 M)J_0+C(U-M U_0)D^{-1}(U-M U_0)^*\big)\\
 &-t_0(\omega(H)+(\zeta_i+\zeta_j)/2)\\
 &-2\omega_0 c_i\big((1-\nu)(\cosh(H-h)-1)+\theta\sinh(H-h)\big).
\end{aligned}                                                       \tag{1}
$$
Then
$$
                             \mathbb E\Phi_i\le 0.                    \tag{2}
$$
The inequality is strict unless $X=X_0$ almost surely. It uses no limiting edge ratio and leaves every untied singleton price free. We obtain a lower bound on $-\mathbb E\Phi_i$ by an explicit sum of errors below.

**Quantitative consequence.** Now take $t_*\le t\le 1.2751590669$ and choose the reference with $t_0=t$. Then
$$
 \mathbb E\left(\sqrt{1+1/(w_i R_i)}-e^h\right)^2
 \le 50\,\mathbb E\big[(b_i-b_\circ)^2+\zeta_i^2\big].           \tag{6}
$$
One may add $(\omega_0/.08)\mathbb E\|X^{1/2}(Y-Y_0)X_0\delta_i\|^2$ on the left. This relates the change in the edge profile to the changes in just the singleton prices and shunts. For instance $\log(w_i/w_{i-1})$ equals $\log(1-e^{-2H_{i-1}})-\log(e^{2H_i}-1)$, and $H_i$ is bounded above and away from zero in a compact family with the given profile bounds. Thus (6) controls the mean square change of the edge ratios from the geometric value on such a family. The estimate leaves open the case where the right side is positive.

### Positivity for the homogeneous comparison

Write $Q_0,G_0$ for the Toeplitz matrices with coefficients $e^{nh}(X_0)_{0n}$ and $e^{nh}(Y_0)_{0n}$. They are inverses with exponentially decreasing entries. The matrix $V$ is the symmetric part of $Q_0$. Its diagonal is positive and its other coefficients are negative. In fact $V$ is strictly diagonally dominant. The matrix $X_0$ annihilates $q^{-i}$ by the homogeneous formula below. Indeed $\sum_k q^{-k}(r_k-1)=0$ by pairing $k$ with $-k-1$ in this absolutely convergent sum. Thus the constant mode of $V$ is strictly positive by $\cosh(nh)<\cosh(2nh)$ for $n\ne 0$.

We also need
$$
                   (X_0^2)_{0n}>0\quad(n\ge 2).                      \tag{3}
$$
With $a=2h$, $d=t_0(1-q)/(1+q)$ and $r_k=(1-q^{2k+1})^{-1}$ the [homogeneous formula](ray-cuts.md#cauchy-kernels-of-the-bare-gram) gives $(X_0)_{0k}=d(r_k-r_{k-1})$. For $n\ge 1$ let $f(n)=\sum_k(r_{k+n}-r_k)^2$. By partial fractions
$$
 f(n)=2\sum_k(r_k^2-r_k)+\coth(an)\sum_k(r_{k+n}-r_k)
     =2\sum_k(r_k^2-r_k)+n\coth(an).
$$
The second difference of $f$ at $n\ge2$ is $2(X_0^2)_{0n}/d^2$ by expanding the squares or counting overlaps of increments. Now $s\coth(as)$ is strictly convex for $s>0$, proving (3).

### Varying the resistance scale along the line

Put $G=R^{-1/2} Y R^{1/2}$, $B=R^{1/2}L R^{1/2}$ and $\bar P=R P$, where $R$ denotes the diagonal matrix. Thus $G^* B G=\bar P$. These are bounded stationary matrices with exponential decay since $R_i\asymp 1/p_i$ and $Y_{ij}\lesssim p_j/p_i$ for $i<j$ by [the Green estimates](ray-rigidity.md#entries-seen-from-the-far-right). All traces per column below can be cycled by summing over the diagonals.

The edge $i$ in $B$ contributes the matrix
$$
 w_i\begin{pmatrix}R_i&-\sqrt{R_i R_j}\\-\sqrt{R_i R_j}&R_j\end{pmatrix}
 = C(H_i)+\tfrac12\operatorname{diag}(-1,1).
$$
Hence $B$ is the sum of the pair blocks $C$ in (1). The identity $LY=XP$ gives $p_i=z_i+w_i g_i+w_{i-1}(1-g_{i-1})$ with $g_i=1/2+(b_i-b_j)/(2t)$. Stationarity then gives $\tau\bar P=\mathbb E[\omega(H_i)+\zeta_i]$ since $\mathbb E g_i=1/2$. It follows that
$$
 \tau B G V G^*=t_0\,\mathbb E[\omega(H_i)+\zeta_i].                  \tag{4}
$$
Let $B_0$ be the Toeplitz sum of the pair blocks $C_0$. The homogeneous covariance equation gives $B_0=\omega_0 Q_0^*Q_0$. Also $G_0 V G_0^*=\operatorname{sym}G_0$, whose principal two by two block is $J_0$.

### The linear term at the reference

For a pair let $W,W_0$ be the two full rows of $G,G_0$, respectively, at $i,j$. Subtract $2\operatorname{Tr}(C_0 W_0 V(W-W_0)^*)$ from $\operatorname{Tr}(C W V W^*)$. The expectation of the subtracted term is
$$
 2\tau B_0 G_0 V(G-G_0)^*
   =\omega_0\tau (Q_0^2+Q_0^* Q_0)(G-G_0).                           \tag{5}
$$
For $E=Y-Y_0$, the inverse remainder gives
$$
 \tau X_0^2 E=t_0-t+\tau X_0 E X E X_0 .
$$
In the first term of (5), replacing $\tau Q_0^2(G-G_0)$ by $\tau X_0^2 E$ leaves the correction
$$
 2\sum_{n\ge1}(X_0^2)_{0n}\,\mathbb E\left[
 Y_{i,i+n}\{\cosh(H_i+\dots+H_{i+n-1}-nh)-1\}\right].
$$
The terms for $n\ge2$ are nonnegative by (3) and positivity of the Green entries. The second term uses the tridiagonal matrix $Q_0^* Q_0=B_0/\omega_0$, giving
$$
 \tau Q_0^* Q_0 (G-G_0)
   = t-t_0-2\mathbb E[c_i(\cosh H_i/\cosh h-1)] .
$$
Combining, the lower bound for (5) consists of $\omega_0\tau X_0 E X E X_0$ and the mean of the last line of (1).

### Two entries per row

The remaining expression for the pair is
$$
 \operatorname{Tr}((2C_0-C_0M)J_0)
   +\operatorname{Tr}(C(W-M W_0)V(W-M W_0)^*).
$$
The two columns at $i,j$ of the difference in this square equal $U-M U_0$. Minimizing the second trace with those columns fixed gives $\operatorname{Tr}(C(U-M U_0)D^{-1}(U-M U_0)^*)$. This follows by the Schur complement or minimizing one row at a time after multiplying by $C^{1/2}$. Summing, (4) proves (2). The gap $-\mathbb E\Phi_i$ is the sum of the error in this minimization, the nonnegative terms $n\ge2$ in (5) with factor $\omega_0$, and $\omega_0\tau X_0 E X E X_0$. The last term vanishes only for $Y=Y_0$ almost surely.

## The scalar estimate

We prove (6) using reference scalars $r=e^h\in[1.141,1.145]$, $b=b_\circ$, $c=c_\circ$, and the pair variables
$$
 x=e^H,\qquad d=x-r,\qquad B_i=b_i-b,\qquad B_j=b_j-b.
$$
The [singleton lower bound](ray-cuts.md#prices-between-known-equality-sites) gives $B_i>-.043$. Also $1<x<4$. Indeed $R_i\ge1/w_{i-1}$ and $g_i,1-g_i>.229$ by [the nearest-entry bounds](ray-cuts.md#a-stronger-local-inequality). For $i,j=i+1$ one has $g_i w_i\ge .229 p_i$ by reflection of the off-diagonal estimate from $LY=XP$. The diagonal equation then gives $w_{i-1}\le.771 p_i/.229$, proving the claim.

Our pointwise bound is
$$
 \Phi_i\ge .08d^2-2(B_i^2+B_j^2+\zeta_i^2+\zeta_j^2).             \tag{7}
$$
On averaging this proves (6) including the assertion about the error term.

### No shunt terms in the pair

Let $D^{-1}$ have diagonal $m$ and off-diagonal $n$. Write $N=J_0-U_0 D^{-1}U_0^*$, positive semidefinite by the minimization above. At $\zeta_i=\zeta_j=0$ the expression in (1) is quadratic in $B_i,B_j$, with positive semidefinite quadratic part. Denote its constant and linear parts by
$$
 f(x)d^2 + d(f_1(x) B_i+f_2(x) B_j).
$$
We use the [scalar checks](ray-pair.cpp) detailed below. They give $f_1,f_2>0$ and the following bounds.

| $x$ | Lower bound on $f$ | Upper bound on $f_1$ | Upper bound on $f_2$ |
| --- | --- | --- | --- |
| $1<x\le1.15$ | $.15$ | $.42$ | $.48$ |
| $1.15\le x\le1.45$ | $.15$ | $.42$ | $.54$ |
| $1.45\le x\le1.70$ | $.161$ | $.44$ | $.61$ |
| $1.70\le x<4$ | $.175$ | see below | see below |

On the last interval use $.043(f_1+f_2)\le .085d$.

### The effect of the shunts

Use $A=C(H)$ and $Z=\operatorname{diag}(\zeta_i,\zeta_j)/2$, so $C=A+Z$. The change in (1) on including the shunts is exactly
$$
 \operatorname{Tr} Z(U D^{-1} U^*-tI)+
 \operatorname{Tr}(A^{-1}-C^{-1})C_0 N C_0.
$$
Write $s=\zeta_i+\zeta_j$. Since $\|A^{-1}\|\le 4\omega(H)$, the second summand is at least
$$
 \sum_{\ell=1,2}\frac{\zeta_{i+\ell-1} k_\ell(x)}{1+2\omega(H)s},
 \qquad k_\ell(x)=\tfrac12(A^{-1}C_0 NC_0 A^{-1})_{\ell\ell}
$$
by factoring $A^{-1}-C^{-1}$ through $(I+Z^{1/2}A^{-1}Z^{1/2})^{-1}$.

In fact
$$
 \frac{k_\ell(x)}{1+2\omega(H)s}
 \ge \tfrac12 N_{\ell\ell}-.26 s-\min(.034,.41\max(d,0)).             \tag{8}
$$
To see this, put $a=(x-1)/(x+1)$ and $a_0=(r-1)/(r+1)$, and $u=a/a_0$. Let $N_\pm=N_{11}+N_{22}\pm2N_{12}$. Both are nonnegative. Diagonalizing $A^{-1}C_0$ gives
$$
 8k_{1,2}=u^2 N_-+u^{-2}N_+\pm 2(N_{11}-N_{22}).
$$
The checks give $N_{\ell\ell}<.067$, $N_+>2\max N_{\ell\ell}$ and $N_+/(2(r^2-1))<.41$.
For $u\ge1$ we have $1-u^{-2}\le 4d/(r^2-1)$, so $k_\ell(x)\ge k_\ell(r)-.41d$. Since $k_\ell(x)\ge0$, $k_\ell(r)=N_{\ell\ell}/2$, $\omega(H)\le\omega_0<3.82$ and $2\omega_0 k_\ell(r)<.26$, this proves (8) on that side.
For $u\le1$ we use $k_\ell(x)\ge k_\ell(r)/u$. Indeed
$$
 8(k_\ell(x)-k_\ell(r))
   \ge (u^{-1}-1)(2N_+-2N_-).
$$
For this last comparison with $k_\ell(r)/u$ use $N_+-N_-\ge2\max N_{\ell\ell}$ as checked below. Moreover $\omega(H)/\omega_0=(a+a^{-1})/(a_0+a_0^{-1})\le 1/u$, proving (8) here as well.

For the first summand use the tangent at $U_0$. With $M_0=U_0D^{-1}$ this gives a lower bound
$$
 \sum_{\ell=1,2}\zeta_{i+\ell-1}
 \left(\frac{b-t-N_{\ell\ell}}2+
          \sum_k (M_0)_{\ell k}(U-U_0)_{\ell k}\right).
$$
The checks give $(M_0)_{11},(M_0)_{22}>.8$, $0<(M_0)_{12}<.08$ and $-.14<(M_0)_{21}<0$.
Here $\zeta_i B_i=\zeta_i(t-b)\ge0$ by the singleton equations and the [monotone transition](lambert.tex#L65-L102), and similarly at $j$. Thus the terms with $b-t$ are covered by the terms with the corresponding $B$ in the same row. For the off-diagonal entries of $U-U_0$ use
$$
 c d+x(B_i+B_j)/2,\qquad -c d/(xr)+(B_i+B_j)/(2x),
$$
and $c\le t/2<.638$. In particular the terms with $cd$ have favorable sign for $d\ge0$, and for $d<0$ their loss is bounded by $.08 |d|s$.

Combining with (8), the total change due to the shunts is bounded below by
$$
 -.08(B_i^2+B_j^2)-.60(\zeta_i^2+\zeta_j^2)-L s ,
$$
where $L=.08|d|$ for $d<0$ and $L=\min(.034,.41d)$ otherwise. Indeed $.26s^2\le .52(\zeta_i^2+\zeta_j^2)$, and the mixed products cost at most $.16(\zeta_i|B_j|+\zeta_j|B_i|)$.

### Combining terms

We can spend $1.9$ times the sum of the two $B$ squares and $1.35$ times the sum of the two $\zeta$ squares on the remaining linear losses. For $d<0$ the additional cost by completing the squares, in units of $d^2$, is at most
$$
 ( .42^2+.48^2 )/(4\cdot1.9)+2\cdot .08^2/(4\cdot1.35)<.07 .
$$
For $d\ge0$ at most one of $B_i^-=\max(-B_i,0)$ and $\zeta_i$ can be positive, and similarly at $j$. For $x\le1.70$ the analogous cost is thus at most
$$
 \tfrac14\sum_{k=1,2}\max\{ f_k^2/1.9,\ .41^2/1.35\}.
$$
By the table this is below $.07$ up to $1.45$ and below $.081$ from $1.45$ to $1.70$. For $x\ge1.70$ use $B_i,B_j>-.043$ and the last bound after the table. Here $d\ge .555$ so $L\le.062d$. The corresponding cost is at most $.085+2\cdot.062^2/(4\cdot1.35)<.095$. This proves (7).

## Checking the constants

Run the standalone checker [ray-pair.cpp](ray-pair.cpp) as follows.

~~~sh
leancap-run g++ -O3 -std=c++17 -fno-fast-math -ffp-contract=off ray-pair.cpp -o /tmp/ray-pair
leancap-run /tmp/ray-pair
~~~

It prints `checked 16384 intervals`. The basic arithmetic uses the [short-period checker convention](ray-periods.cpp#L1-L50), widening each binary64 operation or square root at nearest rounding by $2^{-49}$ times its absolute value plus $10^{-250}$. The routine `dec` encloses decimal inputs with an additional $10^{-14}$ allowance. The two endpoint checks and the [strict monotonicity of the price](lambert.tex#L65-L102) give $1.141<r<1.145$. The interval is subdivided equally.

### Reference coefficients

Use $q=r^{-2}$, $S_j=1+q+\dots+q^{2j}$. The [bare formulas](lambert.tex#L65-L102) give
$$
 t^2=\frac{2(1+q)}{1-q}\left(\sum_{j\ge0}(2j+1)q^j/S_j\right)^{-1},
 \quad b=\frac t2\sum_{j\ge0} q^j/S_j,
 \quad u_j=\frac{(X_0)_{0j}}t=-\frac{q^{2j-1}}{S_{j-1} S_j}\quad(j\ge1).
$$
Here $u_0=1$. At $q<.769$ the tails after $180$ in the first two sums are below $10^{-15}$ and $10^{-16}$ by summing the geometric bounds with $S_j\ge1$. The convolution $\nu=2t^2\sum_{j\ge0}u_j u_{j+1}$ uses $0\le j<84$, with error below $10^{-22}$ by the same estimate.

The two eigenvalues of $D$ are the circle means of
$$
 (1\pm\cos u)/(t\,v(u)),\qquad
 v(u)=1+\sum_{j\ge1}(r^j+r^{-j})u_j\cos(ju).
$$
To obtain $m,n$ take the reciprocals of the means and use their half-sum and half-difference. We integrate $(1\pm\cos u)/v(u)$ by $256$ equally spaced angles. The cosines of real multiples reduced to $[0,\pi]$ use degree $48$ Taylor with remainder below $10^{-22}$ and $3.141592653589793\le\pi\le3.141592653589794$ (for example by Machin's formula). In $v$ use terms through $84$. The omitted coefficients are bounded by $2.63\cdot.678^j$ since $q^2 r<.678$. The resulting error is below $10^{-12}$ on the real axis and below $10^{-8}$ in $|\operatorname{Im}u|\le\log(1.1)$. The checker verifies that the truncated series at $i\log(1.1)$ exceeds $.05$. Since the nonconstant coefficients are negative this gives $\operatorname{Re}v>.049$ on the strip. The Fourier coefficients of $(1\pm\cos u)/v(u)$ are bounded by $(2.01/.049)1.1^{-|j|}$ by shifting contours. Only nonzero multiples of $256$ contribute to the quadrature error, giving less than $3\cdot10^{-8}$ in total.

### Polynomial bounds

Write $\Delta=r^2-1$. Expanding (1) without shunt terms yields
$$
 x^2(x^2-1) f(x)=\sum_{k=0}^4 p_k x^k
$$
with
$$
\begin{aligned}
 p_0&=m c^2/(2r^2),\qquad p_4=m c^2/2,\\
 p_1&=\frac{c}{r\Delta}\big(1-mt+rnt-\nu(r^2+1)/2\big),\\
 p_2&=p_0(r^2+1)+2nbc/r+
   \frac{mt^2(r^2+1)-2rnt^2-2t(r^2+1)}{\Delta^2},\\
 p_3&=\frac{rc}{\Delta}\big(mt-1-nt/r+\nu(r^2+1)/(2r^2)\big).
\end{aligned}
$$
Also
$$
 x^2 f_k(x)=\frac{mc}{2r}+\frac{r p_1}{2c} x+
    \frac{p_3}{2c}x^2+\frac{mc}2 x^3+
 \begin{cases}
    n c x^2& k=1,\\
    n c x/r& k=2.
 \end{cases}
$$
For the lower bound $.15$ subtract $.15 x^2(x^2-1)$ from the quartic and write it as a polynomial in $y=x-1$. The coefficients of degrees $2,3,4$ are positive and the derivative at $.15$ is negative. The quadratic Taylor polynomial at $.15$ is positive everywhere by the discriminant test, and the higher Taylor coefficients there are positive. This proves positivity on $y\ge0$ by decreasing up to $.15$ and the expansion thereafter. For the two larger lower bounds the analogous polynomials have all positive coefficients after shifting to the indicated left endpoint. For $f_1,f_2$ use subintervals of length $.01$ in $x$. The remaining checks for $M_0,N$ use their formulas directly.
