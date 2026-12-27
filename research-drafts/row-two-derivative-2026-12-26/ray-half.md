# A positive one-sided transport of sharp cut sums

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use a stationary law on the [two-sided price profiles](ray-rigidity.md#two-sided-profiles), with the usual uniform bounds and
$t_*\le t\le1.2751590669$. Let $B$ denote the bare inverse Gram at price $t$, with coefficients $b_n$ and parameter $q=q_t$ as in the [Cauchy kernels](ray-cuts.md#cauchy-kernels-of-the-bare-gram). Write $a=-\log q$. This note uses a sum of **column** resistances, including the current column,
$$
 R_i=\sum_{k\le i}\frac1{p_k},\qquad d_i=\frac1{p_i},\qquad \lambda_i=p_iR_i .
$$
For a stationary real symmetric matrix $E$ with zero diagonal define its upper triangular rows $u_i(n)=E_{i,i+n}$, $n\ge1$. Assume uniform exponential decay of its entries. The example of interest is $X-X^\circ$ where $X^\circ=B^{-1}$. Define a symmetric matrix $E'$ with zero diagonal by
$$
 E'_{ij}=R_i E_{ij}+d_i\sum_{k<i}
       \frac{\sinh(a(j-i))}{\sinh(a(j-k))} E_{kj}\qquad(i<j).
$$
Thus $P E'$ has stationary entries for $P=\operatorname{diag}(p_i)$, even though $E'$ uses absolute mass units.

**Theorem.** The [one-sided transport](ray-minimum.md#the-operation) multiplies each sharp cut sum by its own resistance,
$$
 \sum_{i\le m<j}\frac{E'_{ij}}{\sinh(a(j-i))}
       = R_m\sum_{i\le m<j}\frac{E_{ij}}{\sinh(a(j-i))}.
$$
Moreover
$$
             \boxed{\quad \tau P E' B E
                \ \ge\ .55\,\mathbb E[\lambda_i \|u_i\|_B^2].\quad}  \tag{1}
$$
Here $\tau$ is the expected central diagonal and the norm on the right uses the restriction of $B$ to a half-line. In particular this controls the full squared error in $E$ and is strictly positive unless $E=0$ almost surely. The only use of the price equations in this theorem is the uniform local inequality
$$
                      \lambda_i>5/3 .                                \tag{2}
$$

The cut identity follows by telescoping $R_i-R_{i-1}=d_i$. The ratios of hyperbolic sines are bounded by $q^{i-k}$ and $\lambda_i$ is uniformly bounded by the assumed geometric decay. These bounds and stationarity justify all the expectations and rearrangements below.

## A bound on the growth of the resistance

Put $c=.237$, $T=1.27516$ and use the adjacent shares
$g_k=(t+Y_{kk}-Y_{k+1,k+1})/(2t)$. The [adjacent voltage theorem](ray-ratio.md) gives
$$
 c p_k\le g_k w_k,\qquad c p_k\le (1-g_{k-1})w_{k-1},
 \qquad .229<g_k<.771
$$
by the [share bounds](ray-cuts.md#controlling-the-scalar-terms), the diagonal equation $p_k=g_k w_k+(1-g_{k-1})w_{k-1}+z_k$ and the bounds there. In particular $p_i\ge h w_{i-1}/(1-c)$ for $h=1-g_{i-1}$. Also
$$
 Q=w_{i-1}\sum_{k<i-1}1/w_k>1.5 .
$$
For $k<i$ take the convex combination of the two lower bounds on $1/p_k$ with coefficients $.77,.23$. On summing, the terms over each $1/w_k$ for $k<i-1$ have combined coefficient at least $c(\sqrt{.77}+\sqrt{.23})^2>1.841c$. Hence
$$
 \lambda_i-1=p_i R_{i-1}\ge
          \frac{c h}{1-c}\left(1.841Q+\frac{.77}{1-h}\right).          \tag{3}
$$

By the [one-edge spectral test](ray-ratio.md#the-spectral-estimate),
$$
 1\le [Th-(U-1)(1.233-T\min(h,1-h))]
                \left(T+\frac{1-c}{h}\sqrt{U(1-h)/c}\right)           \tag{4}
$$
with $U=1+(J_{i-1}+z_{i-1})/w_{i-1}\ge1+1/Q$. We may decrease $U$ to $1+1/Q$. In fact while the first bracket is positive its negative logarithmic derivative is at least $.595/(.771T)>1/2$, while the logarithmic derivative of the second is at most $1/(2U)$. If (2) fails then (3) gives an upper bound on $Q$ in terms of $h$. Using this upper bound in (4) contradicts (4) by the interval check below. This proves (2), so
$$
 R_i/R_{i-1}<5/2<L^2,\qquad L=1.582 .
$$

## The two halves of a row

Write $B_+$ for the matrix $(b_{|m-n|})_{m,n\ge1}$ and $M$ for $(b_{m+n})_{m,n\ge1}$. For norms on these index sets we suppress the plus sign. Use the scalars and operators
$$
 r_n=\frac{\sinh(a(n-1))}{\sinh(an)},\qquad
 (L_0 f)_n=r_{n+1} f_{n+1},\qquad D=I-L_0,\quad
 K=D^* B_+ D,\qquad J=M D .
$$
A useful contraction is
$$
       (1+2\beta)\|L_0 f\|_B^2\le\|f\|_B^2,\qquad \beta=.21.           \tag{5}
$$
We prove this and two further numerical inequalities below.

Use two readings of the same upper triangular array
$$
 G_{ij}=\sum_{m\le i}\frac{\sinh(a(j-i))}{\sinh(a(j-m))} E_{mj},
 \qquad G_i^+(n)=G_{i,i+n},\qquad G_i^-(n)=G_{i-n,i}.
$$
Put $h_i=L_0 G_{i-1}^+$, $f_i=G_i^-$,
$T_i=\operatorname{diag}(R_{i-n}/R_i)_{n\ge1}$.
At site $i$, with the lower half indexed in reverse order, the two halves are
$$
 \begin{array}{c|cc}
      &\text{upper}&\text{lower}\\ \hline
 E    & u_i=G_i^+-h_i & D f_i\\
 E'   & R_i u_i + d_i h_i & R_i D T_i f_i .
 \end{array}
$$
Both identities in the second row follow also by applying the first row to the array $G'_{ij}=R_i G_{ij}$. As $p_i d_i=1$, the expected pairing on the left of (1) equals the expectation of
$$
 \lambda\|u\|_B^2+\langle h,B_+ u\rangle
    +\lambda f^* K T_i f+\lambda u^* J (I+T_i) f+h^* J f,             \tag{6}
$$
where $\lambda=\lambda_i$, $u=u_i$, $h=h_i$, $f=f_i$.

Use (5) and stationarity to subtract
$$
 s\left(\|u+h\|_B^2-(1+2\beta)\|h\|_B^2\right),\qquad s=.30,
$$
from (6). The subtracted term has nonnegative expectation. Reserve $C\lambda\|u\|_B^2$ for (1), with $C=.55$. Completing a square in $h$, put
$$
 k=\frac{1-2s}{4s\beta},\qquad v=s+\tfrac12(1-2s)k,\qquad x=1/\lambda.
$$
In the resulting lower bound divided by $\lambda$, the two new quadratic terms are
$$
 (1-C-vx)\|u\|_B^2+2s\beta x\|h+k u\|_B^2.
$$
The cross terms are $u^*J((1-kx)I+T_i)f+x(h+k u)^*J f$. Since $0<x<.6$ we have $1-C-vx>.079$. Minimizing the two squares leaves the following expression in $f$,
$$
 f^*K T_i f-
 \frac{\|J((1-kx)I+T_i)f\|_{B_+^{-1}}^2}{4(1-C-vx)}
       -\frac{x\|J f\|_{B_+^{-1}}^2}{8s\beta}.                       \tag{7}
$$
The inverse here is taken after restriction.

## Absorbing the cross terms

Define
$$
 \gamma_n=K_{nn}-\sum_{m\ne n}
    \frac{L^{|m-n|}+L^{-|m-n|}}2 |K_{nm}|,\qquad
 b'_n=\|J\delta_n\|^2_{B_+^{-1}} .
$$
We will use the following checks with $\epsilon=1/64$,
$$
 \begin{split}
 \gamma_n&>\epsilon+.06\quad(n\ge1),\\
 \sum_{n\ge1}\frac{b'_n}{\gamma_n-\epsilon}
      \max_{z\in\{1,L^n\}}\left\{
       \frac{(z(1-kx)+1/z)^2}{4(1-C-vx)}
                  +\frac{x z^2}{8s\beta}\right\}
       &<1\qquad (x=0,.6).                                          \tag{8}
 \end{split}
$$
Write $t_n=(T_i)_{nn}$. The quadratic form $f^*K T_i f$ is at least $\sum_n \gamma_n t_n |f_n|^2$. Indeed in the variables $\sqrt{t_n} f_n$, the off-diagonals of the symmetric part acquire factors $(\sqrt{t_n/t_m}+\sqrt{t_m/t_n})/2$, bounded by the corresponding factors for $\gamma_n$.

For each $x\in[0,.6]$ the expression in braces in (8) is convex in $z^2$ on $[1,L^{2n}]$, so the maximum includes the value at $z=t_n^{-1/2}$. The two endpoint tests in $x$ suffice by convexity in $x$ of each quadratic over an affine positive denominator, and hence of the maximum and sum. Thus for both norm terms subtracted in (7) together, the sum of the squared column norms after dividing column $n$ by $\sqrt{(\gamma_n-\epsilon)t_n}$ is at most one. By Cauchy–Schwarz, (7) is at least
$\epsilon\sum_n t_n |f_n|^2$. This proves (1), even with the additional term
$$
              \frac1{64}\,\mathbb E\sum_{n\ge1}
                      p_i R_{i-n} G_{i-n,i}^2
$$
on its right.

## Verification of the scalar inequalities

Run the standalone [checker](ray-half.cpp) in this directory,
~~~sh
leancap-run bash -c 'g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off ray-half.cpp -o /tmp/ray-half && /tmp/ray-half'
~~~
It uses the binary64 interval arithmetic of the [variable-tilt estimates](ray-jensen.md), without transcendental evaluations. The test of (3)–(4) uses intervals of length $10^{-5}$ in $h$ from $.229$ to $.771$. If the upper bound on $Q$ is at least $1.5$, take $U$ from that bound. If the first bracket $z$ of (4) has positive upper endpoint, the checker verifies $T z<1$ and
$$
           c h^2(1-Tz)^2>z^2(1-c)^2 U(1-h).
$$
The remaining checks use 100 equal subintervals of $.763\le q\le.769$ and one enclosing interval on $t$, justified by the [bounds on the bare parameters](ray-cuts.md#an-adjacent-entry-estimate).

### Verification of (5)

The bare matrix is a positive mixture of Markov kernels $B_\rho=(\rho^{|m-n|})_{m,n\ge1}$ with $\rho=q^{2j+1}$, $j\ge0$. Write $r=\operatorname{diag}(r_n)$, $k_0=1/(1+2\beta)$. Since $r_1=0$, it suffices to check $r B_q r\preceq k_0 B_q$. Indeed this gives the same bound for each $B_\rho$ by entrywise product with the positive kernel of parameter $\rho/q$, and $L_0^* B_\rho L_0=r B_\rho r$.

By taking adjoints of $B_q^{1/2}r B_q^{-1/2}$ it suffices equivalently to check $k_0 B_q^{-1}-r B_q^{-1} r\succeq0$. Multiplying by $1-q^2$, this is tridiagonal with diagonal $d_1=k_0$, $d_n=(1+q^2)(k_0-r_n^2)$ for $n>1$, off-diagonal $-e_n=-q(k_0-r_n r_{n+1})$. The $e_n$ are positive. For $n\ge22$ the row sum is at least
$$
            (k_0-q^2)(1-q)^2-4(q-r_{21})>0
$$
by $r_n$ increasing to $q$. Thus the tail beginning at $22$, excluding the incoming bond, dominates $e_{21}$ times the first diagonal unit there. The remaining finite test is backward elimination with last diagonal $e_{21}$ and pivots $d_n-e_n^2/\text{next pivot}$, verified positive.

### Verification of (8)

Use
$$
 \begin{split}
   b_j&=\tfrac t2 q^j+z_j,\qquad
   z_j=\tfrac t2(1-q)\sum_{\ell\ge j}\frac{q^{3\ell+1}}{1-q^{2\ell+1}},\\
   q-r_n&=(1-q^2)q^{2n-1}/(1-q^{2n}).
 \end{split}
$$
These $z_j$ refer only to the coefficient calculation. The recursion starts at $j=158$ with $0\le z_{158}\le10^{-50}$ by geometric summation. For $n>m$, $j=n-m$, use
$$
 K_{nm}=\tfrac t2 q^{j-1}(q-r_n)(1-q r_m)
           +(1+r_n r_m)z_j-r_n z_{j-1}-r_m z_{j+1}.
$$
The diagonal is $(1+r_n^2)b_0-2r_n b_1$. For all $j\ge1$ the absolute off-diagonal is at most $3(.456)^{j-1}$. Indeed $z_j\le .7(.456)^j$ by the mixture, with $z_0=b_0-t/2<.7$, and $q-r_n\le q^{2n-1}$. Thus omitting $j>75$ costs less than $10^{-7}$ in $\gamma_n$ by geometric summation. Rows $1$ to $100$ are treated separately. For $n\ge101$ use row $101$ with $q-r_m$ and $q-r_n$ enlarged down to zero throughout, since for every fixed offset they decrease under translation to the right.

For $1\le n\le32$ let $h=J\delta_n$, with entries
$$
 h_j=b_{j+n}-r_n b_{j+n-1}
       =\tfrac t2 q^{j+n-1}(q-r_n)+z_{j+n}-r_n z_{j+n-1}.
$$
Choose a vector $y$ supported on the first four indices. The checker uses a finite solve only to choose its exact binary64 entries. Since $B_+^{-1}\preceq (B^{-1})_+\preceq 2t I$, completing the square gives
$$
             b'_n\le 2y^* h-y^*B_+y+2.6\|h-B_+y\|^2.
$$
Here $B^{-1}$ is the bare column Gram of diagonal $t$ with nonpositive off-diagonal entries. The first inequality follows from the variational formula for the inverse. The checker uses the first $125$ entries for the residual and adds $10^{-23}$ to its squared norm, sufficient since $b_j\le1.3 q^j$, $|y_j|\le2$, and the remaining residual entries have modulus at most $50(.769)^j$.

For $n>32$, $|h_j|\le 2(.769)^{j-1}(.456)^{n-1}$ by the same formulas, so $b'_n\le26(.456)^{2n-2}$. The brace in (8) is at most $14 L^{2n}$ since $1-C-vx>.079$ and $0\le kx\le1$. The remaining sum is below $.001$ by geometric summation using $\gamma_n-\epsilon>.06$. The finite part must be below $.96$ and the run gave a worst upper bound below $.945$. This proves (8).
