# Transporting sharp cut sums from the right

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Keep the hypotheses, notation and price range of [the left transport](ray-half.md), including
$$
 R_i=\sum_{k\le i}1/p_k,\qquad d_i=1/p_i,\qquad \lambda_i=p_iR_i>5/3 .
$$
Assume in addition that $p_i R_j |E_{ij}|$ decays uniformly exponentially in $j-i$ for $i<j$. This holds for $E=X-X^\circ$. Indeed $R_j\asymp1/p_j$ and $|X_{ij}|\lesssim (p_j/p_i)^2$ by [the Green estimates](ray-rigidity.md#entries-seen-from-the-far-right). For the bare $X^\circ$ use $|X^\circ_{ij}|\lesssim q^{2(j-i)}$ and the growth bound below, since $(5/3)q^2<1$.

Define upper triangular arrays, with $E''$ then extended by symmetry with zero diagonal,
$$
 G_{ij}=\sum_{k\ge j}\frac{\sinh(a(j-i))}{\sinh(a(k-i))}E_{ik},
 \qquad E''_{ij}=R_{j-1}E_{ij}-d_j(G_{ij}-E_{ij})\quad (i<j).
$$

**Theorem.** For every $m$,
$$
 \sum_{i\le m<j}\frac{E''_{ij}}{\sinh(a(j-i))}
       =R_m\sum_{i\le m<j}\frac{E_{ij}}{\sinh(a(j-i))}.
$$
With $B$ the bare inverse Gram and $\tau$ the expected central diagonal,
$$
 \boxed{\quad \tau P E'' B E
 \ \ge\ .04\,\mathbb E\sum_{n\ge1}
              p_i R_{i+n-1} G_{i,i+n}^2.\quad}                       \tag{1}
$$
In particular (1) controls the same weighted sum of $E_{i,i+n}^2$ with coefficient $.04/(1+q)^2$, since $E_{ij}=G_{ij}-r_{j-i+1}G_{i,j+1}$, $r_n=\sinh(a(n-1))/\sinh(an)\le q$ and $R$ is increasing. The two transports can be combined by any convex combination, preserving the cut identity and taking the same combination of lower bounds.

The cut identity follows by summing at fixed $i$ since
$E''_{ij}=R_{j-1}G_{ij}-r_{j-i+1} R_j G_{i,j+1}$. The assumed weighted exponential decay holds also for $G$ by monotonicity of $R$ and the bounds on $r_n$. Thus $P E''$ has stationary exponentially decreasing entries in both triangular parts. The same bounds justify all rearrangements below.

## The resistance bound

For $n\ge1$ put
$$
 M_n=\min\left\{(5/2)^n,\ \frac52+\frac92((5/3)^{n-1}-1)\right\},\qquad M_0=1.
$$
Then
$$
                  R_{i+n}\le M_n R_i.                              \tag{2}
$$
For the first bound use $\lambda_i>5/3$. For the second, put $R^w_i=\sum_{k<i}1/w_k$, $Q=w_{i-1}R^w_{i-1}$, $h=1-g_{i-1}$ in the [resistance test](ray-half.md#a-bound-on-the-growth-of-the-resistance). We have $Q>1.5$ and
$$
 h Q>.73.
$$
Indeed if $Q\le .73/h$, substituting this upper bound on $Q$ in (4) there gives a contradiction by the same scalar test as for $\lambda$, verified below. Consequently $d_i\le .763 R^w_{i-1}/.73$ since $p_i\ge h w_{i-1}/.763$. Also the summation giving (3) there shows
$$
 \frac{R^w_i}{R_{i-1}}
 \le \frac{Q+1}{.237(1.841 Q+.77/(1-h))}
 <2.81
$$
using $1-h<.771$ and $Q>1.5$. Since $R^w_{i+1}/R^w_i<5/3$, this gives $d_{i+k}\le 3(5/3)^{k-2}R_i$ for $k\ge2$. Sum these bounds from $R_{i+1}\le 2.5 R_i$ to get (2).

## The two halves of a row

As in [the left transport](ray-half.md#the-two-halves-of-a-row), write $B_+=(b_{|m-n|})_{m,n\ge1}$, $M=(b_{m+n})_{m,n\ge1}$, $(L_0 f)_n=r_{n+1}f_{n+1}$, $D=I-L_0$, $K=D^*B_+D$, $J=MD$. Put
$$
 \begin{aligned}
  g_i(n)&=G_{i,i+n},\qquad h_i(n)=r_{n+1}G_{i-n,i+1},\qquad f_i(n)=G_{i-n,i}-h_i(n),\\
  T_i&=\operatorname{diag}(R_{i+n-1}/R_i)_{n\ge1},\qquad
  \mu_i=\lambda_i-1,\qquad b=\mu_i/\lambda_i \in(.4,1).
 \end{aligned}
$$
At site $i$ the row halves, lower part indexed in reverse order, are
$$
 \begin{array}{c|cc}
       &\text{upper}&\text{lower}\\ \hline
  E    & Dg_i & f_i\\
  E''  & R_i D T_i g_i & R_{i-1}f_i-d_i h_i .
 \end{array}
$$
Suppressing site indices and using $\|u\|_B^2=u^*B_+u$, the pairing in (1) is the expectation of
$$
 \lambda g^* K T_i g+\mu\|f\|_B^2-h^*B_+ f
       +\lambda f^* J(T_i+bI)g-h^*Jg.                                  \tag{3}
$$

We will add $\kappa\|h\|_B^2/\mu$ to (3), $\kappa=.30$, then subtract an upper bound for its expectation. We have $b_0\le t<1.276$ by [the bare singleton formula](lambert.tex#L65-L101), $b_j\le b_1=b_0-t/2\le b_0/2$ for $j\ge1$. Hence
$$
 \begin{aligned}
 \|h\|_B^2
 &\le \frac{1.276}2\left(\sum_n |h_n|^2+
                   \big(\sum_n|h_n|\big)^2\right)\\
 &\le 1.276\cdot.8\,R_{i-1}\sum_{k<i}p_k r_{i+1-k}^2 G_{k,i+1}^2.
 \end{aligned}
$$
In the second step use $d_k<.6R_k\le .6R_{i-1}$ on the first sum, and Cauchy–Schwarz with $\sum_{k<i}d_k=R_{i-1}$ on the second. Since $R_{i-1}/\mu_i=d_i<.6R_i$, stationarity gives
$$
 \mathbb E[\kappa\|h_i\|_B^2/\mu_i]
 \le 1.276\cdot.48\kappa\,\mathbb E\sum_{n\ge1} p_i R_{i+n-1} r_n^2 g_i(n)^2. \tag{4}
$$

## The two square completions

After adding the penalty, minimize in $h$ and divide by $\lambda$. The result is
$$
 g^* K T_i g+b(1-1/(4\kappa))\|f\|_B^2+
 f^*J(T_i+b(1-1/(2\kappa))I)g-
                \frac b{4\kappa}\|Jg\|^2_{B_+^{-1}}.
$$
Minimizing next in $f$ gives $g^* K T_i g$ less
$$
 \frac{\|J(T_i+b(1-1/(2\kappa))I)g\|_{B_+^{-1}}^2}{4b(1-1/(4\kappa))}
         +\frac b{4\kappa}\|Jg\|^2_{B_+^{-1}}.                         \tag{5}
$$
Put $t_n=(T_i)_{nn}$ and $b'_n=\|J\delta_n\|_{B_+^{-1}}^2$. Evaluating (5) on $\delta_n$ and dividing by $t_n$ gives
$$
 b'_n\left(1+\frac{y+1/y-2}{4-1/\kappa}\right),\qquad y=t_n/b.
$$
Here $1\le y\le 2.5 M_{n-1}$ by (2), so we may use the upper endpoint throughout.

Using (2) to bound the off-diagonal entries of the symmetric form in $\sqrt{t_n}g_n$, we have
$$
 g^* K T_i g-1.276\cdot.48\kappa\sum_n t_n r_n^2 g_n^2
   \ge \sum_n \gamma_n t_n g_n^2,
$$
where
$$
 \gamma_n=K_{nn}-\sum_{m\ne n}
   \frac{\sqrt{M_{|m-n|}}+1/\sqrt{M_{|m-n|}}}{2}|K_{nm}|
     -1.276\cdot.48\kappa r_n^2 .
$$
The following are the remaining scalar inequalities,
$$
 \gamma_n>.045,\qquad
 \sum_{n\ge1}\frac{b'_n}{\gamma_n-.04}
   \left(1+\frac{y_n+1/y_n-2}{4-1/\kappa}\right)<1,
 \qquad y_n=2.5 M_{n-1}.                                              \tag{6}
$$
By Cauchy–Schwarz on the columns in (5) the latter expression (5) is at most $\sum_n(\gamma_n-.04)t_n g_n^2$. Restoring $\lambda$ and using (4) proves (1).

## Scalar verification

Run [the checker](ray-right.cpp) alongside [the left transport checker](ray-half.cpp),
~~~sh
leancap-run bash -c 'g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off ray-right.cpp -o /tmp/ray-right && /tmp/ray-right'
~~~
The resistance check is as [there](ray-half.md#verification-of-the-scalar-inequalities) with $Q$ bounded above by $.73/h$. The calculations of $K$, $b'_n$, the $100$ subintervals of $.763\le q\le.769$ and the estimates of the omitted entries and rows for $K$ are also as there, since $M_j\le 1.582^{2j}$. The checker uses upper bounds for $M_j$ and their square roots, checking the latter by squaring. For $n>32$ the parenthesis in (6) is at most $2\cdot 2.5^n$ and $b'_n\le26(.456)^{2n-2}$. Thus the remaining sum is below $.001$ by geometric summation using $\gamma_n-.04>.005$. The checker requires the finite part below $.96$ and gave a worst upper bound below $.625$, with $\gamma_n>.0558$ throughout.
