# A variable-weight criterion for transporting cuts

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use the stationary setting and notation of [the left transport](ray-half.md). In particular we assume the [uniform forward decay](ray-rigidity.md#two-sided-profiles) $p_{i+k}\le M\rho^k p_i$ for $k\ge0$ with $\rho<1$, so $p_{i-k}\to\infty$ for fixed $i$. Here the weights $R_i>0$ are arbitrary with $p_iR_i$ stationary and uniformly bounded above and below away from zero. Write
$$
  H_i=R_i/R_{i-1},\qquad C_i=\sqrt{H_i}+1/\sqrt{H_i}-2 .
$$
Use the same $E'$ as there, with $d_i=R_i-R_{i-1}$ of either sign. In particular the sharp cut sums still acquire factors $R_m$. Use $s^{-1}\le H_i\le s$ with any row of this table,
$$
\begin{array}{c|ccc|cc}
 s&A_0&D_0&F_0&T&m\\ \hline
 1.7&.172&.008&.031&.29&2.6\\
 2&.19&.015&.045&.28&2.1\\
 2.5&.24&.032&.076&.26&1.5
\end{array}
$$
Assume $p_i R_j |E_{ij}|$ decays uniformly exponentially for $i<j$, as it does for $E=X-X^\circ$ by [the right transport estimates](ray-right.md).

**Theorem.** Suppose for some $\epsilon>0$ there are stationary scalars $0\le t_i<1-A_0-\epsilon$ satisfying
$$
 \frac{1.68\,p_{i-1} t_{i-1}}{p_i}
 \ \ge\ t_i+(1+D_0)C_i+
               \frac{(t_i+C_i/2+F_0\sqrt{C_i})^2}{1-A_0-\epsilon-t_i}.
                                                                        \tag{1}
$$
Define
$$
 G_{ij}=\sum_{k\le i}\frac{\sinh(a(j-i))}{\sinh(a(j-k))}E_{kj},
 \qquad g_i(n)=\sqrt{R_i}G_{i,i+n},\qquad u_i=g_i-L_0 g_{i-1}.
$$
Here $(L_0 f)_n=r_{n+1} f_{n+1}$, $r_n=\sinh(a(n-1))/\sinh(an)$ on indices $n\ge1$. Then
$$
                \tau P E' B E\ \ge\ \epsilon\,\mathbb E[p_i\|u_i\|_B^2]. \tag{2}
$$
In particular the pairing is strictly positive unless $E$ vanishes almost surely.

**Corollary.** For increasing $R$, a sufficient condition for (2) with $\epsilon=.10$ is
$$
                p_i(R_i-R_{i-1})\le m\inf_j p_jR_j\quad\text{for all }i.
                                                                        \tag{3}
$$
Thus, for example, with $H_i\le2$ one can have $p_i(R_i-R_{i-1})$ as large as $2.1$ times the smallest $p_jR_j$.

## Proof

Use $B_+,M,D=I-L_0,K=D^*B_+D,J=MD$ and the norm $\|\cdot\|_B$ from [the two halves of a row](ray-half.md#the-two-halves-of-a-row). Put
$$
 h_i=L_0g_{i-1},\qquad f_i(n)=\sqrt{R_{i-n}}G_{i-n,i},\qquad
                 T_i=\operatorname{diag}(R_{i-n})_{n\ge1}.
$$
All row expressions after multiplication by $p_i$ are stationary. In particular $\sqrt{p_i}g_i$, $\sqrt{p_i}h_i$ and $\sqrt{p_i}f_i$ are uniformly bounded and exponentially decreasing in the half-line index. For $f_i$ this uses $p_iR_{i-n}\lesssim p_i/p_{i-n}$. Thus the estimates below can first be made on finite rows by truncating the arrays and then passed to the limit. The original $E'$ satisfies $|E'_{ij}|\lesssim R_i\rho^{j-i}$ on $i<j$ for some $\rho<1$ by the formula for the transport. When expanding the right halves in $G$, use also the exponential decay of $p_iR_j |G_{ij}|$, which follows by summing the assumed bound at $k\le i$ with the extra factor $p_i/p_k$.

For a fixed site suppress the index $i$ on $g,h,f,u$. The two halves, with lower part indexed in reverse, are
$$
 \begin{array}{c|cc}
     &\text{upper}&\text{lower}\\ \hline
 E   & R_i^{-1/2}g-R_{i-1}^{-1/2}h & D T_i^{-1/2} f\\
 E'  & R_i^{1/2}g-R_{i-1}^{1/2}h & D T_i^{1/2} f .
 \end{array}
$$
The upper pairing is $\|u\|_B^2-C_i\langle g,h\rangle_B$. For the lower pairing put
$$
 a_n=\cosh(\tfrac n2\log s),\qquad b'_n=\|J\delta_n\|^2_{B_+^{-1}},\qquad
 \gamma_n=K_{nn}-\sum_{l\ne n}a_{|l-n|}|K_{nl}|.
$$
Since ratios of diagonal entries of $T_i$ are bounded by $s^{|n-l|}$, the lower pairing is at least $\sum_n\gamma_n f_n^2$, by taking the symmetric part. The cross terms equal
$$
 2\sum_n f_n\left\langle J\delta_n,
           c_n u+(c_n-c'_n)h\right\rangle,\qquad
 c_n=\cosh\left(\tfrac12\log\frac{R_i}{R_{i-n}}\right),\quad
 c'_n=\cosh\left(\tfrac12\log\frac{R_{i-1}}{R_{i-n}}\right).
$$
Thus $c_n\le a_n$ and $|c_n-c'_n|\le\sqrt{C_i}\,d'_n$ with
$d'_n=\sinh(\tfrac{2n-1}4\log s)$ by the difference formula.

We use the following scalar and operator bounds, checked below,
$$
 \begin{split}
 \gamma_n&>.06,\qquad 1.68\|L_0 f\|_B^2\le\|f\|_B^2,\\
 \sum_n \frac{b'_n}{\gamma_n}\big(a_n^2,(d'_n)^2,a_nd'_n\big)
      &\le(A_0,D_0,F_0).
 \end{split}                                                           \tag{4}
$$
Apply Cauchy–Schwarz in the $B_+$ metric to each cross term and complete the squares in the $f_n$. Altogether the unweighted row pairing is bounded below by
$$
 (1-A_0)\|u\|_B^2-2(C_i/2+F_0\sqrt{C_i})\|u\|_B\|h\|_B
                       -(1+D_0)C_i\|h\|_B^2.
$$
From this subtract
$$
 t_i\|u+h\|_B^2-1.68\frac{p_{i-1}t_{i-1}}{p_i}\|h\|_B^2.
$$
The weighted expectation of the subtracted term is nonnegative by (4) and stationarity. Completing the square in $\|u\|_B$ now gives (2) by (1). If $u_i=0$ at every site, iteration gives $g_i=L_0^k g_{i-k}$, which tends to zero since $R_{i-k}\lesssim 1/p_{i-k}\to0$. Thus $G$, and hence $E$, vanish.

For the corollary choose $t_i=T\inf_j(p_j R_j)/(p_i R_i)$. Then $T(1-1/H_i)/m\le t_i\le T$. The left side of (1) is $1.68 H_i t_i$. After clearing the positive denominator the inequality is concave quadratic in $t_i$, so the two endpoints suffice, as checked below.

## Verification

Run [the checker](ray-flex.cpp) alongside [the left transport checker](ray-half.cpp),
~~~sh
leancap-run bash -c 'g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off ray-flex.cpp -o /tmp/ray-flex && /tmp/ray-flex'
~~~
It uses the same interval arithmetic and inputs as [the earlier check](ray-half.md#verification-of-the-scalar-inequalities), with $300$ subintervals of $.763\le q\le.769$. The estimates of $K$, $b'_n$ and the tails for $K$ are unchanged since $s\le2.5<1.582^2$. The fourth root of $s$ is bounded above by two square roots with upper bounds checked by squaring, and used for the increasing $a_n,d'_n$. For $n>32$, $\max(a_n,d'_n)^2\le2.5^n$ and $b'_n\le26(.456)^{2n-2}$ give a geometric remainder smaller than $10^{-5}$ in all three sums. For the corollary test the endpoints with intervals of length $10^{-4}$ in $v=\sqrt{H_i}\in[1,\sqrt s]$. Use $C_i=(v-1)^2/v$. For the lower endpoint divide by $v-1$ before testing, the case $v=1$ there being equality.

For the improved contraction in (4) put $r=\operatorname{diag}(r_n)$ and $U=q^2 B_+-r B_+r$. The entries of $U$ are nonnegative and at most $2.6 q^{i+j}$, since $q-r_i\le q^{2i-1}$ and $b_j\le1.3 q^j$. Truncation to the first $48$ indices costs at most $5.2 q^{50}/(1-q^2)<10^{-4}$ in operator norm by summing the two rank one majorants. For this truncation choose a real lower triangular matrix $Z$ by Cholesky applied to the midpoint estimates plus $.00008 I$. Its computed binary64 entries may be arbitrary, since we verify by intervals that every absolute row sum of the difference $U-Z Z^*$ on this block is less than $.0008$. Thus $U\succeq-.0009 I$. Since $B_+^{-1}\preceq2.6I$ and $(1/1.68-q^2)/2.6>.0009$, this proves the contraction by $L_0^* B_+ L_0=r B_+r$.
