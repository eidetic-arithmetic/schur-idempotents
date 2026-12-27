# A shunt threshold without a singleton price ceiling

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use the stationary laws and comparison of [the unmarked theorem](ray-pure.md), now allowing shunts. Thus
$$
 L=\sum_i w_i v_i v_i^*+\operatorname{diag} z_i,\quad XPX=L,\quad
 X_{ii}=v_i^*Yv_i=t,\quad z_i(Y_{ii}-t)=0,\qquad
 t_*\le t\le 1.2751590669.
$$
As there, $R_i=\sum_{j<i}1/w_j$, $H_i=\tfrac12\log(R_{i+1}/R_i)$, $h=-\tfrac12\log q$ for the same-price bare reference, $b=B_{00}$ and $g=t-b\in[0,.01)$. Put $\zeta_i=z_iR_i$.

**Theorem.** Every such law satisfies
$$
 .005\,\mathbb E(H_i-h)^2+g\,\mathbb E\zeta_i\ \le\ 2.8\,\mathbb E\zeta_i^2 .              \tag{1}
$$
If $\zeta_i\le g$ almost surely, the law is supported on bare geometric profiles. Both assertions allow arbitrary price fluctuations at the inactive sites.

**Consequence for a single line.** If $\limsup_{i\to-\infty} z_iR_i\le g$, the entire two-sided solution is bare. In fact $z_iR_i$ is continuous under local convergence in ratios with fixed comparison and decay bounds, by uniform convergence of the series defining $p_i R_i$. All backward limits satisfy the bound everywhere. The theorem then puts every invariant law on that compact family at the bare point, so the original solution is bare by [the backward shift argument](ray-pure.md#from-stationary-laws-to-individual-lines). Equivalently every nonbare solution has $z_iR_i>g+\epsilon$ somewhere in every sufficiently long block far enough to the left, for a fixed $\epsilon>0$ depending on the solution. Otherwise centering longer and longer exceptional blocks gives a backward limit whose shift closure satisfies the bound $g$, forcing the bare point into the backward limit set.

## The change in the shared trial

Use $Z$ for the unshunted part of $R^{1/2}LR^{1/2}$ and $M=Z^{-1}$, with entries (1) of [the unmarked theorem](ray-pure.md#the-shared-trial). Keep $G,G_0,V,U,D,T,C$ as there. Write $Z'=Z+\zeta$ for the full matrix, using diagonal notation, and $M'=(Z')^{-1}$.

We have $G^* Z'G=RP$ and $\tau RP=\mathbb E[w(H_i)+\zeta_i]$ by [the tilted covariance](ray-pair.md#varying-the-resistance-scale-along-the-line). Use the trial $Z'+D+\Phi$ with the diagonal $\Phi$ to be specified. The right side of [the shared lower bound (3)](ray-pure.md#the-shared-trial) acquires exactly
$$
 (t-U_0)\mathbb E\zeta_i+\tau (M-M')(D+\Phi)U(D+\Phi)^*.
$$
Indeed $2\tau\zeta G^*=2t\,\mathbb E\zeta_i$ by complementarity.

Set $N=U-\operatorname{sym}G_0$, $L_0=G_0-U$ and $F=D+\Phi$. The factorization
$$
 M-M'=M\sqrt\zeta(I+\sqrt\zeta M\sqrt\zeta)^{-1}\sqrt\zeta M
$$
and completion of the square give a lower bound on the trace term of
$$
 2\tau\zeta M_0 D U F^* M-\tau\zeta N-\tau\zeta M\zeta N.
$$
Use the trial $\sqrt\zeta M_0 D U^{1/2}$ for the inverse in the factorization, with $M_0 C M_0=N$. Since $M_0 C=-\operatorname{sym} T$ and $M_0 T=L_0$, the total increment is at least
$$
       g\mathbb E\zeta_i-\tau\zeta M\zeta N
       -\tau\zeta(M-M_0)(T+T^*)+2\tau\zeta M\Phi L_0^*.                 \tag{2}
$$

## A signed diagonal estimate

Let $E=Y-B$ and $u_i=Y_{ii}-b$. For bounded stationary $-.12\le d_i\le.054$ we use
$$
 \omega\tau A E X E A \ge \mathbb E[d_i u_i-\Psi(d_i)],                  \tag{3}
$$
where $a=.145$, $c_*=1.34/3.14$, $P_*(s)=3.71-40s$ and
$$
 \Psi(s)=
 \begin{cases}
 a s^2,&s\le0,\\
 c_*s^2/P_*(s)+\dfrac{.12}{18\cdot3.14}
 \left(1-\sqrt{a P_*(s)/c_*}\right)_+^2,&s>0.
 \end{cases}
$$

Within this section use the notation of [the diagonal calculation](ray-diagonal.md#a-dual-trace-inequality), including $K,P,\kappa,p,J$ there. We will check
$$
 B^2+(k-1)B\Lambda B\preceq49 I,\quad
 (K^* B K)_{00}\le\sum_j c_j d_j^2,
 \quad c_j\ge0,\quad\sum_j c_j\le1.34,\quad 18 c_j\le p_j,               \tag{4}
$$
where $p$ is the impulse for $\kappa$, $k=\sum p_j<40$. The proof there of $BK\preceq .40P$ works unchanged with $.054$ since $.054(49-.60\cdot38.9)<.40\cdot3.71$ and $P\succeq1.55 I$. Thus (3) follows if $\tau P^{-1}K^* B K\le3.14\,\mathbb E\Psi(d_i)$, using $3.14<(1+\sqrt{.60})^2$.

Write $d^+=\max(d,0),d^-=\max(-d,0)$ and
$$
 b'=\sum p_j d_j^+,\qquad u'=\sum c_j(d_j^+)^2,\qquad v'=\sum c_j(d_j^-)^2.
$$
Then $P_{00}\ge3.71-b'+18 v'/.12$. The positive contribution $u'/P_{00}$ has expectation at most
$$
                1.34\,\mathbb E\frac{(d_i^+)^2}{3.71-40d_i^+}.
$$
To see this first replace the denominator by $3.71-b'$. Expand its reciprocal geometrically and bound products of nonnegative increasing functions by using a common argument, as in [the rearrangement bound](ray-pure.md#products-of-decreasing-functions).

For the remaining contribution use
$$
 \frac{v'}{P_{00}}\le
 \frac a{c_*}v'+\frac{.12}{18}\left(1-\sqrt{a(3.71-b')/c_*}\right)_+^2 .
$$
Indeed subtract the first term from $v'/(3.71-b'+18v'/.12)$ and maximize over $v'\ge0$. The last function of $b'$ is increasing convex, so its expectation is bounded above by replacing $b'$ with $40d_i^+$ by Jensen. This proves (3).

## Scalar reduction with shunts

Take the same $z(x),v(x)$ as in [the unmarked expansion](ray-pure.md#the-shared-trial) and put
$$
 d(x)=\min(.054,-v(x)),\qquad f(x)=\tfrac12(-v(x)-.054)_+.
$$
Use $d_i,\Phi_i$ equal to the averages of $d,f$ over $H_{i-1},H_i$, respectively.
The checker verifies $v(x)\le.12$ and $f(x)\le.042$ on $0<x\le.25$. Since $\Psi(s)-.11 s^2$ is convex, averaging its two arguments leaves a saving of $.11(d(H_i)-d(H_{i-1}))^2/4$. Repeat [the unmarked scalar reduction](ray-pure.md#eliminating-the-singleton-prices) with (3), using $1.03$ in place of $.83$ since
$$
                2.04\cdot.238+(1.02\cdot.238)^2/.11<1.03.
$$
Consequently zero bounds from above the sum of (2) and $\mathbb E S(H_i)$, using (6) of that proof in
$$
 S(x)=z(x)-z'(h)(x-h)-\Psi(d(x))-\mathcal C(x)
      -2f(x)\mathcal T(x)-f(x)^2(\mathcal U(x)+\gamma+1.03).
$$

For $x>0$, put $W=e^{-x}, W_*=e^{-h}$, $a_n=T_n+T_{-n}$ and
$$
\begin{aligned}
 J(x)&=\sum_{n\in\mathbb Z}(N_n)_+ W^{|n|},\\
 K_-(x)&=2\sum_{n\ge1}(a_n)_+(W^n-W_*^n)_+
             +2f(x)\sum_{n\in\mathbb Z}(-(L_0)_n)_+ W^{|n|},\\
 K_+(x)&=2(x-h)_+\sum_{n\ge1}(-a_n)_+ n W_*^n .
\end{aligned}
$$
Use $\mathbb E_-$ for expectation under the coupling of $\zeta$ with $x=H_i$ in opposite order and $\mathbb E_+$ in the same order. These couplings take the quantile functions of the two marginal laws at $u,1-u$ or $u,u$, with $u$ uniform on $(0,1)$.
Then
$$
 0\ge\mathbb E S(H_i)+g\mathbb E\zeta_i
     -\mathbb E_-[J(x)\zeta^2+K_-(x)\zeta]
     -\mathbb E_+[K_+(x)\zeta].                                      \tag{5}
$$
Indeed use rearrangement on the nonnegative factors after dropping adverse coefficients in $\tau\zeta M\zeta N$ and $-2\tau\zeta M\Phi L_0^*$. For a factor $\Phi_j$, expand the average into the two terms $f(H_{j-1})/2,f(H_j)/2$ before making this comparison. All slopes have the same marginal by stationarity, including those outside the path from $i$ to $j$, and both shunts in a product $\zeta_i\zeta_j$ have the same marginal. The factors are increasing in shunts and decreasing in slopes. The level-set argument works for different marginal laws because the displayed couplings still nest all the relevant upper level sets. In $\tau\zeta(M-M_0)(T+T^*)$ use the same comparison for $a_n>0$, dropping negative differences only after coupling. For $a_n<0$, the tangent bound gives
$$
 W_*^n-M_{i,i+n}\le W_*^n\sum_{j=i}^{i+n-1}(H_j-h)_+ .
$$
Use the same-order coupling, since this time the terms increase with both arguments.

### Two scalar checks

The checker gives $J(x)<.75$ and the following inequalities, with $\Delta=x-h$:
$$
\begin{array}{ll}
 x<h:& S(x)\ge.005\Delta^2+K_-(x)^2/[4(2.5-J(x))],\\
 x>h:& S(x)\ge.005\Delta^2+K_+(x)^2/1.2 .
\end{array}                                                         \tag{6}
$$
Apply these bounds on the corresponding half-intervals under the respective couplings in (5), and complete squares. On $x\ge h$ under $\mathbb E_-$ use $J(x)\zeta^2\le2.5\zeta^2$. This gives (1), since the positive-side square costs $.3\zeta^2$.

The second check, valid for all $0\le y\le.01$, gives
$$
\begin{array}{ll}
 x<h:& S(x)\ge.001\Delta^2+K_-(x)y-(.93-J(x))y^2,\\
 x>h:& S(x)\ge.001\Delta^2+K_+(x)y-.06 y^2 .
\end{array}                                                         \tag{7}
$$
If $\zeta\le g$, use (7) at $y=\zeta$ and (5). Since $J<.93$ and $K_-(x)=0$ on $x\ge h$, this gives
$$
         .001\,\mathbb E\Delta^2+.01g\,\mathbb E\zeta\le0.
$$
Thus all slopes equal $h$ and every shunt vanishes. The conclusion follows from [the unmarked theorem](ray-pure.md).

## Verification details

Use [the checker](ray-charge.cpp) with [the base source](ray-pure.cpp) alongside.

~~~sh
leancap-run g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off ray-charge.cpp -o /tmp/ray-charge
leancap-run /tmp/ray-charge
~~~

It prints

~~~text
checked 128 operator intervals, upper bound 1.32996
checked 32 by 600, margin 0.0023152
~~~

The long double arithmetic, comparisons, Taylor estimates and reference coefficients are as in [the shared trial check](ray-pure.md#scalar-verification).

### The two bounds (4)

Divide $.763\le q\le .769$ into 128 equal parts. Use the bare series through $j=344$ with errors below $10^{-27}$ in $B_n$ and the sum for $t^2$, by the geometric bounds of [the diagonal check](ray-diagonal.md#the-operator-calculations).

Write $\xi$ for the symbol of $A$, $y=2-2\cos\theta$ and $a_n'=(A^2)_{0n}$. The checker bounds $a_n'$ for $n=1,\ldots,64$ by using convolution over $|j|\le105$ with error below $10^{-30}$, by $|A_j|\le1.28q^{2|j|}$. This also gives $|a_n'|\le1.64(n+3)q^{2n}$ at $n\ge1$, by separating $0\le j\le n$ and the two tails. Using $a_n'>0$ for $n\ge2$ as in [the homogeneous comparison](ray-pair.md#positivity-for-the-homogeneous-comparison), we get
$$
 \xi(\theta)^2\ge
 \xi(0)^2-a_1'y-\sum_{n=2}^{64}a_n'\min(4,n^2 y)-10^{-10}.
$$
The subtracted tail allowance exceeds $4\sum_{n>64}|a_n'|$. Check this piecewise linear bound above $(1+39y)/49$ at $y=4/j^2$ for $1\le j\le64$, using $\xi(0)=t(1-q)/(1+q)$. At $y=0$ use $\xi(0)>.165$. This proves the first part of (4).

For the second, use the single-site formula $J$ of [the diagonal calculation](ray-diagonal.md#a-single-site-and-the-two-operator-estimates). Write $V_{lj}=J_{l-j,-j}$, $G'=V^* B V$. In particular $K_{l0}=\sum_j V_{lj}d_j$, so one can take $c_j=\sum_k |G'_{jk}|$ by $2|d_j d_k|\le d_j^2+d_k^2$.

By that same single-site estimate and $B_j\le1.28q^{|j|}$ we have
$$
 c_j\le20.48 q^{|j|}\sum_{h,l,k}
       q^{2|h-j|+|h-l|+2|l-k|+|k|}.
$$
For fixed $l$ the sum over $k$ of the last two factors is at most $8q^{|l|}$ since $\sum q^{|k|}<8$. Now $\sum_l q^{|h-l|+|l|}\le q^{|h|}(|h|+4)$, so $c_j\le164(8|j|+62)q^{2|j|}$, using $\sum |k|q^{|k|}<30$. For $|j|>54$ this is below $.1q^{|j|}$ and hence $p_j/18$, and the sum there is below $.00001$.

For $|j|\le54$ use the square $|h|,|l|,|k|\le86$ to compute $c_j$ by matrix multiplication and add $.001 q^{|j|}$ for the omitted terms. Indeed after dividing by $20.48 q^{|j|}$, terms with $|h|>86$ cost at most $64\cdot 2 q^{66}/(1-q^2)$ by summing in $k,l$ first. For $|l|>86$ or $|k|>86$ the cost in each case is at most $32\cdot 2 q^{87}/(1-q)$, by $\sum q^{2|h|}<4$ and the preceding estimates. All bounds are symmetric in $j$. This proves (4).

### The scalar checks (6) and (7)

Use the $32$ reference intervals of [the shared trial](ray-pure.md#reference-functions) and $600$ equal subintervals of $0<x\le .25$. Divide both inequalities by $\Delta^2$. The code uses the divided expression for $S$ there with the substitutions above for $d,f,\Psi$ and the nearest coefficient. The additional positive-part square in $\Psi$ is identically zero near $\Delta=0$, and the denominator is checked positive whenever it is used. For intervals meeting both sides of zero, the positive-$\Delta$ computation adds the positive part of the change to the quadratic $a(d/\Delta)^2$.

For $J,K_-,K_+$ take the bare sums for $B_n$ through $190$ as lower bounds. The additional tails beyond distance $190$ in $J$, the sum multiplying $2f$, and $K_\pm/|\Delta|$ before adding the $f$ term cost less than $10^{-6}$ each, using $(- (L_0)_n)_+,(N_n)_+\le U_n\le53\cdot1.19^{-|n|}$ and $|T_n|\le1000\cdot1.19^{-|n|}$. In the divided difference of the exponentials use that
$$
        \frac{e^{-nx}-e^{-nh}}{n(h-x)}
                     =\int_0^1 e^{-n[(1-u)h+ux]}\,du
$$
is largest at the two lower endpoints. Use the fraction there if $n(h-x)>.01$, and the endpoint trapezoid upper bound otherwise. Finally in (7) maximize $A\theta-B\theta^2$ for $\theta=y/|\Delta|$ with $0\le\theta\le.01/|\Delta|$, taking the upper endpoint of $A$, lower endpoint of $B$ and lower bound on $|\Delta|$. Zero as that last bound allows the unrestricted maximum.
