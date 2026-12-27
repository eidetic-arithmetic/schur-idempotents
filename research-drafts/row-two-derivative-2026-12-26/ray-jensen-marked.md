# Convexity below the mean-slope transition

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

This extends [the variable tilt theorem](ray-jensen.md) through the entire remaining range needed for translated profiles. We first verify that range without any constant ratio hypothesis.

## Tilt by the resistance of the weighted incidence path

Use a stationary law of the translated profiles in [Theorem 2](ray-jensen.md#a-consequence-for-arbitrary-translated-mass-profiles) but omit the lower bound on its rate of decay. Write $2h=\mathbb E\log(p_i/p_{i+1})$.

**Lemma.** Then $t\le T_2\cosh(h/2)$, so $h>.0204$.

**Proof.** Use the coisometry $U$ and signed incidence matrix $V$ from the [periodic tilt argument](ray-periods.md#the-finite-parameter-box). The symmetric dilation of $V\circ U$ has norm at most $T_2$. Its nonzero entries connect each edge to its two columns and each positive shunt to its column. On these vertices let $x_j$ be the square root of the mass, so the dilation sends $x$ to $t x$ entrywise. Its entries on these bonds are $t a_{jk}/(x_jx_k)$, with
$$
 a_{jk}=w_i g_i,\quad w_i(1-g_i),\quad z_i,
$$
respectively for the left column on edge $i$, the right column and the shunt. In particular $x_j^2=\sum_{k\sim j}a_{jk}$.

On the alternating chain of columns and edges put $r_j$ equal to the sum of $1/a_{k,k+1}$ on bonds strictly to the left, including the one entering $j$. At a shunt copy its column value. The adjacent bounds and exponential decay give $r_j\asymp1/p_i$ throughout cell $i$. The positive increments $\alpha_{jk}=\log(r_k/r_j)$ over the two forward bonds of a cell have sum of means $2h$ by stationarity of $p_i r_j$.

Apply the norm bound to $x_j\sqrt{r_j}$ on a long interval and take expected values per cell. The omitted boundary terms are bounded independently of the length. The mean squared norm per cell satisfies
$$
 M=\mathbb E\sum_j r_j x_j^2
   =\mathbb E\sum_{jk} a_{jk}(r_j+r_k)
   \ge\mathbb E\sum_{jk\text{ on chain}}\coth(\alpha_{jk}/2)
   \ge 2\coth(h/2).
$$
Here each vertex or bond is counted once, with sums per cell. The defect of the quadratic form from $tM$ yields
$$
 (t-T_2)M\le t\,\mathbb E\sum_{jk} a_{jk}(\sqrt{r_j}-\sqrt{r_k})^2
 =t\,\mathbb E\sum_{jk\text{ on chain}}\tanh(\alpha_{jk}/4)
 \le 2t\tanh(h/4).
$$
These give the claimed bound using $1-\tanh(h/4)\tanh(h/2)=\operatorname{sech}(h/2)$. Use $T_2<1.274999$ and $t_*>1.275074$ for the numerical conclusion. $\square$

## Marked comparison

Return to arbitrary stationary Grams and slopes as in [Theorem 1](ray-jensen.md#a-variable-tilt-theorem), with the new range $.0204\le h<h_*=-\frac12\log q_*$. Use the [marked solution and weight](ray-edge.md#choosing-the-positive-weight) for $q=e^{-2h}$, with Grams $A,B=A^{-1}$ and common price $c<t_*$. Thus, for $u=2-2\cos\theta$, $x$ the symbol of $A$, $Q_n=e^{nh}A_n$, $\mathcal U$ the multiplier by $\operatorname{sech}(nh)$ and $M=1+z$ the comparison mass, we have
$$
 |Q|^2=\frac{\mathcal U u+z}{M},\qquad
 \lambda=\frac{f_0}{f_0-f_1}\in(0,1),\qquad
 Z=\frac{\mathcal U(x+\lambda u/x)}{2|Q|^2}.
$$
Write $G=B\Lambda B$, with $\Lambda$ the unit edge Laplacian, and $W_n=e^{nh}(QZ)_n$. The [tilt identities](ray-edge.md#two-weighted-trace-comparisons) give
$$
 W_n+W_{-n}=(I+\lambda G)_n,\qquad
 \tau Q Z Q^*=Z_0=m_0=\frac{1+\lambda}{2}c,\qquad
 Z_1=\tfrac12m_0\cosh h,
$$
where $Z_0,Z_1$ here are coefficients. Indeed the zeroth coefficient is $m_0$ by the choice of $\lambda$, and the first follows by expanding the trace with $|Q|^2$.

**Theorem 3.** We have
$$
 \tau S Z S^*\ge m_0+(1-\lambda)(t-c)+.001\,\operatorname{Var}(H_i).   \tag{11}
$$

**Consequence.** For translated profiles as in the lemma, use $H_i=\frac12\log(R_{i+1}/R_i)$, $D_i=p_iR_i$ with $R_i=\sum_{k<i}1/w_k$ and $F_i=(S Z S^*)_{ii}$. If $h<h_*$ then
$$
 -\operatorname{Cov}(D_i,F_i)\ge
 (\mathbb E D_i)\big[(1-\lambda)(t-c)+.001\,\operatorname{Var}(H_i)\big]>0 .
$$
Indeed the computation in [Theorem 2](ray-jensen.md#a-consequence-for-arbitrary-translated-mass-profiles) gives
$$
 \mathbb E[D_i(F_i-m_0)]=m_0\,\mathbb E[\omega(H_i)-\cosh(h)\chi(H_i)]\le0.
$$
Together with that theorem, this shows that $D_i$ constant on each profile forces bare geometric masses almost surely, with **no restriction on the mean decay**. Condition on the invariant value of $D_i$ to apply the two tests.

## Proof of Theorem 3

First we need $Z\ge m=.24(1+\lambda)$, interpreting $.24$ as binary64. To prove it, $x$ is increasing concave in $u$. Here are details. Put $r=e^{-h}$ and use the [one-sided coefficients](ray-edge.md#checking-the-spread-lemma) $a_j,b_j$ in (19). For $j\ge1$, $-a_j$ is a positive mixture of geometric sequences in $j$. Indeed
$$
 -a_j=C(\beta r^3)^j\prod_{k\ge0}
                   \frac{1-q^{2j+2+2k}}{1-q^{2j-1+2k}},
$$
with $C>0$ by the recurrence, and each quotient expands in nonnegative powers of $q^{2j}$. Thus $-A_n=-\kappa\sum_{j\ge0}a_j a_{j+n}$ for $n\ge1$ is also a positive mixture of $s^n$ with $0<s\le\beta r^3$. Each weight is multiplied by $\kappa\sum a_j s^j>0$ by the factor formula. All series converge absolutely. Now $\sum_{n\in\mathbb Z}s^{|n|}e^{in\theta}=(1-s^2)/((1-s)^2+s u)$ is decreasing convex in $u$, proving the assertion about $x$.

By the factor formula $x(0)\ge\kappa(1-\beta)>.12$. The check below gives $1.96<x(\pi)<2.04$ and $z<.03$. Thus
$$
 x+\lambda u/x\ge .12(1-u/4)+1.96u/4+\lambda u/2.04\ge 2m(u+z)/M.
$$
It suffices to check the endpoints $u=0,4$ for the last inequality. Apply $\mathcal U$, which preserves positivity.

For the edge multiplier take a fixed symmetric probability $b^\star$ supported on $[-110,110]$. For $|j|\le110$ its entries are proportional to $\sum_{k=|j|}^{160}Q_*^k/(1-Q_*^{2k+1})$, with $Q_*$ the binary64 number $.768$. Put
$$
 \beta_i'=\sum_k b^\star_k H_{i+k}/h,\qquad
 G^{\beta'}=\sum_i\beta_i' B v_i v_i^* B.
$$
To measure the failure of the bare Cauchy identity define
$$
 v(k)=B_k-B_{k+1},\quad u_n(k)=v(k)v(k-n),\quad L_n=-\lambda G_n,
 \qquad
 a_n'(k)=\frac\lambda h (b^\star*u_n)(k)
                   +\frac{L_n}{nh}\mathbf 1_{0\le k<n}.
$$
Here $v_i$ still denotes the edge vector. For $j=i+n$, $n>0$, we obtain
$$
 \lambda G^{\beta'}_{ij}=-L_n\frac{\eta_{ij}}{nh}+\epsilon_{i,n},\qquad
 \epsilon_{i,n}=\sum_k a_n'(k)(H_{i+k}-h),
$$
by multiplying out the edge sum. In particular $w_n'=\sum|a_n'(k)|$ gives $\mathbb E\epsilon_{i,n}^2\le (w_n')^2\operatorname{Var}(H_i)$.

Use (7) and (9) of the [bare comparison](ray-jensen.md#the-comparison-at-each-distance) with **unnormalized** entries
$$
 x=-A_n,\qquad y=-X_{ij},\qquad L=L_n,\qquad V=W_{-n}
$$
and the new $m$. All other definitions in those two equations are unchanged. Expanding as in (8), the constant-price term is $(1-\lambda)(t-c)$ and the remaining sum per pair is $f_n+2(y-x)\epsilon_{i,n}$. The nonnegative remainders are the diagonal cost $m(t-c)^2$ and $\lambda\,\mathbb E[\beta_i'\|X^{1/2}(Y-B)v_i\|^2]$. In fact $\beta_i'$ has mean one, and replacing $\lambda G$ by $\lambda G^{\beta'}$ in the linear term contributes exactly the correction above and the $-2L(d/a)(y-x)$ term of (7). Absolute convergence follows as in (8) since all marked symbols here have exponentially summable coefficients.

In the notation of (9), $y-x=e^{-\eta}(ye^\eta-xe^a)-xd F(-d)$. Completing the square with the extra term now gives
$$
 f_n+2(y-x)\epsilon_{i,n}\ \ge\
 \gamma_n d^2-2\xi_n d\epsilon_{i,n}-\frac{\epsilon_{i,n}^2}{2m},
 \qquad
 \xi_n=xF(-d)+e^{-\eta}\frac{m x T R+P_1}{m(1+R^2)} .
$$
Use $R/(1+R^2)\le1/2$ for the last cost. By Cauchy–Schwarz, the following scalar test therefore proves (11), where the two bounds $\gamma_n^-\le\gamma_n$ and $\xi_n^+\ge|\xi_n|$ cover $0\le\eta\le n\log4$:
$$
 \gamma_1^-+\sum_{n\ge2} n^2\min(0,\gamma_n^-)
   -\sum_{n\ge1}\left(2n w_n'\xi_n^++\frac{(w_n')^2}{2m}\right)>.001.    \tag{12}
$$

## Checking (12)

Use the [interval checker](ray-jensen-marked.cpp).

~~~sh
leancap-run g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off ray-jensen-marked.cpp -o /tmp/ray-jensen-marked
leancap-run /tmp/ray-jensen-marked
~~~

It prints

~~~text
1395 boxes, 120 directional intervals, worst 0.00380614
~~~

The arithmetic, exponential and entire functions use the [bare scalar check](ray-jensen.md#checking-the-scalar-inequality). For the root $\beta$, one-sided factors $a_j,b_j$, $c,\kappa,M,f_0,f_1$ use the [marked comparison formulas](ray-edge.md#checking-the-marked-comparison), extending the sums through $j=736$. Here $h$ is checked on the enlarged interval $[.020,.13196]$. We use monotonicity of $\beta$ and $M=(\beta+1/\beta)/\cosh(h)-1$ to enclose them from the endpoints. This remains valid on the slightly enlarged interval even beyond $h_*$, because the [root proof](lambert.tex#L385-L407) shows strict monotonicity of the coefficient ratio in each variable without requiring $\beta<r$. The bisection routine verifies existence throughout by testing signs at endpoints. We intersect $\lambda$ with $[0,1]$ since the required $h$ range ends at $h_*$. The sample $x(\pi)=\kappa(\sum(-1)^j a_j)^2$ uses $j\le140$ with error $10^{-7}$ inside the square, by $|a_j|\le .877^j$.

Write $\delta=\beta r<.861$. We have $.767<q<.961$, $.855<\beta<.877$, $1<\kappa<2$ and
$$
 |a_j|\le q^{-1}(\delta q)^j,\qquad |b_j|\le\delta^j,\qquad
 |A_j|\le15(\delta q)^j,\qquad 0\le v(j)\le B_j\le5\delta^j\qquad(j\ge0).
$$
For $A_n=\kappa\sum a_j a_{j+n}$, $B_n=\kappa^{-1}\sum b_j b_{j+n}$ and $v(n)=\kappa^{-1}\sum b_j(b_{j+n}-b_{j+n+1})$, use $0\le j\le140$ with error $10^{-16}(.861)^n$ by summing the geometric tails. To compute $V$, write
$$
 U_j=\frac{A_j+\lambda(v(j)-v(j-1))}{1+q^j},\qquad
 V=U_0 B_n+\sum_{j\ge1} U_j(B_{n+j}+q^j B_{|n-j|}).
$$
Indeed $QZ=\mathcal U(x+\lambda u/x)/(2Q^*)$, and $(Q^*)^{-1}$ has coefficients $r^j B_j$ at signed indices $j$. Use $U_0=m_0$ and $|U_j|\le30\delta^j$. Truncating after $n+115$ costs below $2000(.861)^{n+230}$ by the geometric sum. The same bound on $U_j$ gives $|V|\le500(n+5)\delta^n$.

For $G_n=\sum_k u_n(k)$, $v(-j-1)=-v(j)$ gives
$$
 \sum_k|u_n(k)|\le100(n+5)\delta^n.
$$
Use the range $-115\le k<n+115$ with omitted absolute sum below $300(.861)^{n+230}$. For $n>80$ bound $w_n'$ by $2\lambda\sum|u_n(k)|/h$. For $n\le80$ the routine convolves the retained terms with $b^\star$ using interval arithmetic. It then subtracts $G_n/n$ on $0\le k<n$ with $G_n$ enclosed including its tail, and sums the upper bounds on the absolute values. The omitted input terms change the convolution by at most their absolute sum in $\ell^1$, since the filter is a probability. Add the omitted sum bound once for this change. Finally multiply by $\lambda/h$. The finite array indices are shifted by $115+110$ so the first possible term is at zero.

For $n\le240$ test (12) on each $h$ interval. For $\eta$ use
$$
 \eta=\frac{d y}{1+d(1-y)},\qquad 0\le y\le1,\quad d=1.4 n.
$$
The rounded $d$ still exceeds $n\log4$. Use $120$ equal intervals in $y$ for $n<50$, $20$ for $50\le n<90$, and one interval thereafter. The test requires the head of (12) to exceed $.0011$.

Finally, for $n>240$ use $e^{-d}\le e^{nh}$ in the formulas (9), here returning to $d=\eta-nh$. Since $nh>1$ the integral bounds on $F,J$ and the coefficient estimates give
$$
 |P_1|\le1300(n+5)\beta^n,\qquad
 |P_2|\le2200(n+5)\delta^n e^{2nh},\qquad
 |T|\le 2e^{nh}.
$$
Consequently $|\xi_n|\le7000(n+5)\beta^n$, $w_n'\le10^4(n+5)\delta^n$ and $\gamma_n\ge -2\cdot10^7(n+5)^2\beta^{2n}$. The cost in (12) is bounded by $10^{11}(n+5)^4(.877)^{2n}$, whose sum beyond $240$ is below $10^{-6}$. This proves (12) and completes the proof. $\square$
