# Three moments and three frequencies

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use the [two-sided profile bounds and grounded operators](ray-rigidity.md#two-sided-profiles) with fixed comparison and decay constants. We impose **no price equations**. Write
$$
 D=P^{1/2}L P^{1/2},\qquad
 m_j(i)=\left\langle e_i,(D/p_i^2)^j e_i\right\rangle,\qquad
 g_i(v)=p_i\big[(L+(p_i v)^2P^{-1})^{-1}\big]_{ii}.
$$
All the moments exist by tridiagonality. The frequency function is
$g_i(v)=\langle e_i,(D/p_i^2+v^2 I)^{-1} e_i\rangle$.

**Theorem 1.** If each of $m_1,m_2,m_3$ is constant on the line, all masses are geometric. More precisely $p_{i+1}/p_i$, $w_i/p_i$ and $z_i/p_i$ are constant, with $p_{i+1}/p_i<1$.

For the quantitative statements take the [bare reference](lambert.tex) with $.763\le q\le.769$, $d=2q/(1+q)$, masses $p_i=q^i,w_i=d p_i,z_i=0$, moments $m_j^0$ and frequency function $h$. Put
$$
 r_i=|p_{i+1}/p_i-q|+|w_i/p_i-d|+z_i/p_i,\qquad
 b_i=\sum_{j=1}^3|m_j(i)-m_j^0| .
$$
Then at every site
$$
 |p_{i+1}/p_i-q|+|w_i/p_i-d|
       \ \lesssim\ \sum_{j\ge i}(.75)^{j-i} b_j,\qquad
 r_i\ \lesssim\ \sum_{j\ge i-1}(.75)^{j-i+1} b_j .                     \tag{1}
$$
Thus the first two ratios admit recovery from a single direction.

**Theorem 2.** For all sufficiently large fixed $v$, with a threshold depending only on the profile bounds, define
$$
 a_i(v)=\sum_{k=1}^3 |g_i(kv)-h(kv)|,\qquad
 D_i=\int_0^\infty \ell(h(u)/g_i(u))\,\frac{2\,du}{\pi},
 \qquad \ell(y)=y-1-\log y .
$$
Then, uniformly in the center $m$,
$$
 \boxed{\displaystyle
 \sum_i q^{|i-m|} r_i^2
 \asymp\sum_i q^{|i-m|} b_i^2
 \asymp_v\sum_i q^{|i-m|} a_i(v)^2
 \asymp_v\sum_i q^{|i-m|} D_i .}                                      \tag{2}
$$
The first and last sums have comparison constants independent of $v$. In particular, agreement with the reference at just **three frequencies per site**, scaled by the local mass, forces the bare line. The last statistic is $D_i'/p_i$ in the [two-direction pressure identity](ray-pressure.md#an-exact-identity-in-both-directions). Under stationarity each sum in (2) can be replaced by the expectation of its central summand by summing the weights. For actual price profiles the sums are also comparable with either of the two [sharp cut defects](ray-recover.md) at $m$.

## A birth-death equation from the moments

Use $v_i=p_i^2$, $c_i=w_i^2p_i p_{i+1}$ and
$$
 S_i=\frac{c_{i-1}+c_i}{v_i^2},\qquad
 a_i=\frac{c_i}{c_{i-1}+c_i},\qquad
 \nu_i=\frac{c_{i-1}v_{i-1}+c_i v_{i+1}}{(c_{i-1}+c_i)v_i}.
$$
Here $a_i$ without a frequency argument is a transition probability. The profile bounds keep it uniformly away from both zero and one. The diagonal of $D$ is $m_1(i)v_i$ and its adjacent entries are $-\sqrt{c_i}$. Multiplying out gives
$$
 \begin{aligned}
 m_2(i)&=m_1(i)^2+S_i,\\
 m_3(i)&=m_1(i)^3+2m_1(i) S_i
     + S_i\left[(1-a_i)m_1(i-1)\frac{v_{i-1}}{v_i}
                     +a_i m_1(i+1)\frac{v_{i+1}}{v_i}\right].
 \end{aligned}                                                        \tag{3}
$$
In particular constant moments give constant $S_i=S$ and $\nu_i=\nu$. For this part of the argument assume just that $S_i=S$ on $i\ge n$ and $\nu_i=\nu$ on $i>n$. The same argument works on the whole line.

Writing $J_i=c_i(v_i-v_{i+1})$, the definition of $\nu_i$ gives
$$
 J_i=(\nu-1)\sum_{k>i}(c_{k-1}+c_k)v_k,\qquad i\ge n.
$$
Indeed consecutive differences match and $J_i\to0$ at the right end. Thus $\nu>1$, since otherwise the positive $v_i$ could not tend to zero. Write $r_i'=v_{i+1}/v_i$. Then $r_i'<1$ and the convex combination for $\nu_{i+1}$ gives $r_i'<1/\nu$. Also
$$
 r_i'=\sqrt{\frac{a_i}{1-a_{i+1}}},\qquad
 \nu=\frac{a_i^{3/2}}{\sqrt{1-a_{i+1}}}
        +\frac{(1-a_i)^{3/2}}{\sqrt{a_{i-1}}}\qquad (i>n).              \tag{4}
$$
The formula for $r_i'$ holds also at $i=n$ by equality of the two expressions for $c_n$.

Let $l,u$ be the infimum and supremum of $a_i$ on $i\ge n$. We have $0<l\le u$ and $u+l<1$ by the uniform bound on $r_i'$. Solve (4) backwards as
$$
 a_{i-1}=F(a_i,a_{i+1}),\qquad
 F(x,y)=\frac{(1-x)^3}{(\nu-x\sqrt{x/(1-y)})^2}.
$$
On $x+y<1$ the function is decreasing in $x$ and increasing in $y$, since $\sqrt{x/(1-y)}<\nu$. For the lower bound first replace $a_{i+1}$ by $l$, then replace $a_i$ by $u$. For the upper bound first decrease $a_i$ to $l$ and then increase $a_{i+1}$ to $u$. Thus $l\ge F(u,l)$ and $u\le F(l,u)$, giving
$$
 \frac{u^{3/2}}{\sqrt{1-l}}+\frac{(1-u)^{3/2}}{\sqrt l}
 \le \nu \le
 \frac{l^{3/2}}{\sqrt{1-u}}+\frac{(1-l)^{3/2}}{\sqrt u}.
$$
If $u>l$, set $X=\sqrt{u/(1-l)}$ and $Y=\sqrt{l/(1-u)}$. We have $0<Y<X<1$. The left bound minus the right bound is
$$
 \frac{(1-X^2)(1-Y^2)}{1-X^2Y^2}
        (Y+1/Y-X-1/X)>0 ,
$$
a contradiction. Thus $a_i$ and $r_i'$ are constant. The ratio $r'=r_i'$ is uniquely determined by
$$
 \nu=\frac{(r')^3+1/r'}{1+(r')^2}
     =r'+1/r'-\frac{2}{r'+1/r'} .
$$
Finally $w_i/p_i=(a_i S_i/\sqrt{r_i'})^{1/2}$ and $z_i/p_i=m_1(i)-(w_i+w_{i-1})/p_i$. This proves Theorem 1. The half-line proof also shows that agreement of all three moments with the bare constants on $i\ge n$ gives the bare $a_i,r_i',w_i/p_i$ there.

## A one-sided quantitative bound

Write $a^0=q^4/(1+q^4)$. At the constant solution of (4) with $r'=q^2$ the two derivatives of $F$ are
$$
        -3q^4(1-q^4),\qquad q^{12}.
$$
In particular their absolute values are at most $.6825$ and $.042875$ by $q^4<.35$. For arbitrary masses,
$$
 r_i'=\sqrt{\frac{a_i S_i}{(1-a_{i+1})S_{i+1}}},\qquad
 a_{i-1}=\frac{(1-a_i)^3 S_i/S_{i-1}}{(\nu_i-a_i r_i')^2}.
$$
By (3), deviations of $S_i,\nu_i$ from the reference are bounded by a constant times $b_{i-1}+b_i+b_{i+1}$, with just $b_i$ needed for $S_i$. The denominators in this calculation are uniformly away from zero by the profile bounds.

There are $N$ and $C$ depending only on those bounds such that for $e_i=|a_i-a^0|$,
$$
 e_i\le .684 e_{i+1}+.044 e_{i+2}+C\sum_{k=i}^{i+N} b_k .             \tag{5}
$$
Indeed when $e_{i+1},e_{i+2}$ and the deviations of $S_i,S_{i+1},S_{i+2},\nu_{i+1}$ are sufficiently small, this follows by the derivative bounds and continuity. The smallness follows if the displayed finite sum is sufficiently small for some $N\ge2$. Otherwise translate the starting site to zero, normalize its mass, and take a convergent subsequence with increasingly long intervals of increasingly accurate moments. Compactness in ratio coordinates and the half-line result give a contradiction. In the complementary case increase $C$ using $e_i\le1$.

Iterating (5) proves $e_i\lesssim\sum_{k\ge i}(.75)^{k-i}b_k$, since $.684/.75+.044/.75^2<1$. For example expand by nonnegative steps of length one or two, multiplying their weights by $(.75)^{-\text{length}}$ to bound the resulting sum by a geometric series. The terminal term tends to zero since $e$ is bounded. Substitution in the formulas for $r_i',w_i/p_i,z_i/p_i$ proves (1).

## Uniform high-frequency comparison

For use in (2) set
$$
 L_i=\sum_j (.8)^{|j-i|} r_j .
$$
We claim the bounds
$$
 \begin{aligned}
 |g_i(v)-h(v)| &\lesssim (1+v^2)^{-2} L_i \qquad(v>0),\\
 \left|v^2(g_i(v)-h(v))
   -\sum_{j=1}^3(-1)^j(m_j(i)-m_j^0)v^{-2j}\right|
      &\lesssim v^{-8}L_i \qquad(v\ge1).
 \end{aligned}                                                       \tag{6}
$$

Normalize $i=0,p_0=1$. For the second estimate use the exact remainder in the spectral expansion of $v^2 g_0(v)$ through degree three in $v^{-2}$,
$$
       v^{-8}\langle D^2e_0,(I+D/v^2)^{-1}D^2e_0\rangle .
$$
The vector is supported in $[-2,2]$, is uniformly bounded and differs from its reference by $O(L_0)$ by local dependence. It remains to check the Lipschitz estimate there on the inverse. Its entries are
$$
 [(I+D/v^2)^{-1}]_{kl}=\frac{v^2 G_{kl}(v)}{\sqrt{p_kp_l}},
 \qquad G(v)=(L+v^2P^{-1})^{-1}.
$$

First suppose all column ratios are at most $.8$. Interpolate to the reference in the log ratios, $w_i/p_i$ and $z_i/p_i$. The intervening profiles satisfy uniform bounds of the same kind, and derivatives of $p_j,w_j,z_j$ are at most $C p_j$ times the sum of $r_k$ along the interval joining $0$ and $j$, including endpoints. Use the same interpolation on grounded principal windows. For $k\in[-2,2]$, the [transmission bounds](ray-rigidity.md#entries-seen-from-the-far-right) give
$$
 |G_{kj}(v)|\lesssim
 \begin{cases}
 p_j^{-1}\min(1,v^{-2}) & j< -2,\\
 \min(1,p_j^2/v^2) & j> 2,\\
 \min(1,v^{-2}) & |j|\le2 .
 \end{cases}
$$
The derivative of $G_{kl}$ is the negative pairing of its columns with the derivative of $L+v^2P^{-1}$. For $v\ge1$, after multiplication by $v^2$ the coefficient of the indicated interval sum at $j$ is at most a constant times $p_j^{-1}$ on the left and $p_j^3$ on the right, since the local derivative bound for the pencil has factor $p_j+v^2/p_j$. Neighboring column masses are comparable. For $v\le1$ without the multiplier, the same bounds hold with $p_j$ on the right, using $(1+x)\min(1,1/x)^2\le2$ for $x=v^2/p_j^2$. Summing the geometric majorants and integrating the derivatives gives $O(L_0)$ for the inverse entries at $v\ge1$ and for the Green entries at $v\le1$. Passage to the limit follows by grounded convergence.

For general ratios, copy the profile through the interval of radius $n$ before a closest ratio exceeding $.8$, and continue with bare ratios outside. If this leaves fewer than five sites on either side, the estimates follow directly by uniform boundedness and a fixed lower bound for $L_0$. Otherwise the two central Green entries in the comparison differ by at most
$$
             C(1+v^2)^{-2}(.8)^n .
$$
Indeed the uncertainty of the left resistance at the leftmost common site is at most $C/p_{-n}$ by the left path, and remains so through series and parallel updates. Convert to conductance at site $-3$, where the incoming resistance is bounded below by the last edge resistance. On the right the load uncertainty is at most the last common edge mass, $O(p_n)$, and cannot increase through the common series and parallel updates. Both errors are $O((.8)^n)$ by the bounds on the common ratios. Keep sites $[-3,3]$ and use the resolvent identity with these two diagonal changes. The two inverse entries in each product are $O((1+v^2)^{-1})$ by the grounded bounds. This is the same truncation principle as in [single-cut recovery](ray-recover.md). Since $L_0\gtrsim(.8)^n$, this proves the required estimates for general ratios. The expansion with the Lipschitz remainder now gives the first line of (6) also at $v\ge1$.

## Recovering the ratios from the sampled frequencies

The matrix with entries $(-1)^j k^{-2j}$ for $1\le j,k\le3$ is invertible by the Vandermonde determinant. Apply it in (6) at $kv$. We obtain
$$
                  b_i\lesssim v^8 a_i(v)+v^{-2}L_i.
$$
In the weighted norm $\|s\|_m^2=\sum_i q^{|i-m|}|s_i|^2$, convolution by either geometric majorant in (1) or (6) is bounded since $.8<\sqrt q$. Thus
$$
 \|r\|_m\lesssim\|b\|_m\lesssim v^8\|a(v)\|_m+v^{-2}\|r\|_m .
$$
Absorb the last term for $v$ large. Locality in (3) gives $\|b\|_m\lesssim\|r\|_m$ and (6) gives $\|a(v)\|_m\lesssim\|r\|_m$.

Finally $g_i(u),h(u)\asymp(1+u^2)^{-1}$ uniformly. Hence $\ell(h/g_i)$ is comparable to $(1+u^2)^2|g_i-h|^2$. The upper bound in (2) follows by (6). For the lower bound integrate the squared sample estimate for $v$ in a fixed interval $[V,2V]$ above the absorption threshold. The three substitutions $u=kv$ bound the resulting right side by a constant times the weighted sum of $D_i$. This proves Theorem 2.
