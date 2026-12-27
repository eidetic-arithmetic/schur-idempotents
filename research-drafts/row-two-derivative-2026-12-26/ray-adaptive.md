# The bare inverse with variable exponential weights

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use a real stationary translated profile with the equations and bounds of [the single-ratio theorem](ray-edge.md#the-result), with neither ratio assumed constant. Use the bare reference at the **same** price $t$, so $q=q_t$, $.763<q<.7681$. Write $A,B=A^{-1}$ for its two Grams, $b_0=B_{00}$, $E=X-A$ and $\tau C=\mathbb E C_{00}$ for the trace per site. Put
$$
 R_i=\sum_{k<i}1/w_k,\quad D_i=p_i R_i,\quad \zeta_i=z_i R_i,\quad
 H_i=\tfrac12\log(R_{i+1}/R_i),\quad \eta_{ij}=\tfrac12\log(R_j/R_i).
$$
If the [adjacent voltage estimate](ray-ratio.md) is not assumed, impose $0\le H_i\le \tfrac12\log(5/3)$ explicitly. The associated tilt is $(\mathcal T C)_{ij}=e^{\eta_{ij}} C_{ij}$.

## A uniform positive metric

**Proposition.** We have
$$
              Z_H=\operatorname{sym}\mathcal T B \succeq .47 I.     \tag{1}
$$
This estimate only requires the stated slope bounds, even for an unrelated sequence. No stationarity is needed for (1).

**Proof.** Use the [bare inverse kernel](ray-cuts.md#cauchy-kernels-of-the-bare-gram). Summing its positive geometric series gives
$$
 B_{ij}=\sum_{m\ge0} c_m s_m^{|i-j|},\qquad
 c_m=\tfrac12 t\frac{(1-q)q^m}{1-q^{2m+1}},\qquad s_m=q^{2m+1}.
$$
For each $m$, $Z_H$ uses the average of two Markov covariance kernels $K^{\pm}$ with entries $\prod_{k=i}^{j-1}(s_m e^{\pm H_k})$ for $i\le j$, extended symmetrically. The correlations stay below $.769(1.291)<1$, giving convergence in operator norm.

For such a kernel with correlations $e^{-d_i}$, direct multiplication verifies that the inverse has the quadratic form
$$
 \sum_i\frac{\cosh d_i(x_i^2+x_{i+1}^2)-2x_i x_{i+1}}{2\sinh d_i}.
$$
Indeed contributions to an off-diagonal of the product cancel between the two consecutive edges, leaving one on the diagonal. The operator and its inverse are positive and bounded since $d_i$ is bounded below by a positive constant. Bound the negative cross term by $x_i^2+x_{i+1}^2$ and invert. The resulting diagonal lower bound for the covariance at $i$ is
$$
       \Phi(d_{i-1},d_i)=\frac{2}{\coth(d_{i-1}/2)+\coth(d_i/2)} .
$$
This function is increasing in each variable and jointly concave, by monotonicity and concavity of the harmonic mean and $\tanh$ on the positive axis. Thus the average for the two signs attains its minimum on the slope square at a corner.

For clarity, the small lower bound calculation uses $l=.763,.764,\ldots,.768$ and $l\le q\le l+.001$. The coefficients $c_m$ are increasing in $q$ at fixed $t$ since $\sum_{j=-m}^{m}q^j$ is decreasing. Write $\psi(a)=(1-a)/(1+a)$, $d_{-1}=1/1.29$, $d_0=1$, $d_1=1.291$, and $P_j=\psi((l+.001)^{2m+1}d_j)$. Use $1.29<\sqrt{5/3}<1.291$. Use also $t\ge t_*>1.275$ by [the threshold bound](fork-prices.tex#L12-L21). The needed rational bound is
$$
 \sum_{m=0}^{49}\frac{1.275(1-l)l^m}{4(1-l^{2m+1})}
  \min_{a,b\in\{0,1\}}
  \left(\frac{2P_a P_b}{P_a+P_b}+\frac{2P_{-a}P_{-b}}{P_{-a}+P_{-b}}\right)
                 >.4706
$$
at each $l$, by substitution. The [integer and rational check](ray-adaptive.py) gives a minimum above $.4706589$. This proves (1). $\square$

## Two exact obstructions

Write $a=-\log q$, $\Omega=\frac12\coth(a/2)$ and $\Lambda=\sum v_i v_i^*$. For $C=X$ or $C=A$ use
$$
 J(C)_{ij}=p_i(R_j-R_i)C_{ij},\qquad
 J^0_{ij}=\Omega(e^{a(j-i)}-1)A_{ij}.
$$
Then
$$
\begin{aligned}
 -\tau(J(A)-J^0) B E
 &= (t-b_0)\mathbb E\zeta_i
    +\Omega\,\mathbb E\|X^{1/2}(Y-B)v_i\|^2
    +\tau D(\mathcal T E)Z_H(\mathcal T E)^*,                         \tag{2}\\
 -\tau(J(X)-J^0) B E
 &= (t-b_0)\mathbb E\zeta_i
    +\Omega\,\mathbb E\|X^{1/2}(Y-B)v_i\|^2
    +\tau D E B E.                                                    \tag{3}
\end{aligned}
$$
Both right sides are nonnegative, with the last term of (2) bounded below by $.47\mathbb E\sum_j p_i R_j |E_{ij}|^2$. In particular a nonnegative pairing $\tau(J(A)-J^0) B E$ or $\tau(J(X)-J^0) B E$ forces the bare profile almost surely.

**Proof.** The row and edge prices and $XPX=L$ give
$$
 \tau P X R B E=\tau L R B-\tau D X=(b_0-t)\mathbb E\zeta_i .
$$
For the second equality, the two diagonal contributions per edge in $L R B$ sum to $tw_i(R_i+R_{i+1})/2$. The mean of these weights without $t$ is $\mathbb E(D_i-\zeta_i)$ by the diagonal equation for $p_i$ and $\mathbb E g_i=1/2$. For $L R B$ here one may first replace $L R$ by its symmetric part for the trace. For the first equality use $BA=I$ and cycle the trace.

For geometric weights $p_i^0=\Omega q^i$, $R_i^0=q^{-i}$ and $w_i^0=2p_i^0 q/(1+q)$,
$$
 A P^0 A R^0=L^0 R^0,\qquad
 P^0 A R^0=\Omega A+J^0,\qquad
 \operatorname{sym} L^0 R^0=\Omega\Lambda.
$$
Thus, by the inverse remainder and the edge equations,
$$
 \tau J^0 B E=\Omega\tau B\Lambda B E
       =\Omega\,\mathbb E\|X^{1/2}(Y-B)v_i\|^2 ,
$$
using $E_{ii}=0$. Now expand $P X R=P E R+D A+J(A)$ for (2) or $P X R=D X+J(X)$ for (3), and use $\tau D A B E=0$. In the first expansion $\tau P E R B E=\tau D(\mathcal T E)Z_H(\mathcal T E)^*$ by symmetrizing the last two indices.

All traces here are taken on products whose entries are stationary, without treating $P,R$ separately as bounded operators. Indeed $P X R=P X P^{-1} D$ has exponential decay by $XP=LY$ or the [resolvent bound](ray-rigidity.md#entries-seen-from-the-far-right). In detail, for $i<j$ one has $|X_{ij}|\lesssim(p_j/p_i)^2$ by using row $j$ of $LY=XP$, and $D_i\asymp1$. For $P A R$ use $|A_{ij}|\lesssim q^{2|j-i|}$ and $q^2\cdot5/3<1$. Products involving $P^0 A R^0$ have the same property. This justifies all cycling by absolute convergence and stationarity. Both terms with $t-b_0$ have the indicated sign by the crossing. The [uniqueness of masses at equality](ray-cuts.md#consequences-for-the-ray-equations) gives the final assertion. $\square$
