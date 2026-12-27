# How much can a maximizing probability move?

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

[The history of the two entries](studies/13-harmonic/history.md) · [Using the price of a ray](studies/13-harmonic/theorems.md) · [The two finite approximations](https://github.com/Jason1649/Math/blob/9406242621a36c94c85a36883f196c2ffddb6ff9/research/schur-idempotent-norms/ray-terminal.tex#L29-L88)

Cut an infinite path at the hundredth column. In one experiment leave the incoming row. In the other, go on to the next designated column and put two short arms there. In a class of Schur norm problems the first approximation comes in low and the second high. The two errors have the same exponential rate. Their leading terms use, respectively, the **least** and the **greatest** possible amplitude of an optimizing probability far out on the path.

Why should that amplitude have a choice? Two optimizers would already agree exactly up to scale sufficiently far along the path. Perhaps the graph before the cut, with its extra edges and cycles, could hold two different amounts of the probability.

There is just one amplitude. We will prove considerably more. Take any finite core followed by finitely many rays. One can mark any set of the columns, even infinitely many of them, by adding singleton rows. Assume the norm is below $\sqrt 2$ and strictly exceeds the norm available sufficiently far out. There is **one optimizing probability on the whole graph**. We give matching bounds on the price lost by every trial probability. The bounds distinguish moving mass along the path from moving it onto an unused row.

One difficulty comes from the word *every*. On sites where the optimal mass is smaller than the error of an experiment, a trial can be a million times the optimal mass. Even an exact formula for the second variation at the optimum would leave a question on those sites.

## The statement in units of column mass

Let $M$ be the unsigned incidence matrix of a connected simple graph on columns with a finite core and a positive finite number of disjoint rays outside it. There is one two-entry row per edge. Singleton rows are optional, at most one per column. Number the rays outwards. Assume that the Schur multiplier norm $t$ satisfies
$$
                h<t<\sqrt2
$$
where, after deleting a finite part, each component of the graph of entries has multiplier norm at most $h$. We call this the **exterior gap**. A graph is grounded if it has a singleton or the column graph contains an odd cycle.

For a probability $y$ on columns and rows write $P_y,W_y$ for the diagonal matrices of the two lists, without taking square roots. The [symmetric trace formula and support lemma](https://github.com/Jason1649/Math/blob/9406242621a36c94c85a36883f196c2ffddb6ff9/research/schur-idempotent-norms/balance.tex#L76-L137) give
$$
 E(y)=2\|\sqrt{W_y} M\sqrt{P_y}\|_1,\qquad
 t=\max_y E(y),\qquad \Delta(y)=t-E(y).
$$
The norm here is the trace norm. Fix a maximizer $x$ and use $p_i$ for its column masses. Associate to each column $i$ the column itself, its forward row on the ray, and its singleton if present. Assign the remaining finitely many edge rows to either endpoint. Call this set $V_i$. Write
$$
 b_i=\sum_{v\in V_i}|y_v-x_v|,\qquad
 D(y)=\sum_i\frac{b_i^2}{p_i+b_i}.
$$
All $p_i$ are strictly positive. Every $V_i$ has bounded size, and $x(V_i)\asymp p_i$. Constants throughout may depend on the fixed mask.

Choose real vectors $F_i$ for columns and $G_e$ for rows in an optimal Schur factorization. Thus $\langle G_e,F_i\rangle=M_{ei}$ and all squared norms are at most $t$. Project rows onto the closed column span, so every row has its minimum cost for these columns. Put
$$
 \sigma_e=t-\|G_e\|^2,\qquad S(y)=\sum_e \sigma_e y_e .
$$
Every active row, meaning one with $x_e>0$, has zero slack. All the columns are active.

**Theorem.** Under the exterior gap and price bound above, $x$ is unique. There are $0<c\le C<\infty$ such that for every probability $y$,
$$
       S(y)+cD(y)\ \le\ \Delta(y)\ \le\ S(y)+CD(y).             \tag{1}
$$
In particular
$$
                \|y-x\|_1\le C'\sqrt{\Delta(y)}.
$$
The exponent is sharp. The full squared Hellinger distance $\sum_v(\sqrt{y_v}-\sqrt{x_v})^2$ is comparable to $\Delta(y)$ for all trials exactly under two additional conditions.

* There is a fixed positive lower bound on $x_e/p_i$ for active rows $e\in V_i$.
* There is a fixed positive lower bound on $\sigma_e$ for inactive rows.

Empty conditions are ignored. The theorem assumes no convergence of successive mass ratios. In particular it makes no presumption about eventual inactivity of the marks.

## Why a local test needs a distant one

The [earlier uniqueness theorem](https://github.com/Jason1649/Math/blob/9406242621a36c94c85a36883f196c2ffddb6ff9/research/schur-idempotent-norms/ray-rigidity.md#L233-L257) concerns bipartite column graphs with at least one mark. In the proof, looking at a column very far away recovers a positive harmonic function. A second optimizer has to respect that same function. If the finite part has an odd cycle the recovered function can vanish at some vertices. This loses precisely the information we want. The cure is to look simultaneously at **all** the places where rays leave the core. A rational matrix would have to vanish between two classes of exits if their scales differed. One coefficient at infinity rules that out.

A second difficulty appears when there is no ground. A [change of orientation](https://github.com/Jason1649/Math/blob/9406242621a36c94c85a36883f196c2ffddb6ff9/research/schur-idempotent-norms/ray-terminal.tex#L172-L216) supplies a bounded inverse Gram along one bare ray. With several rays there can be several outgoing edges at a finite cut. Even a finite tree with two outgoing edges has more edge coordinates, counting the outgoing ones, than vertex equations inside. We will keep the original orientation. A distant scale on *one* ray may see a distant scale on *another*. We retain both.

Here is the division of work. First we find the only signed variation invisible to a covariance test. Next we bound the price of changing small masses by looking at comparable mass scales together. Finally we construct factorizations to show the bound is sharp.

## Reading a covariance from the price

Write $P=P_x$, $W=W_x$ and
$$
       L_y=M^*W_yM,\qquad L=L_x,\qquad
       X_{ij}=\langle F_i,F_j\rangle .
$$
For signed lists the subscript still means linear weighting. Signs on individual rows and columns of $M$ may be changed, with the same changes to the factors.

Here and below we use the [active support argument](https://github.com/Jason1649/Math/blob/9406242621a36c94c85a36883f196c2ffddb6ff9/research/schur-idempotent-norms/balance.tex#L89-L137) and its [column corollary](https://github.com/Jason1649/Math/blob/9406242621a36c94c85a36883f196c2ffddb6ff9/research/schur-idempotent-norms/balance.tex#L175-L195). The active edges connect all the columns. Every ray edge is active. On each late ray write $w_i$ for the mass of the forward edge, $z_i$ for the singleton mass, zero if absent. For constants $A<\infty$ and $0<\rho<1$ we have
$$
 w_i\asymp p_i\asymp p_{i+1},\quad 0\le z_i\le A p_i,\qquad
 p_{i+k}\le A\rho^k p_i\quad(k\ge0).                              \tag{2}
$$
For the singleton bound one can use the diagonal of the row Gram identity below, $t^2z_i\le p_i$ at an active singleton. The active left and right spans agree. In the grounded case a finite part of the active graph already has a ground, by the [alternating-sign argument](https://github.com/Jason1649/Math/blob/9406242621a36c94c85a36883f196c2ffddb6ff9/research/schur-idempotent-norms/lambert.tex#L142-L154).

Put $B=\sqrt P L\sqrt P$. Equality in the trace test gives
$$
       \sqrt P X\sqrt P=\sqrt B,\qquad XPX=L.                     \tag{3}
$$
For the first equality see the [Gram proof](https://github.com/Jason1649/Math/blob/9406242621a36c94c85a36883f196c2ffddb6ff9/research/schur-idempotent-norms/lambert.tex#L116-L132). It applies also with sides exchanged. The first identity makes sense before any assertion on the norm of $X$, since the weighted vectors have summable squared lengths. We have $L\le CP$ by (2). Monotonicity of the square root gives $0\le X\le C'I$. Squaring and cancelling the positive column weights gives the second identity. Both $L$ and $X$ are injective on $\ell^2$, since a vector killed by $L$ would have constant absolute value along the infinite connected active graph. With a ground we also have $L\ge cP$ and $X\ge c'I$ by the [weighted path estimate](https://github.com/Jason1649/Math/blob/9406242621a36c94c85a36883f196c2ffddb6ff9/research/schur-idempotent-norms/lambert.tex#L134-L165).

To see how an error enters (3), let $R_y,T_y$ be synthesis operators with columns $\sqrt{y_e}G_e$ and $\sqrt{y_i}F_i$ respectively. After padding both domains with infinitely many zero columns, choose a unitary $U$ by polar decomposition so that
$$
 Z=R_y-T_yU,\qquad
 \|Z\|_{\rm HS}^2=t-S(y)-2\|R_y^*T_y\|_1=\Delta(y)-S(y).
                                                                    \tag{4}
$$
Indeed the active lengths must saturate the factorization bound for the maximizer, by the same polar inequality. The pairing of the two synthesis operators is the weighted mask. Test
$$
       R_yR_y^*-T_yT_y^*=R_yZ^*+ZU^*T_y^*
$$
on $F_i,F_j$. With $\eta_i=\|Z^*F_i\|$ and $\mathcal R(a)=L_a-XP_aX$ for signed lists $a$, this gives
$$
 \begin{aligned}
 |\mathcal R(y-x)_{ij}|&\le
       \sqrt{(L_y)_{ii}}\,\eta_j+
       \eta_i\sqrt{(XP_yX)_{jj}},\\
 \sum_i\eta_i^2&\le\|X\|(\Delta(y)-S(y)).
 \end{aligned}                                                     \tag{5}
$$
This version of the [polar deficit test](https://github.com/Jason1649/Math/blob/9406242621a36c94c85a36883f196c2ffddb6ff9/research/schur-idempotent-norms/ray-stability.tex#L111-L144) uses two column vectors. There is no inverse in it.

## Looking towards one end

We need estimates for $X$ that survive translation. The details below extend the [ratio calculation on a grounded ray](https://github.com/Jason1649/Math/blob/9406242621a36c94c85a36883f196c2ffddb6ff9/research/schur-idempotent-norms/ray-rigidity.md#L28-L79). Choose signs giving successive differences on each ray. Retain both signs as necessary on core edges. In the absence of a ground give every edge the difference sign.

Fix a ray and an entrance $a$ on it, beyond the finite active ground if there is one. On the side through $a$ that contains the core and all the other rays let $K_i(s)$ solve the equations for $L+s^2P^{-1}$ off $a$ with value one at $a$, for $s>0$. Use only this side. Write $J_a(s)$ for the incoming conductance, excluding any singleton and frequency shunt at $a$. In other words, minimize the quadratic form at that boundary value, omitting those two terms. Taking the absolute value in the maximum principle gives $|K_i(s)|\le1$ even on a signed graph. One can first solve on finite restrictions grounded outside and pass to the limit by energy minimization. Finite sequences are dense in the form norm since $L$ is bounded and the extra term is diagonal.

As $s$ decreases to zero, $K_i(s)$ tends to the unique bounded harmonic extension $h_i$ on this side. Every subsequential limit solves the local equations, and two limits agree by pairing their difference with itself. The weights are summable, so this pairing converges absolutely. The local equation at $a$ gives the limit $C_a$ of $J_a(s)$. With a ground $C_a>0$ by the finite path to it. Without one $h=1$ here and $C_a=0$.

On the chosen ray extend the incoming conductance by series and parallel addition. Use
$$
 \begin{aligned}
 J_{i+1}(s)^{-1}&=w_i^{-1}+(J_i(s)+z_i+s^2/p_i)^{-1},\\
 \lambda_i(s)&=\frac{w_i}{w_i+J_i(s)+z_i+s^2/p_i},
 \qquad C_i=J_i(0).
 \end{aligned}                                                     \tag{6}
$$
Extend $h$ by $h_i/h_{i+1}=\lambda_i(0)$. Thus $Lh=0$ everywhere. On the chosen ray $h$ is positive and nondecreasing. With a ground, $C_i\asymp p_i$ by summing the path resistances to the left and using the last edge for the upper bound. Also $C_i h_i$ is nondecreasing, so
$$
             h_i/h_j\lesssim p_j/p_i\quad(a\le i\le j).
$$
Without a ground $h=1$ everywhere.

Write $G(s)=(L+s^2P^{-1})^{-1}$. Elimination and the [resolvent formula](https://github.com/Jason1649/Math/blob/9406242621a36c94c85a36883f196c2ffddb6ff9/research/schur-idempotent-norms/fork-prices-tail.tex#L25-L45) give
$$
 \begin{aligned}
 G_{ij}&=G_{jj}\prod_{k=i}^{j-1}\lambda_k(s)
                                      &&(a\le i<j),\\
 G_{ij}&=K_i(s)G_{aj}                 &&(i\text{ retained},\ j>a),\\
 -X_{ij}&=\frac{2}{\pi}\int_0^\infty
             \frac{s^2G_{ij}(s)}{p_i p_j}\,ds &&(i\ne j).
 \end{aligned}                                                        \tag{7}
$$
The last equality follows by square root calculus in (3), so it works without a lower bound on $X$.

We record precisely the estimates used below. On the selected ray,
$$
 -X_{ij}\asymp\frac{p_j h_i}{p_i h_j}\quad(a\le i<j),\qquad
 \lim_{j\to\infty}\frac{p_k X_{kj}}{p_a X_{aj}}=h_k
                  \quad(k\text{ fixed anywhere}).                   \tag{8}
$$
The absolute quotient in (8) is at most one on the retained side and at most $C h_k$ on the chosen tail, uniformly for $j>a$.

Here is a verification. The product in (7) is at most $h_i/h_j$. For $s>p_j$ the last factor saves another $O((p_j/s)^2)$ relative to this bound. For $0<s\le p_j$ the product is at least a constant times $h_i/h_j$.

* With a ground, taking differences in the series law gives
  $$
    0\le J_k(s)-C_k\le h_k^{-2}(J_a(s)-C_a)+C s^2/p_k.
  $$
  Each earlier error is multiplied by at most $\lambda_i(0)^2$ at step $i$. The sum of the logarithmic losses of factors through $j-1$ is bounded by $C\sum_{a\le k<j}(p_k+s^2/p_k^2)$, using $h_k^{-1}\lesssim p_k$ and boundedness of $J_a$.
* Without a ground, $J_a(s)\lesssim s$ for small $s$. Set the voltage to one up to the first site of mass at most $s$ on each remaining ray and to zero starting at that site. Each cut costs $O(s)$ by (2). The frequency shunts cost $s^2 O(1/s)$ by summing backwards. Hence $J_k(s)\lesssim s+s^2/p_k$ along the selected ray. The sum of losses is now bounded by $C\sum_{a\le k<j}(s/p_k+s^2/p_k^2)$.

Both sums are bounded by (2). We always have $G_{jj}\le p_j/s^2$ and on $p_j/2\le s\le p_j$ also $G_{jj}\gtrsim 1/p_j$, by testing the quadratic form on the one coordinate. After putting $s=p_j v$, the integral for $-X_{ij}$ has majorant $C p_j h_i/(p_i h_j)$ times $\min(1,v^{-2})\,dv$. The indicated half interval gives the lower bound. Only a proportion $O(1/U)$ comes from $s>U p_j$ for $U\ge1$. Thus ratios with fixed initial indices use just the limiting value of $K_k$ or a finite number of reciprocal factors in (7). This proves (8), including the uniform bound by using symmetry for $k>j$ and boundedness on the diagonal.

On the whole graph let $d_i=h_i$ on the chosen tail and $d_i=1$ elsewhere. We shall use
$$
 |X_{ki}|\,d_i/p_i\lesssim d_k/p_k,\qquad
 |X_{ki}|\lesssim\min(p_i/p_k,p_k/p_i).                              \tag{9}
$$
For $i$ on any tail and $k$ before its entrance $a_i$, the absolute value is at most $(p_{a_i}/p_k)|X_{a_i i}|$ by (7). Use (8) on that ray. For two indices on the same ray use (8) directly. The remaining estimates have one of finitely many initial $i$ and follow by boundedness or symmetry. In particular $\sum_i|X_{ki}|d_i<\infty$.

## What a signed variation can conceal

We prove a kernel statement stronger than uniqueness. Suppose $u$ is any real summable sequence on columns and
$$
         X\operatorname{diag}(u)X
   \quad\text{vanishes off the diagonal and the column edges}.         \tag{10}
$$
Set $f_i=u_i/p_i$. For fixed $k$ and distant $j$ on our chosen ray, divide the zero in (10) at $(k,j)$ by $p_a X_{aj}$. The limit gives $X(fh)=0$. Indeed the absolute sum is dominated by
$$
      C\sum_i |X_{ki}|\,|f_i|d_i\lesssim \|u\|_1 d_k/p_k .
$$
The same bound permits a second multiplication, since $\sum_k|X_{lk}|d_k$ is finite. Thus $L(fh)=0$.

On the retained side put $g=(f-f_a)h$. It is zero at $a$, harmonic elsewhere there, and $\sum p_i|g_i|<\infty$ on that side. Pair with $\operatorname{sign} g$, taking zero at a zero. The sum converges absolutely by (2). Every edge term is nonnegative, since for either sign it is a positive weight times
$$
        (g_i\pm g_j)(\operatorname{sign}g_i\pm\operatorname{sign}g_j).
$$
In particular an active edge from a zero to a nonzero value would contribute strictly positively. Connectivity gives $g=0$ here. At $a$ the equation for $g$ now forces the next value to vanish and so on along the ray. Thus $f$ is constant on this tail and also wherever $h_i\ne0$. Without a ground this already settles (10).

With a ground we have a constant on each late ray, and possibly different values on the finite part. Return to **unsigned** coordinates and put $Q=\sqrt B$. Sign changes preserve (10). If $j$ is sufficiently far along a tail with constant $c$, then
$$
       v=\operatorname{diag}(f-c)Q e_j
$$
vanishes on the tail. And
$$
 Qv=\sqrt P\big(X\operatorname{diag}(u)X-cL\big)\sqrt P e_j
$$
is supported on that tail by (10). So $\langle v,Qv\rangle=0$ and positive injectivity gives
$$
                   (f_i-c)Q_{ij}=0\quad\text{for all }i.            \tag{11}
$$
It remains to find a nonzero entry across any supposed separation of the constants.

### The reason a single exit suffices on one ray

Here is a short proof for one ray. If $f_i\ne c$, then $Qe_i$ has finite support. Enclose $i$ and that support by cutting a single late edge $ab$, with $a$ on the finite side. Let $A$ be the compression of $B$ to that side. The vectors $B^m e_b$ are linearly independent by their last nonzero entries along the ray. Since $B$ is compact, positive and injective, infinitely many distinct eigenvalues $z>0$ have an eigenvector with nonzero $b$ coordinate. Omit the finitely many in the spectrum of $A$. On the finite side each such eigenvector is a nonzero multiple of $(zI-A)^{-1}e_a$. Pair with $Q e_i$ and use the eigenvalue equation for $Q$. It gives
$$
   \sqrt z=\frac{\langle Q e_i,(zI-A)^{-1}e_a\rangle}
                  {\langle e_i,(zI-A)^{-1}e_a\rangle}.
$$
The denominator is a nonzero rational function by the shortest active path from $i$ to $a$ in the expansion at infinity. Discard its finitely many zeros. Squaring gives a rational identity since it holds at infinitely many points. A square cannot have order one at zero.

### When several rays leave the core

Enlarge a finite core $C$ so that its last sites on the rays are distinct and lie in the constant regions. Call them exits, and write $\Pi$ for restriction from $C$ to its exits. Compress the resolvent $(B+rI)^{-1}$ to $C$, calling the resulting matrix $H(r)^{-1}$. Elimination of the disjoint tails gives
$$
 H(r)=H(0)+rI+\Pi^*D_r\Pi,\qquad
 (D_r)_{aa}=b_{a,0}^2\big(R_{a,1}(0)-R_{a,1}(r)\big).
$$
Here $b_{a,k-1}>0$ denotes the entry of $B$ from site $k-1$ to site $k$ after exit $a$, with the exit numbered zero. The scalar $R_{a,k}(r)$ is the first diagonal entry of the resolvent of the principal tail starting at $k$. The formula follows by eliminating one block per ray. The ground gives $B\ge cP^2$, hence $R_{a,1}(r)\le 1/(c p_{a,1}^2)$ and $H(r)\ge c P_C^2$ by minimization. Thus $H(0)>0$ and $D_r$ is diagonal, nonnegative and tends to zero. The off-diagonal entries of $H(0)$ are those of $B_C$, nonnegative with connected support.

Partition all exits into two nonempty classes $A,E$. Put
$$
  Y=\Pi H(r)^{-1}\Pi^*,\qquad
  Y_0=\Pi(H(0)+rI)^{-1}\Pi^* .
$$
The resolvent identity gives
$$
 \big(I+(Y_0)_{AA}(D_r)_A\big)Y_{AE}
       =(Y_0)_{AE}\big(I-(D_r)_E Y_{EE}\big).                        \tag{12}
$$
Both multiplying factors tend to identities. The rational matrix $(Y_0)_{AE}$ is analytic at zero and is not identically zero. Indeed for two sites at distance $l$ the coefficient of $r^{-l-1}$ at infinity is $(-1)^l$ times the positive sum of weighted shortest paths. Its first nonzero Taylor coefficient at zero therefore gives the leading term of $Y_{AE}$ too. Some entry linking the classes has strict fixed sign near zero. This use of the **whole block** avoids any analyticity assumption about the infinite tails.

For any fixed core site $i$, the same conclusion holds for at least one exit $a$ and the $ai$ entry of $H(r)^{-1}$. Use
$$
 (I+Y_0 D_r)\Pi H(r)^{-1}e_i=\Pi(H(0)+rI)^{-1}e_i .
$$

We spell out why the sign survives integration. Put $q(r)=(H(r)^{-1})_{ai}$ for a pair just obtained. For $j$ at distance $n$ along the ray leaving $a$, elimination gives
$$
 ((B+rI)^{-1})_{ji}=(-1)^n q(r)T_n(r),\qquad
 T_n(r)=\prod_{k=1}^n b_{a,k-1}R_{a,k}(r)>0 .
$$
For $Q_{ji}$ integrate against $-\sqrt r\,dr/\pi$. Choose $\epsilon>0$ with $q$ of strict fixed sign on $(0,\epsilon]$ and put $r_0=\epsilon/2$. Restricting to $[r_0/2,r_0]$ bounds the magnitude of the integral through $\epsilon$ below by $c_0 T_n(r_0)$, by monotonicity. For $r\ge\epsilon$,
$$
 \frac{R_{a,k}(r)}{R_{a,k}(r_0)}
       \le\frac{r_0+B_{(a,k),(a,k)}}r
$$
by the diagonal resolvent bounds. This is at most $3/4$ for all sufficiently late $k$ since that diagonal tends to zero. Keep $O(1/r)$ from the first factor, use monotonicity for other early factors and use $|q(r)|\le1/r$. The remaining integral is $O((3/4)^n T_n(r_0))$. Thus $Q_{ji}\ne0$ for every sufficiently distant $j$ on that ray.

If two constants differ, put the exits with one of those constants in $A$ and all others in $E$. The cross entry from (12) contradicts (11). Once the constants agree, the single-coordinate version rules out an exceptional core site. This proves $u=cp$ in (10).

Now $\mathcal R(a)=0$ for a signed summable list implies $a=cx$. Its column part has just been determined. The off-diagonal entries of $L_a$ determine every edge mass by simplicity. The remaining diagonal determines every singleton mass. At any optimum the polar equality in (4) gives zero residual, even using the factorization fixed at the first optimum. Normalization proves uniqueness.

## Removing the linear cost of unused rows

We will need a gap for $E(y)+S(y)$ far out on the rays. Write
$$
        \delta(y)=t\|y\|_1-E(y)-S(y)
$$
for nonnegative summable lists, using homogeneity. The gap is automatic without a ground. There are only finitely many possibly inactive rows and $S$ vanishes sufficiently far out. With a ground, infinitely many singletons could have slack. The next argument handles them.

**Claim.** There is a finite initial part and $\kappa>0$ such that trials supported outside it satisfy $\delta(y)\ge\kappa\|y\|_1$.

Here is a direct proof with a ground. Write $Y=X^{-1}$ and use the mixed test
$$
                         T(a)=L_aY-XP_a .
$$
Each entry $T(a)_{ij}$ involves only the row masses incident at $i$ and the column mass at $j$. For any fixed number $N$ of diagonals on the rays,
$$
 \sum_{i,j\text{ on the same ray},\ |i-j|\le N}|T(y)_{ij}|
                  \lesssim_N\sqrt{\|y\|_1\,\delta(y)}.              \tag{13}
$$
Indeed $T=\mathcal R Y$. Test the covariance difference in (4) on $F_i$ and its dual family at $j$. Both synthesis operators are bounded since the Grams are $X,Y$. On each diagonal apply Cauchy–Schwarz to the two products in (5) with this change of the second vector. The sums of squared errors are bounded by $C\delta$ and the other sums of squares by $C\|y\|_1$.

We prove that for signed lists supported sufficiently late, the left side of (13) controls $\|y\|_1$ for some finite $N$. First establish the supremum version. If it failed for every $N$ and cutoff, take lists of supremum norm one, supported arbitrarily far out, with residuals tending uniformly to zero on every fixed diagonal. Center on a site with a component of size at least $1/2$, divide the **base** masses by the central column mass and keep the variation unchanged. Take coordinatewise limits on the resulting two-sided line. The base satisfies (2). The limiting $X,Y$ are its ordinary two-sided Grams with ground to the left, as verified just below. A bounded variation with a nonzero component would satisfy
$$
                \dot L Y=X\operatorname{diag}(u),
$$
where $u,v,l$ now denote the variations of column, forward edge and singleton masses and $\dot L$ is the signed linear change in $L$.

To justify the translation, scale $s$ as well as the masses so that the central $p$ becomes one. The resistance uncertainty from an earlier cut $b$ is at most $C/p_b$ by $C_b\gtrsim p_b$ and series addition. It tends to zero as $b$ recedes to the left. For $s>0$ the uncertainty from a later cut $c$ is at most $p_c/s^2$ by the frequency shunt. Adding a shunt contracts resistance differences. Thus the scaled Green entries at fixed offsets converge to the two-sided values. For $Y=(2/\pi)\int G\,ds$ one has $G_{ii}\lesssim p_i^{-1}\min(1,p_i^2/s^2)$ by the incoming conductance. For $X$ use (7) off the diagonal and integrate $p_i^{-1}(1-s^2G_{ii}/p_i)$ on the diagonal, with the same type of majorant by the incident conductance bound. These are the [two-sided exhaustion estimates](https://github.com/Jason1649/Math/blob/9406242621a36c94c85a36883f196c2ffddb6ff9/research/schur-idempotent-norms/ray-rigidity.md#L50-L79). The limiting matrices obey $XY=I$, $XPX=L$. In particular they are the ones used in the [scalar uniqueness calculation](https://github.com/Jason1649/Math/blob/9406242621a36c94c85a36883f196c2ffddb6ff9/research/schur-idempotent-norms/ray-rigidity.md#L81-L105).

The obstacle to using that calculation immediately is the growth of $u_j/p_j$ to the right. Fix $i$ and take $j>i+1$. In the mixed equation use (7) and the formula for $Y$ to obtain
$$
 \begin{aligned}
 \int_0^\infty D_i(s)G_{ij}(s)\,ds
       &=-\frac{u_j}{p_i p_j}\int_0^\infty s^2G_{ij}(s)\,ds,\\
 D_i(s)&=l_i+v_{i-1}(1-\lambda_{i-1}(s))
                       +v_i(1-1/\lambda_i(s)).
 \end{aligned}                                                      \tag{14}
$$
The series law on the whole line gives $0\le J_k(s)-C_k\lesssim s^2/p_k$ by summing backwards. Hence $|D_i(s)-D_i(0)|\lesssim_i s^2$. The ratio of second to zeroth moment in (14) is comparable to $p_j^2$ by (7), (8) and $Y_{ij}\asymp h_i/h_j$ from the same integral on the two-sided line. Since $u_j$ is bounded, $D_i(0)=0$. Putting that zero back into (14) gives $|u_j|\lesssim_i p_j$. Thus $u_j/p_j$ is bounded at both ends.

Multiplying the mixed equation by $X$ now gives (10) on the line. The products converge, for instance by boundedness of the variation and the two Grams. The scalar uniqueness calculation just cited gives $u=cp$. As $p_j$ grows without bound to the left, $c=0$. The individual edge and singleton variations vanish as well. This contradicts the choice of center.

For completeness, the supremum estimate gives the sum estimate directly. Multiply a variation at site $i$ by $\exp(-\epsilon |i-k|)$ on its ray, for a fixed center $k$. The error of moving this multiplier through the finitely many tests is at most $C_N\epsilon$ times the weighted supremum of the variation. Indeed the test uses only sites within $N+1$ and its coefficients are bounded. Take $\epsilon$ small and absorb this term. The size at $k$ is then at most a constant times the convolution of the absolute residuals with this exponential. One may work on each ray separately, setting the variation to zero elsewhere, since the test uses only the local masses. Sum over $k$ to get the claimed control. Combining with (13) proves the gap.

Two consequences will be useful. Every sequence of probabilities with $\delta(y)\to0$ converges to $x$ in $\ell^1$. To see tightness, cut once on each ray through edges of the graph of entries with total endpoint mass $O(1/n)$, choosing amongst $n$ successive disjoint choices. Replacing the full mask by the direct sum costs at most this much in energy by trace subadditivity. The term $S$ is additive even across the cut, since it still uses the fixed vectors. Apply nonnegativity of $\delta$ on the inside and the new gap on the outside, viewing each restriction as a trial with zeros elsewhere. Pass to the limit by continuity of the weighted trace norm. Any probability with zero $\delta$ has zero residual by (5), hence equals $x$ by the signed kernel theorem.

Also, for any cut sufficiently far out on a ray, with $A$ the probability past it and $m$ the mass of its two endpoints, we have
$$
                          \kappa A\le\delta(y)+m .                   \tag{15}
$$
When cutting between successive sets $V_i,V_{i+1}$ the endpoints are the forward edge row at $i$ and column $i+1$. Only one entry crosses. We will use (15) on moving cuts.

## A view at a common mass scale

Let $r$ tend to zero. On *each* ray choose the first site with $p_i\le r$ beyond the fixed finite part. Number it zero and divide base masses by $r$. At zero they are comparable to one by (2). Passing to subsequences we obtain a disjoint union of two-sided lines for the column graph, with masses still satisfying (2). We keep the same notation for limits. The Gram $X$ is the entrywise limit on **all** pairs of these lines. The bounds (9) remain true for the ordinary mass ratios. Notice that the number of columns in each range $b\le p_i<2b$ is uniformly bounded, before and after translation, by (2). This fact allows absolute summation over such ranges even when successive masses are not monotone.

In particular $XPX=L$ passes to the limit entrywise. For fixed translated indices the contribution of site $k$ is bounded by $C/p_k$ for large $p_k$ and $C p_k^3$ for small $p_k$, using the scaled masses. With a ground, entries across two lines vanish. Indeed for $i$ on a chosen tail and $k$ on another, (7) bounds $|X_{ki}|$ by $C p_i^2/p_k$ in the **original** units, which tends to zero for any fixed translated pair. The same-line entries are the two-sided Grams considered in (14).

Without a ground keep all cross entries. On any selected line, as $j$ goes to the right, the translated limits still obey
$$
            -X_{aj}\asymp p_j/p_a,\qquad
       \frac{p_k X_{kj}}{p_a X_{aj}}\longrightarrow 1                \tag{16}
$$
for fixed $a$ on that line and $k$ on **any** line. The first estimate is for $j>a$. To check the second uniformly before translation, choose an entrance $b$ later than the fixed offsets on the chosen line, retaining $a$ and $k$. For $s\le p_b$ the trial giving $J_b(s)\lesssim s$ still works. The shunts of the retained prefix of the chosen ray cost only $O(s^2/p_b)$. Path resistance to a retained site $k$ is at most $C(1/p_b+1/p_k)$, by summing (2) backwards through the core if necessary. Energy and Cauchy–Schwarz give
$$
       |1-K_k(s)|\le C\sqrt{s(1/p_b+1/p_k)} .
$$
Use (7) to compare both $a$ and $k$ with $b$. For $s\le U p_j$ the displayed error tends to zero as the offset $j$ increases, uniformly in the original location of the cut. The omitted integral has proportion $O(1/U)$ by the proof of (8). This proves (16) after translation and then letting $U$ grow. By (9) the quotients in (16) are uniformly bounded even when $k$ varies.

**Vanishing on translated lines.** On such a limit let $u$ satisfy (10), interpreting the allowed off-diagonal positions as successive sites of each line. Suppose
$$
        |u_i|\lesssim\sqrt{p_i}\quad(i\le0),\qquad
        \sum_{i>0}|u_i|<\infty                                      \tag{17}
$$
on each line. Then $u=0$.

With a ground work on one line at a time and use its positive $h$ from (6), normalized at zero. Without one work on all lines at once and put $h=1$. For $f=u/p$, division as in (10), now using (8) on the grounded line or (16) in the other case, gives $X(fh)=0$.

Here are details justifying both multiplications. For fixed $k$,
$$
 \sum_i |X_{ki}|\,|f_i| h_i
          \lesssim h_k(p_k^{-1}+p_k^{-1/2}).                        \tag{18}
$$
On the right half use the first estimate in (9) with $d=h$ and the second condition of (17). On the left half where $p_i\le p_k$ the same estimate gives a bound by $C h_k\sqrt{p_i}/p_k$ per term. Sum in dyadic ranges. For $p_i>p_k$ one has $h_i\lesssim h_k$ by monotonicity and (2), since a larger mass to the right can be only boundedly many sites away and successive $h$ ratios are bounded. Use $|X_{ki}|\lesssim p_k/p_i$ and sum $C h_k p_k/p_i^{3/2}$. This proves (18). It dominates the limit for the first multiplication. For the second one needs $\sum_k |X_{lk}|h_k(1+\sqrt{p_k})<\infty$. At the left this follows from (9) and bounded $h_k$ there. At the right $|X_{lk}|h_k\lesssim_l p_k$ by (8) or (9). Thus $L(fh)=0$.

With a ground, subtract $f_i(Lh)_i$ from the last equation. The quantity
$$
                  w_i h_i h_{i+1}(f_{i+1}-f_i)
$$
is constant along the line. It vanishes at the left by $h_i\lesssim 1/p_i$ there and (17). Without a ground $w_i(f_{i+1}-f_i)$ is constant on each line, and vanishes at the right since $u_i\to0$ there and $w_i\asymp p_i\asymp p_{i+1}$. In both cases $f$ is constant on each line and tends to zero on the left. This proves the assertion. In particular a full variation satisfying $\mathcal R=0$ and (17) on its column part vanishes, by recovery of the edges and singletons.

## Which entries suffice for the linear estimate?

For a signed variation $a$ on the original graph, put
$$
 U_i=(a_v/\sqrt{p_i})_{v\in V_i},\qquad m_i=\lfloor-\log_2 p_i\rfloor.
$$
For an integer $N$ keep just the entries
$$
     (\mathcal A_N U)_{ij}=\mathcal R(a)_{ij}/\sqrt{p_i}
                       \qquad (|m_i-m_j|\le N).
$$
We claim that some fixed $N$ and $C$ give
$$
     \|U\|_2\le C\left(\|\mathcal A_N U\|_2+
                      \left|\sum_v a_v\right|\right).                \tag{19}
$$
This refines the idea of [observing finitely many diagonals](https://github.com/Jason1649/Math/blob/9406242621a36c94c85a36883f196c2ffddb6ff9/research/schur-idempotent-norms/ray-rigidity.md#L131-L166). The bands are in the logarithm of the mass. If one end is losing mass faster than another, the test pairs different distances from the core.

The coefficient mapping $U_k$ to a retained entry at $i,j$ is bounded by
$$
                   C_N\,2^{-c|m_i-m_k|}                              \tag{20}
$$
for some $c>0$. The $L_a$ term uses only adjacent sites and (2). For the other term use (9) on both factors of $\sqrt{p_k/p_i}\,X_{ik}X_{kj}$. Each band contains boundedly many sites. This proves boundedness on the spaces in use and justifies the following limiting argument.

First pin the column coordinate at one fixed core site to zero. If no supremum estimate held, take pinned $U$ of supremum norm one with outputs tending uniformly to zero on every fixed band. Center where some component has size at least $1/2$. If the centers stay in a finite part, take a pointwise limit. Its unscaled variation is summable by (2), has zero residual by (20) and is pinned. This contradicts the signed kernel theorem.

If the centers escape, translate simultaneously at their mass scale $r$ as above. They stay at bounded offsets from the chosen zeros by (2). Take a pointwise limit of the $U$ and the base data, including the availability of marks. The new variation is $\sqrt{p_i}U_i$ in translated units, the limit of the old variations divided by $\sqrt r$. Its residual vanishes, since every fixed translated pair lies in a fixed band and the sums pass to the limit by (20). Its column part satisfies (17), also on the right by exponential decay. This contradicts vanishing on translated lines. We have proved the pinned supremum estimate for some finite $N$.

Localize at any integer $n$ by multiplying $U_i$ by $\chi_i=\exp(-\epsilon|m_i-n|)$. The pin is preserved. The difference between applying the test after multiplication and multiplying the output at $i,j$ by $\chi_i$ has supremum norm at most $C_N\epsilon\|\chi U\|_\infty$. Indeed (20) sums even after multiplication by $|m_i-m_k|\exp(\epsilon |m_i-m_k|)$ for small $\epsilon$. Absorb the difference. This bounds the size in band $n$ by an exponentially summable convolution of the output sizes. Taking $\ell^2$ norms in $n$ gives (19) for pinned variations without the sum term. Finally subtract the multiple of $x$ which gives the pin. It has zero residual, and the functional $\sum a_v$ is bounded in the $\ell^2$ norm of $U$ by Cauchy–Schwarz. Restore that multiple using $\sum x_v=1$. This proves (19).

## Crossing from a quadratic to a linear price

Suppose the lower estimate in (1) fails. Choose probabilities with
$$
                   r=D(y)>0,\qquad \delta(y)=o(r).
$$
Since $D\le\sum b_i\le2$, tightness and uniqueness for $\delta$ imply $r\to0$. The definition gives
$$
 b_i\le r+\sqrt{r p_i},\qquad y(V_i)\lesssim p_i+r.                 \tag{21}
$$
Moreover
$$
          (L_y)_{ii}+(XP_yX)_{ii}\lesssim p_i+r                      \tag{22}
$$
by adjacent comparability, (3), (21) and boundedness of $X$.

First look directly at scale $r$, simultaneously on every ray. Divide $a=y-x$ by $r$ and take pointwise limits at translated sites. They satisfy the bound on the left of (17) by (21). The sum of absolute values on the right is bounded, since (15) at the cut just before offset zero bounds the entire trial tail there by $O(r)$, and (2) gives the same for $x$. The residual divided by $r$ tends to zero at every fixed translated pair by (5), (22) and $\delta=o(r)$. This is also the residual of the limiting variation. Indeed in translated units $|u_k|\lesssim1+\sqrt{p_k}$ by (21), and two factors from (9) give summable domination in the mass bands on either side.

Vanishing on translated lines now gives
$$
             b_i=o(r)\quad\text{uniformly for }c_1r\le p_i\le c_2r   \tag{23}
$$
for any fixed $0<c_1<c_2$. A violating site could be kept at bounded offset in the same argument. In fact
$$
                        \sum_{p_i<r} b_i=o(r).                       \tag{24}
$$
To see it, cut each ray at a fixed large positive offset $k$ from its translated zero. By (23) the two endpoint masses of the trial differ from the optimal ones by $o(r)$ for fixed $k$. The latter are $O(\rho^k r)$ by (2). Equations (15) and (2) therefore bound both tail totals together by $O(\rho^k r)+o(r)$. On the finite number of intervening sites apply (23) again. First take the limit at fixed $k$, then increase $k$. This use of the gap excludes a second loss of mass beyond all the translated sites.

Keep only $V_i$ with $p_i\ge r$ in $a$, calling the result $a'$ and its scaled list $U'$. Then
$$
 \sum_v a'_v=o(r),\qquad \|U'\|_2^2=O(r)
$$
by normalization, (24) and $b_i\le 2p_i$ on the retained part. We show that $\|\mathcal A_N U'\|_2=o(\sqrt r)$.

* For outputs with $p_i\ge r$ use (5) and (22). The sum of squares for the original variation after division by $\sqrt{p_i}$ is $O_N(\delta)=o(r)$ since the bands have bounded multiplicity. The deletion changes the unscaled residual by $o(r)$ in Hilbert–Schmidt norm. Indeed both prescriptions are bounded from $\ell^1$ to trace class by boundedness of the row sizes and of $X$. Division by at least $\sqrt r$ is harmless.
* For outputs with $p_i<r$, first keep input bands with $r\le p_k\le 2^l r$ for fixed $l$. They have norm $o(\sqrt r)$ by (23). The remaining input contributes at most $C_N 2^{-c' l}\|U'\|_2$ by (20) and geometric summation, for some $c'>0$. Increase $l$ after taking the limit.

Equation (19) gives $\|U'\|_2^2=o(r)$. On the retained part this bounds the contribution to $D$ up to a fixed factor. The remainder is $o(r)$ by (24). The contradiction $r=o(r)$ proves the lower estimate, with the full linear term $S$.

## Paying no more than the bound

With a ground consider on column space the operators
$$
        A_y=\sqrt{P_y}\,X^{1/2},\qquad
        B_y=\sqrt{L_y}\,X^{-1/2}.
$$
The squared Hilbert–Schmidt norms add to $t-S(y)$, since the projected row cost for a row prescription $m$ is $m^*X^{-1}m$. Also $2\|A_y B_y^*\|_1=E(y)$ by taking the absolute value of $\sqrt{W_y}M$. At $x$, (3) gives $A_x^*A_x=B_x^*B_x$. Both maps are injective with dense range, so $A_x=U B_x$ for a unitary $U$. Trace duality gives
$$
 \begin{aligned}
 \delta(y)&\le\|A_y-U B_y\|_{\rm HS}^2\\
 &\lesssim \|\sqrt{P_y}-\sqrt P\|_{\rm HS}^2+
            \|\sqrt{L_y}-\sqrt L\|_{\rm HS}^2 .
 \end{aligned}                                                       \tag{25}
$$

For $H=P$ or $L$, first change just the sets $V_i$ where $b_i\le p_i$, calling the resulting operator $Q$. Comparing an eigenbasis of $Q$ on the left with one for $H$ on the right gives
$$
 \begin{aligned}
 \|\sqrt Q-\sqrt H\|_{\rm HS}^2
   &\le\|(Q-H)H^{-1/2}\|_{\rm HS}^2\\
   &\lesssim\|(Q-H)P^{-1/2}\|_{\rm HS}^2
    \lesssim\sum_{b_i\le p_i} b_i^2/p_i .
 \end{aligned}
$$
For the first inequality divide the mixed entries by $\sqrt{\lambda_Q}+\sqrt{\lambda_H}\ge\sqrt{\lambda_H}$. The second uses $H\ge cP$, so $P^{1/2}H^{-1/2}$ extends boundedly from its dense domain. The last uses bounded overlap of the rows and comparability of endpoint masses. This estimate includes switching on a singleton at a site where its old mass is zero.

Change the remaining sets by the inequality
$$
 \|\sqrt{H_y}-\sqrt Q\|_{\rm HS}^2\le\|H_y-Q\|_1
                         \lesssim\sum_{b_i>p_i} b_i .
$$
For the first step put $V=\sqrt{H_y}-\sqrt Q$. Testing $H_y-Q$ against $\operatorname{sign} V$ gives $\operatorname{Tr}|V|(\sqrt{H_y}+\sqrt Q)\ge\operatorname{Tr}V^2$, by evaluating on the eigenvectors of $V$. The second step adds the trace norms of rank-one terms. Together the two estimates prove $\delta(y)\lesssim D(y)$ by (25).

### Without a ground

In this case the active column graph is bipartite and the whole column graph has that same bipartition. Only finitely many rows can be inactive. Each is an alternating sum along an odd-length active path between its endpoints. This prescription identity holds for the projected row vectors, since they are all in the column span. Using this finite representation once saves a square root of the mass of the new row.

Restrict $R_x$ to active slots with infinite padding, choosing a unitary $U$ with $T_x U=R_x$ by (4). Write
$$
 R_y=[G_y,\ R_x B_0],\qquad
        m=\sum_{e\ {\rm inactive}} y_e,\qquad \|B_0\|^2\lesssim m ,
$$
where $G_y$ uses just the active slots. A column of $B_0$ is the fixed finite representation against the columns of $R_x$ multiplied by $\sqrt{y_e}$. Put
$$
 V=[I,B_0],\qquad J=(I+B_0B_0^*)^{-1/2}V .
$$
Then $JJ^*=I$ and $\|V-J\|\le\|B_0\|^2/2$. Trace duality against $UJ$ gives
$$
 \delta(y)\le\|R_y-T_y UJ\|_{\rm HS}^2
 \lesssim \|G_y-R_x\|_{\rm HS}^2+m^2+\|T_y-T_x\|_{\rm HS}^2 .
$$
For the second inequality insert $R_x V$ and $R_x J$ in succession. The two squared norms on the right cost at most a constant times the squared Hellinger distance on active sites. Here every active mass in $V_i$ is comparable to $p_i$ by (2) and finiteness of the exceptional core. Hence these terms cost $O(D(y))$. The same holds for $m^2$, since by Cauchy–Schwarz
$$
              \left(\sum b_i\right)^2
         \le D(y)\sum(p_i+b_i)\le3D(y).                             \tag{26}
$$
This finishes (1) and the asserted $\ell^1$ estimate.

## Three ways to use the answer

### Decide whether to trust square roots of tiny masses

For $a,b\ge0$ the expression $(\sqrt a-\sqrt b)^2$ is comparable to $(a-b)^2/(a+b)$, counted as zero if both vanish. Splitting a bounded set $V_i$ into single coordinates changes $b_i^2/(p_i+b_i)$ by at most a bounded factor when each summand retains $p_i$ in the denominator. Indeed the function $s^2/(p+s)$ is increasing and convex, vanishes at zero and satisfies $\phi(ks)\le k^2\phi(s)$ for $k\ge1$. Thus the two conditions in the theorem suffice by (1). Inactive mass itself contributes to squared Hellinger distance and is paid for by the uniform slack.

For necessity, remove one active row of mass $z$ with $z/p_i$ very small and renormalize the remaining probability. The slack stays zero, $D\lesssim z^2/p_i+z^2$ and the squared Hellinger distance is at least $z$. For an inactive row $e$ take $(1-\alpha)x+\alpha e_e$, writing $e_e$ for its point mass. Then
$$
      \Delta\le \sigma_e\alpha+C(\alpha^2/p_i+\alpha^2),
      \qquad \|\sqrt y-\sqrt x\|_2^2\ge\alpha .
$$
The two estimates on $D$ use $x(V_j)\lesssim p_j$ for the renormalization. Let $\alpha/p_i$ tend to zero. If the infimum of the inactive slacks is zero, these trials destroy a uniform comparison. In particular at a fixed inactive row of zero slack the loss would be exactly of order $\alpha^2$. This is a conditional assertion about that row.

The exponent in (26) needs no exceptional row. Taking traces in the covariance equality shows that the total mass on each side is $1/2$. Multiply the column masses by $1+s$ and the row masses by $1-s$. The trial stays normalized,
$$
                  \|y-x\|_1=|s|,\qquad
                  E(y)=t\sqrt{1-s^2}.
$$
This gives the sharp exponent on every graph in the theorem.

### Recover the cost of cutting from the cost of adding

Specialize to the [single bare end theorem](https://github.com/Jason1649/Math/blob/9406242621a36c94c85a36883f196c2ffddb6ff9/research/schur-idempotent-norms/ray-terminal.tex#L29-L88) with $t_*<t<\lambda$. Here $t_*=1.27507412558577\ldots$ is the free-singleton transition. The bare tail has norm $4/\pi<t$ by the [cutoff proof](https://github.com/Jason1649/Math/blob/9406242621a36c94c85a36883f196c2ffddb6ff9/research/schur-idempotent-norms/balance.tex#L198-L205). Keep the working orientation and cut origin of that theorem, transposing the ungrounded end. Write $q$ for its geometric ratio. Its constants $c_-$ and $c_+$ are the extrema of the leading amplitude over the optimizing probabilities. By uniqueness they coincide. Consequently
$$
         \lim_{n\to\infty}\frac{\|G_n^+\|_{\rm Schur}-t}
                                  {t-\|G_n^-\|_{\rm Schur}}
                          =\frac{C_\epsilon(q)}{A(q)},
$$
where $\epsilon=0$ with a ground and $1$ otherwise. No core-dependent amplitude remains. In the [general attachment formula](https://github.com/Jason1649/Math/blob/9406242621a36c94c85a36883f196c2ffddb6ff9/research/schur-idempotent-norms/ray-terminal.tex#L153-L165) the first change is simply $c q^n\Phi_q(B)$ up to its stated error, with the same $c$ for both signs. The exterior bound on the attachment is still required.

### Measure an optimizer without knowing where to look

Give a bounded reward $g_v$ per unit mass at each site, and set
$$
             T(g)=\sup_y\big(E(y)+\langle g,y\rangle\big).
$$
One can make this change in the trace problem without changing the mask. The derivative at zero in the supremum norm is $x$, with uniform quadratic remainder by (26). Thus the optimal mass of an arbitrary set can be read by rewarding it slightly. The following sharper estimate gives the order of that remainder even for rewards supported far out or just on unused rows.

For a column put $\sigma_v=0$. If $v\in V_i$, define
$$
 \Psi_v(s)=\sup_{a\ge-x_v}\{sa-a^2/(2p_i)\}
       =\begin{cases}
           p_i s^2/2 & p_i s\ge-x_v,\\
           -s x_v-x_v^2/(2p_i) & p_i s<-x_v .
         \end{cases}
$$
For $\|g\|_\infty$ sufficiently small we have
$$
 T(g)-t-\langle x,g\rangle\ \asymp\
  \min_{\inf g\le\beta\le\sup g}
                  \sum_v\Psi_v(g_v-\sigma_v-\beta),                 \tag{27}
$$
where the comparison includes zero. A row of zero mass begins to earn a positive term in the sum precisely when its reward exceeds both the common adjustment and its slack taken together.

To prove this, take the signed changes $a_v=y_v-x_v$. The linear gain after slack is $\sum_v(g_v-\sigma_v)a_v$. By the bounded splitting used above the remaining cost lies between fixed positive multiples of $\sum_v a_v^2/(p_i+|a_v|)$. Subtract $\beta$ in the given interval from each net reward. For the upper bound drop $\sum a_v=0$. A coordinate with $|a_v|\ge p_i$ can make no positive contribution for sufficiently small rewards. Indeed either $x_v>0$ and the slack vanishes or $x_v=0$ and $a_v\ge0$. On the rest use a fixed positive multiple of $a_v^2/(2p_i)$ as a lower bound for the cost. Its conjugate under the same constraint is comparable to $\Psi_v$ uniformly. To see this, increasing the quadratic coefficient by a factor $k\ge1$ decreases the supremum by at most a factor $k$, by testing the old change divided by $k$.

For the reverse bound minimize the sum in (27). Its derivative is the negative sum of the maximizing changes
$$
                a_v=\max\{-x_v,p_i(g_v-\sigma_v-\beta)\}.
$$
They are summably dominated, and their sum is nonnegative at the left endpoint and nonpositive at the right. Choose a minimizing $\beta$ where it vanishes. These changes give a probability. Multiplying them by a sufficiently small fixed positive constant makes the upper estimate for their cost at most that same constant times the quadratic penalty used in (27). This proves the reverse inequality.

For example a small positive reward $\epsilon$ on a single active column of very small mass $p_i$ gives a remainder of order $p_i\epsilon^2$. For the upper bound take $\beta=0$. For the lower one keep the rewarded column and a second fixed active column in (27). Completing the square gives the assertion. The usual supremum norm error estimate would have forgotten the factor $p_i$.

## What the experiment cannot tell us

The theorem describes **one** fixed mask, including every mark made available on it. Constants can depend on that mask and its exterior gap. It gives neither a uniform numerical test of entry into the bare regime nor a decision on infinitely many active marks. In particular, the [366 fork continuations under discussion](https://github.com/Jason1649/Math/blob/9406242621a36c94c85a36883f196c2ffddb6ff9/research/schur-idempotent-norms/ray-rigidity.md#L235-L237) already had uniqueness. For those continuations the new information is how a trial can differ from that unique probability and what the discrepancy costs. Recovering the column Gram from just the equal-price equations on translated profiles is still a different problem. It is the place to seek a proof or a counterexample to persistence.
