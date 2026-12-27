# What one incoming response determines

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

## A boundary uniqueness theorem

Use the [two-sided profiles](ray-rigidity.md#two-sided-profiles) on $\mathbb Z$. Throughout,
$$
 w_i\asymp p_i\asymp p_{i+1}>0,\qquad 0\le z_i\lesssim p_i,\qquad
 p_{i+k}\le M\rho^k p_i\quad(k\ge0),\qquad \rho<1.                 \tag{1}
$$
All implicit constants may depend on these fixed bounds. Write $P=\operatorname{diag}p$, $v_i=\delta_i-\delta_{i+1}$, $L=\sum_i w_i v_i v_i^*+\operatorname{diag}z$. Write $X$ for the column Gram from grounded exhaustion, $Y=X^{-1}$. The prices are $X_{ii}$ on columns, $v_i^*Yv_i$ on edges, and $b_i=Y_{ii}$ on singletons. The first two prices must equal $t$. At a set $S$ of available marks require $b_i\le t$, with equality where $z_i>0$. Off $S$ require just $z_i=0$. We may always take $S$ to be the positive support of $z$.

At frequency $s>0$ let $J_i(s)$ be the conductance entering column $i$ from its left, with shunts $z_k+s^2/p_k$ at the earlier columns,
$$
 J_{i+1}(s)^{-1}=w_i^{-1}+(J_i(s)+z_i+s^2/p_i)^{-1},\qquad
 F_i(s)=\frac{J_i(w_{i-1}s)}{w_{i-1}} .
$$
Thus $F_i$ is unchanged by multiplying all masses by a common positive number. Use the norm
$$
                \|f\|_*=\int_0^\infty\frac{|f(s)|}{1+s^2}\,d\mu,
                 \qquad d\mu=\frac2\pi\,ds .
$$

**Theorem 1.** Among profiles satisfying the price equations, $t$, the one function $F_0$ and the available marks at $i\ge0$ determine **the entire mass list up to scale**, including the past. In fact, normalize two profiles $x,x'$ by $w_{-1}=w'_{-1}=1$. If their available sets agree on $0\le i<n$, put
$$
 H_+=\sum_{i\ge0}\frac{(p'_i-p_i)^2+(w'_i-w_i)^2+(z'_i-z_i)^2}{p_i+p'_i},
 \qquad
 D_n=\sum_{0\le i<n}\big(z_i(t'-b'_i)+z'_i(t-b_i)\big).
$$
Then $D_n\ge0$ and
$$
          H_++D_n\ \lesssim\ \|F'_0-F_0\|_*^2+|t'-t|^2+\rho^n .       \tag{2}
$$
Here $n=\infty$ is allowed. It suffices that each profile's singleton prices be feasible on the positive support of the other within the indicated interval.

In particular compare with the [geometric bare solution](lambert.tex#L65-L102) at the same price $t_*\le t<\sqrt2$. Denote its input by $F^\circ_t$ and its edge and column ratios by $d,q$. Then
$$
 H_++g(t)\sum_{i\ge0}z_i\ \lesssim\ \|F_0-F^\circ_t\|_*^2,
 \qquad g(t)=t(1-F(\sqrt q)),
$$
where $F$ without a subscript is the odd divisor series. This estimate applies for arbitrary mark sets. One **exact** match to that response anywhere forces the bare profile at every index.

## Comparing two tails by a splice

Use $x$ strictly to the left of the cut and $x'$ from column zero onwards in a third list $y$, keeping the common crossing edge. It satisfies (1), with adjusted constants, since $p_0,p'_0\asymp1$. Differences from $x$ have finite squared distance $H_+$ in the sense of [the trace deficit](ray-rigidity.md#the-trace-deficit). Thus, with $g_v$ denoting any of the three prices,
$$
 c H_+\le \sum_{v\ {\rm on\ the\ right}}
                 (x'_v-x_v)(g_v(x)-g_v(y))                            \tag{3}
$$
for a uniform $c>0$. No price equation on $y$ is assumed.

On the right, the electrical networks of $x'$ and $y$ differ only by the input at zero. For the two Green matrices $G',G^y$ the resolvent identity gives
$$
    G^y_{ij}-G'_{ij}=(F'_0-F_0)G^y_{i0}G'_{0j}\quad(i,j\ge0).
$$
Each of the two entries with index pair $(0,i)$ is bounded by
$C\min(1,(p'_i/s)^2)$. Indeed for $i>0$ use the [left propagation bound](ray-rigidity.md#entries-seen-from-the-far-right), which bounds the product of regressions by $C p'_i/p'_0$, and the diagonal bound at $i$. For $i=0$ use the diagonal bound directly. Therefore
$$
                  |g_v(y)-g_v(x')|\lesssim \|F'_0-F_0\|_* .
$$
For the column integrand include $s^2/(p'_i)^2$ in front of the product, using $p'_i\lesssim1$. For the edge use adjacent comparability. The same estimates on the diagonals, or the uniform operator bounds, give bounded prices on all three lists.

Now insert $g_v(x')$ in (3). The common price changes cost $O(|t'-t|\sqrt{H_+})$ by Cauchy–Schwarz and summability. The singleton corrections through $n-1$ contribute exactly $-D_n$ by complementarity. From $n$ on their absolute sum is $O(\rho^n)$. The splice error is $O(\sqrt{H_+}\|F'_0-F_0\|_*)$ by the same Cauchy–Schwarz bound. Absorb half of the left side to get (2). In the equality case with $n=\infty$ we have identical mass lists on the right. To recover the left we use the whole frequency dependence.

## Recovering the Jacobi coefficients

Put
$$
 A=P^{1/2}LP^{1/2},\qquad
 a_j=p_j(w_{j-1}+w_j+z_j),\qquad c_j=w_j\sqrt{p_jp_{j+1}}.
$$
This Jacobi matrix has diagonal $a$ and off-diagonal $-c$. In any fixed units, let $m_j(s)$ be the last diagonal of the inverse of $A+s^2 I$ restricted to $(-\infty,j]$, using the principal restriction before inversion. All these values are limits of finite intervals, by ordinary elimination or by the variational formula for the inverse and $A\asymp P^2$ in form sense. In the latter argument finite sequences are dense in the form domain with norm equivalent to $\|v\|_2+\|Pv\|_2$.

Two scalar Schur complements give
$$
 J_i(s)=w_{i-1}-w_{i-1}^2p_{i-1}m_{i-1}(s),\qquad
 m_j(s)^{-1}=s^2+a_j-c_{j-1}^2m_{j-1}(s).
$$
Indeed in the principal restriction the outgoing edge to the test column is still present on the last diagonal. We have $0<m_j\le s^{-2}$ and $s^2m_j\to1$ at infinity. Consequently the normalized input $F_i$ determines, in units with $w_{i-1}=1$, successively
$$
 p_{i-1}=\lim_{s\to\infty}s^2(1-F_i(s)),\quad
 m_{i-1}=(1-F_i)/p_{i-1},\quad
 a_j=\lim_{s\to\infty}(1/m_j-s^2),\quad
 c_{j-1}^2=\lim_{s\to\infty}s^2(s^2+a_j-1/m_j).
$$
At each stage the last identity in the preceding display for the Schur complements recovers $m_{j-1}$ as a function. This identifies the entire left Jacobi matrix. Positivity fixes each $c_j$.

In Theorem 1 we already have equality of the masses on the right, so $c_{-1}$ agrees too. Thus the full Jacobi matrices agree. The price equations now give
$$
                    t p_i=(\sqrt A)_{ii} .                            \tag{4}
$$
For example the right side is the integral of $1-s^2[(A+s^2I)^{-1}]_{ii}$ against $d\mu$, which by the column formula is $p_i X_{ii}$. Hence all column masses agree. The $c_i$ give all edge masses, and the $a_i$ give the singleton masses. This proves Theorem 1.

## A single return forces a periodic limit

**Theorem 2.** Suppose a two-sided profile satisfying the price equations and (1) has $F_i=F_{i+k}$ for some $i$ and some integer $k>0$. Every backward limit, taken by translating to sites going to $-\infty$ and normalizing there, has periodic triples
$$
                  (p_{j+1}/p_j,\ w_j/p_j,\ z_j/p_j)
$$
of period dividing $k$. Their geometric mean column ratio is
$\alpha^{1/k}$ with $\alpha=w_{i+k-1}/w_{i-1}<1$. No repetition of the available marks is assumed.

**Proof.** The reconstruction at the two cuts gives
$$
           a_{j+k}=\alpha^2 a_j\quad(j<i),\qquad
           c_{j+k}=\alpha^2 c_j\quad(j<i-1).
$$
These equalities are invariant under renormalization and hold on the entire line in any backward limit. Such limits exist by (1), preserve the prices by [continuity](ray-rigidity.md#entries-seen-from-the-far-right), and inherit any uniform block condition on the shunts. Translation through $k$ now multiplies the whole Jacobi matrix by $\alpha^2$. By (4) it multiplies $p_j$ by $\alpha$, then $w_j$ and $z_j$ by the same factor. The forward decay in (1) forces $\alpha<1$. $\square$

**Corollary 3.** On persistent translated limits in the [366 remaining cylinders](fork-boxes.md#effect-on-the-rank-question), the normalized responses are separated from the bare one and from their translates at distances $1,2,3,4$. In fact there are finitely many positive rational frequencies $s_r$ and $\epsilon>0$ such that **at every sufficiently late cut** of any such persistent optimizer,
$$
 \max_r |F_i(s_r)-F_t^\circ(s_r)|\ge\epsilon,\qquad
 \max_r |F_i(s_r)-F_{i+k}(s_r)|\ge\epsilon\quad(k=1,2,3,4).             \tag{5}
$$
The same set of samples works at every index in the two-sided limits. The sample and separation constants here are existential.

Indeed the persistent limits lie in a [compact shift-invariant family](ray-current.tex#L109-L166) satisfying (1), at prices in a fixed compact subinterval above $t_*$. In this family a fixed positive relative singleton mass occurs in every block of some fixed length, by the [small-block theorem](sided-middle.tex#L55-L87). We may use uniform bounds for actual forks after the initial segment. The core is fixed, the prices have a gap above the fully marked path and a positive gap below $\sqrt2$, and each mask has an active ground. In particular the path to an active ground in the proof of the left input bound can be taken uniformly for the relevant forks. To see this last assertion, otherwise take a convergent subsequence of masks and optimizing probabilities. The probabilities are uniformly tight by the [Chebyshev bound](rank.tex#L118-L155), so converge in $\ell^1$ on the common vertex set with zero padding. The trace value converges by truncation and continuity in the square roots of the masses. Each finite test on the limiting mask persists, so the limiting probability is maximizing. The [support theorem](balance.tex#L176-L183) gives an active mark and positive masses on the finite path to it. This contradicts failure of uniformity. Equivalently use compactness and an open cover by strict lower bounds on these finitely many masses.

Theorem 1 excludes equality to the bare input. Theorem 2 and the [periodic exclusion](ray-periods.md#the-periodic-question) exclude each indicated exact return, since the backward limit still has positive shunts. Evaluation at any fixed frequency is continuous on the normalized family by the [resistance bounds](fork-prices-tail.tex#L69-L160). The same bounds pass responses from actual late cuts to their limits. The bare response varies continuously with $t$. For each forbidden equality, a failure is detected at some rational frequency by continuity in $s>0$. A finite subcover, followed by reducing the strict margins, gives (5).

This consequence concerns the responses themselves. It gives a test even when the available mark sets differ to the right of the two cuts. Theorem 1 alone would require feasibility on the opposite positive supports to compare those two futures.


## Transport of a signed comparison

There is also an exact identity between consecutive cuts. We give both a pairing and a scalar pressure version since they have different terms when the mass unit changes.

Compare a profile and a reference in **fixed physical units**. Indicate the reference by a bar, differences by $\Delta=$ actual minus reference, and use a superscript $+$ for the next cut. At the current column write
$$
 j=J_i,\quad f=j+z+s^2/p,\quad
 l=(w+f)^{-1},\quad \nu=wl,\quad
 j^+=w(1-\nu),\quad h=G_{ii},\quad h^+=G_{i+1,i+1}.
$$
Here $G=(L+s^2P^{-1})^{-1}$, and $p,w,z$ are the three local masses. Put $a=v_i^*Gv_i$. Elimination gives $h=l+\nu^2 h^+$, $a=l+(1-\nu)^2 h^+$. Then at every frequency
$$
 \Delta j^+\Delta h^+-\Delta f\Delta h-\Delta w\Delta a
   = l\bar l(\Delta f+\Delta w)^2+
      (\Delta\nu)^2(h^+/\bar l+\bar h^+/l).                            \tag{6}
$$
Indeed $\Delta j^+=\nu\bar\nu\,\Delta f+(1-\nu)(1-\bar\nu)\Delta w$.
On substituting for $h,a$, the terms with $\Delta l$ give the first square. Use
$\nu\Delta f-(1-\nu)\Delta w=-\Delta\nu/\bar l$
and its counterpart with the bars reversed for the second.

For example, fix $t\ge t_*$ and take a bare reference at this price. Use $p_i$ as unit separately at each cut. Define $D_i(r)=-\int \Delta j\Delta h\,d\mu$ in those units when the reference mass at $i$ is $r$ in the same units. In (6) take $r=1$. Writing $\mathcal S_i$ for the integral of the right side, we obtain
$$
        D_i(1)-q_i D_{i+1}(q/q_i)=\mathcal S_i+g(t)z_i/p_i ,
             \qquad q_i=p_{i+1}/p_i.                                  \tag{7}
$$
Indeed the edge price difference integrates to zero, and when $z_i>0$ the integrated singleton difference is $g(t)$. Common rescaling by a factor $a$ multiplies the integrated pairing by $a$. Integrability follows from bounded inputs, $h=O(s^{-2})$ at infinity and bounded inverse diagonals near zero. The shifted argument $q/q_i$ is necessary even if all masses decay exponentially.

## A scalar test for any stationary law

Keep physical units momentarily. For a given input $j$ and right tail $x$ satisfying (1) there, use the pressure
$$
 \begin{aligned}
 C(j,p,w,z)&=\int\log\left(1+\frac{p(j+z+w)}{s^2}\right)d\mu
                    -t(p+w+z),\\
 V(j,x)&=\sum_{i\ge0}C(J_i,p_i,w_i,z_i)
 \end{aligned}                                                       \tag{8}
$$
with $J_0=j$ and all subsequent inputs computed on that tail. The sum converges absolutely since $J_i\le w_{i-1}$ and $\int\log(1+a^2/s^2)d\mu=2a$. This is the [conditional pressure](ray-tangent.tex#L210-L245) written in elimination order.

**Lemma 4.** The tail of any price profile maximizes (8) at its own input against every other tail supported on the available marks and satisfying (1) with any constants. Furthermore, if $h=G_{00}$ for that profile, then
$$
                  V(j,x)=\int (j-s\partial_s j)h\,d\mu.                \tag{9}
$$

**Proof.** Compare on a principal interval, keeping all left masses and the crossing edge fixed. Use the pressure with the input from that finite left part. The energy $2\operatorname{Tr}(PX)$ is the integral of
$\log\det(I+P^{1/2}LP^{1/2}/s^2)$ by the scalar logarithm formula. Ordinary elimination sums precisely the logarithm terms in (8), with the last outgoing edge grounded. All terms from left pivots cancel. By the [trace inequality](ray-rigidity.md#the-trace-deficit) the energy difference, trial minus actual, is at most the pairing of the mass changes with the finite prices at the actual list. Subtract the linear mass penalty. The pressure difference converges by summable domination, as do the price pairings by (1) and the uniform Gram bounds. In the limit the upper bound is nonpositive by the price equations. This also proves the assertion for the bare profile with all marks available when $t\ge t_*$.

At fixed $x$ changing $j$ to $\tilde j$ adds exactly
$\int\log(1+h(\tilde j-j))\,d\mu$ by the rank-one determinant identity on the right. This holds first on the finite interval, then in the limit by the same argument. For nearby inputs comparable to $j$ the integrand is dominated by a constant times $h|\tilde j-j|$. Now
$V(j,\lambda x)=\lambda V(j(\lambda\,\cdot)/\lambda,x)$.
Differentiate at the maximizing $\lambda=1$. The bound $0\le s\partial_s j\le2j$ follows from the Jacobi formula above by spectral calculus, or from the positive mixture in the [one-sided cut](sided-middle.tex#L104-L133). It justifies differentiating the integral by domination. This proves (9). $\square$

Take any stationary law of ratios satisfying the equations with fixed $t\ge t_*$. At each cut choose units $\lambda_i=w_{i-1}q/d$ so that the bare masses there would be $p=1,w=d$. Let $j_i=J_i(\lambda_i\,\cdot)/\lambda_i$, use $p,w,z$ for the three masses in these units, and put $Q_i=\lambda_{i+1}/\lambda_i=w_i/w_{i-1}$. Write $V_i$ for (8) in the new units. If $j^\circ,h^\circ,V^\circ$ are the bare data, set
$$
 B(j)=V^\circ+\int h^\circ(j-j^\circ)\,d\mu,\qquad
 U_i=B(j_i)-V_i,\qquad
 T_i=B(j_i)-C(j_i,p,w,z)-Q_i B(j_{i+1}).
$$
For a test using the bare tail at this cut, define
$$
 H_i=\int \left[h^\circ(j_i-j^\circ)-\log(1+h^\circ(j_i-j^\circ))\right]d\mu.
$$
Then $U_i\le H_i$ by Lemma 4 and the same determinant identity. One may replace $H_i$ by $B(j_i)-V(j_i,y)$ for any other admissible trial $y$, possibly depending on the profile. In particular the trial may use any subset of the positive shunts with changed masses.

**Proposition 5.** For any bounded stationary multipliers $A_i$ with $A_i\ge Q_{i-1} A_{i-1}$,
$$
    \mathbb E\left[A_i T_i-(A_i-Q_{i-1}A_{i-1})H_i\right]\le0 .       \tag{10}
$$
For example $A_i=\sum_{k\le i}\lambda_i/\lambda_k$ is bounded by (1) and makes the factor of $H_i$ exactly one, even when some ratios exceed one.

Indeed $U_i=T_i+Q_iU_{i+1}$ by (8) and homogeneity. Multiply by $A_i$ and take expectations. The left side in (10) is exactly the negative of the mean improvement over the chosen trial, weighted by $A_i-Q_{i-1}A_{i-1}$. Here the trial rule is stationary and its pressure is assumed integrable, automatic for the bare choice. For that choice and the indicated sum giving weight one, the inequality is **strict** if the shunt at the origin is positive with positive probability. In fact equality of the optimal and trial pressures would give zero trace deficit for replacing the right part. On the finite windows in Lemma 4 the exact gap between linearization and energy is the one-sided deficit. Its limit is comparable to the squared distance by [the finite-distance estimate](ray-rigidity.md#the-trace-deficit) applied to the splice. That distance is positive if the original shunt at the cut is positive.

Equations (7) and (10) are necessary tests. To exclude persistence by (10), it would suffice to prove a nonnegative lower bound on its left side for the bare comparison using the electrical evolution and the local price constraints. No such lower bound is assumed here.
