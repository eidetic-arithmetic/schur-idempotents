# Recovering an incidence ray from its column Gram

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

## Two-sided profiles

Take positive column masses $p_i$, positive forward edge masses $w_i$ and nonnegative singleton masses $z_i$ on $\mathbb Z$. Assume
$$
 w_i\asymp p_i\asymp p_{i+1},\qquad z_i\lesssim p_i,\qquad
 p_{i+k}\le M\rho^k p_i\quad (k\ge0),\qquad 0<\rho<1.                 \tag{1}
$$
These are the [bounds for translated optimizers](ray-current.tex#L109-L166). In this note the constants in (1) are fixed. All estimates are uniform in the profile and its common scale. We require no equations for the prices. Put $P=\operatorname{diag}p$, $v_i=\delta_i-\delta_{i+1}$, and
$$
 L=\sum_i(w_i v_i v_i^*+z_i\delta_i\delta_i^*),\qquad
 X=P^{-1/2}(P^{1/2} L P^{1/2})^{1/2}P^{-1/2},\qquad Y=X^{-1}.
$$
Use the limits of principal intervals with both outgoing edges retained as connections to ground.

**Theorem 1.** The column Gram $X$ determines $p,w,z$ up to a common multiple. There is no assumption that the ratios converge on either side. In fact for any two profiles as above, writing
$$
 s_i=(\log(p_{i+1}/p_i),w_i/p_i,z_i/p_i),
$$
we have
$$
             \|s'-s\|_\infty\le K\sup_{i,j}|X'_{ij}-X_{ij}|.           \tag{2}
$$

[Theorem 2](#a-uniform-estimate-on-finitely-many-diagonals) recovers variations of the masses using finitely many diagonals of $\delta L-X\,\delta P\,X$. It gives [uniform curvature in the square-root mass scale](#the-trace-deficit). This extends the [recovery near a geometric law](ray-linear.md#recovering-the-masses). The last step of a rigidity proof would still have to control the Gram from the **prices**, which only prescribe its diagonal, the edge costs in $Y$ and some singleton costs.

## Entries seen from the far right

For $s\ge0$ let $J_i(s)$ be the incoming conductance from the left, with additional shunts $s^2/p_k$ at each earlier site. Define
$$
 C_i=J_i(0),\quad
 J_{i+1}(s)^{-1}= w_i^{-1}+(J_i(s)+z_i+s^2/p_i)^{-1},\qquad
 \eta_i(s)=\frac{w_i}{w_i+J_i(s)+z_i+s^2/p_i}.
$$
At $s=0$ we have $C_i\asymp p_i$. Indeed $C_i\le w_{i-1}$ and the resistance of the left path to ground is at most $\sum_{k<i}1/w_k\lesssim 1/p_i$. Use $h_0=1$ and
$$
            h_i/h_{i+1}=\eta_i(0).
$$
In particular $h$ is increasing and
$$
 w_{i-1}(h_i-h_{i-1})=C_i h_i,\qquad
 C_{i+1}h_{i+1}=(C_i+z_i)h_i,\qquad Lh=0.
$$
It follows that
$$
                  h_i/h_j\lesssim p_j/p_i\quad(i\le j).               \tag{3}
$$

We recall the operator details. Uniformly on finite principal intervals one has $L\asymp P$ as forms. For the lower bound, write each coordinate as the sum of differences from the left ground. After multiplying by $\sqrt{p_i}$, the resulting bound on the sequence uses convolution by $O(\rho^{k/2})$ on the edge differences multiplied by the square roots of their weights. The upper bound follows from (1). Monotonicity of the positive square root gives $X\asymp I$ and $Y\asymp I$ there. The Green matrix $G(s)=(L+s^2P^{-1})^{-1}$ at $s>0$ has the usual finite-interval limit. Indeed its two incoming resistances have limits by grounding exhaustion. Independence from distant endpoint data follows also from the [resistance bounds](fork-prices-tail.tex#L69-L160), since the left and right resistance widths are at most $O(1/p_a)$ and $p_b/s^2$ at the two endpoints $a,b$. The same left bound gives the limit for $C_i$.

On these intervals, and in their limit, for $i<j$,
$$
 G_{ij}=G_{jj}\prod_{k=i}^{j-1}\eta_k(s),\qquad
 G_{jj}\asymp p_j^{-1}\min(1,p_j^2/s^2).
$$
The first identity is elimination, and the second estimate follows by bounding both incoming conductances by the incident weights and keeping the left lower bound. Each series connection $S(w,u)=wu/(w+u)$ is 1-Lipschitz in $u\ge0$. Therefore
$$
 0\le J_k(s)-C_k\le s^2\sum_{a<k}1/p_a\lesssim s^2/p_k,\qquad
 0\le \log\frac{\eta_k(0)}{\eta_k(s)}\lesssim s^2/p_k^2.
$$
Consequently the product for $G_{ij}$ is at most $h_i/h_j$ and is comparable to $h_i/h_j$ for $0<s\le p_j$, uniformly in $i,j$, by summing the logarithms. For $s>p_j$, the last factor improves the upper bound by $O((p_j/s)^2)$.

With $d\mu=2\,ds/\pi$, the [Green formulas](fork-prices-tail.tex#L28-L45) now give
$$
 \begin{aligned}
 Y_{ij}&=\int G_{ij}\,d\mu\asymp h_i/h_j,\\
 -X_{ij}&=\int \frac{s^2}{p_i p_j}G_{ij}\,d\mu
             \asymp \frac{p_j h_i}{p_i h_j}\qquad(i<j).
 \end{aligned}                                                        \tag{4}
$$
For example, after $s=p_j u$, the second integrand including $du$ is bounded by a constant times $(p_j h_i)/(p_i h_j)$ times $\min(u^2,u^{-2})$. The diagonal formula for $X$ has integrand $p_i^{-1}(1-s^2G_{ii}/p_i)\lesssim p_i^{-1}\min(1,p_i^2/s^2)$. These bounds hold on each interval with its own $h$, which obeys (3) there. They justify the limit of every entry and continuity under coordinatewise convergence of normalized profiles by the endpoint bounds. They also give $XY=I$ and $XPX=L$ entrywise by absolute convergence uniformly in the exhaustion. For the second identity, with $i,j$ fixed and $k$ far to the left, bound $p_k|X_{ik}X_{kj}|$ by $O_{i,j}(p_k^{-3})$ using (3) and (4). On the right use summability of $p_k$. The bounded inverse assertion follows by the uniform form bounds.

For fixed $i,k$ one has
$$
       \lim_{j\to+\infty}\frac{p_k X_{kj}}{p_i X_{ij}}
                              =\frac{h_k}{h_i}.                      \tag{5}
$$
Indeed the two products for $G_{kj},G_{ij}$ differ by finitely many factors or their reciprocals, with quotient tending to $h_k/h_i$ as $s\downarrow0$. In each integral the fraction from $s>U p_j$ is $O(1/U)$ for $U\ge1$, by (4) and its integrable majorant. First fix $U$, use $p_j\to0$, then let $U$ grow. For $j>i$ and **all** $k$ the absolute quotient on the left is at most $K h_k/h_i$. For $k\le j$ this follows from (4), including $X_{jj}\asymp1$. For $k>j$ it is at most $K h_j^2/(h_k h_i)$ by the same estimates.

## A scalar equation for invisible variations

Suppose $0\le a<1$ and a real sequence $f$ satisfies
$$
 |f_k|\lesssim p_k^a+p_k^{-a},\qquad
     (X\operatorname{diag}(p f)X)_{ij}=0\quad(j\ge i+2).              \tag{6}
$$
Then $f$ is constant. In particular $f=1$ meets the hypotheses. Here and in this argument the constant in the growth condition may depend on the normalization.

To prove it, divide the zero entry by $p_i X_{ij}$ and let $j\to+\infty$. The result is $X(fh)=0$. The needed domination follows from (5) and
$$
 \sum_k |X_{ik}| h_k(p_k^a+p_k^{-a})\lesssim_a
                                  h_i(p_i^a+p_i^{-a}).                \tag{7}
$$
For $k>i$ use $|X_{ik}|h_k\lesssim (p_k/p_i)h_i$. For $k<i$ the bound is $O((p_i/p_k)h_i)$ by monotonicity of $h$ and (4). Both geometric sums converge since $a<1$.

Now $L(fh)=0$ by applying $XPX$ to $fh$. Indeed (7) reduces absolute convergence of the double sum to finiteness of
$$
       \sum_k |X_{ik}|p_k h_k(p_k^a+p_k^{-a}).
$$
At the left end $|X_{ik}|p_k\lesssim_i h_k$ and $h_k\lesssim 1/p_k$ by (3). At the right end use boundedness of $p_k$ and (7). Subtracting $f_i(Lh)_i=0$ from $(L(fh))_i=0$ shows that
$$
               w_i h_i h_{i+1}(f_{i+1}-f_i)
$$
is independent of $i$. It tends to zero at $-\infty$ by the bound $O(p_i^{a-1})$. This proves the claim.

For two profiles with the same $X$, first apply the argument with $f=1$ to each to obtain $Xh=Xh'=0$. The formula (5) for each profile gives $h'_i/p'_i$ proportional to $h_i/p_i$. We can also apply $XPX$ to $h'$ to give $Lh'=0$. Indeed $\sum_l |X_{kl}|h'_l=2X_{kk}h'_k$ by the off-diagonal signs and $Xh'=0$. Thus the double sum is absolutely convergent, using at the left end $|X_{ik}|p_k\lesssim_i h_k$ and boundedness of $h'_k$, and at the right end boundedness of $p_k$ and the same equality for $i$. The quantity
$$
          w_i(h_i h'_{i+1}-h'_i h_{i+1})
$$
is constant by $Lh=Lh'=0$, and tends to zero at $-\infty$ since $w_i h_{i+1}$ stays bounded there and $h'_i\to0$. Hence $h'$ is proportional to $h$, so $p'$ is proportional to $p$. The mass identity $XPX=L$ recovers the same factor for $w$ and $z$.

## Proof of the uniform inverse bound

Suppose (2) fails. Take pairs of profiles with $\epsilon=\|s'-s\|_\infty>0$ and $\sup|X'-X|=o(\epsilon)$. Translate to a site with $|s'_0-s_0|\ge\epsilon/2$, normalize $p'_0=p_0=1$, and take coordinatewise limits, possible by (1). The two limiting Grams agree since $\epsilon$ is bounded. The uniqueness just proved forces identical limiting profiles. Thus $\epsilon\to0$.

Pass to a further subsequence on which $(s'-s)/\epsilon$ converges at every site. The normalized mass differences $(p'-p,w'-w,z'-z)/\epsilon$ have pointwise limits $(\dot p,\dot w,\dot z)$, since each fixed mass is a smooth function of finitely many ratios. The limiting $f_i=\dot p_i/p_i$ has at most linear growth because $|\log(p'_i/p_i)|\le\epsilon |i|$. We claim
$$
                         \dot L=X\dot P X                            \tag{8}
$$
for the limiting matrices. In fact expand
$$
 L'-L=X(P'-P)X+(X'-X)P'X'+XP'(X'-X).
$$
After division by $\epsilon$ the last two terms tend to zero at any fixed entry. Indeed $\sum_k p'_k |X'_{kj}|$ and $\sum_k p'_k |X_{ki}|$ are uniformly bounded there by (3), (4) and $p'_k/p_k\le\exp(\epsilon|k|)$ for all sufficiently small $\epsilon$. For example $p_k|X_{ki}|\lesssim_i \rho^{|k|}$ on both tails by (3) and (4), so take $e^\epsilon\rho\le\sqrt\rho$. For the first term use
$$
         |p'_k-p_k|/\epsilon\le |k|\exp(\epsilon|k|)p_k
$$
and the same exponential domination. This proves (8). Now (6) applies with, for example, $a=1/2$. Thus $f$ is constant, zero by the normalization. Consequently $\dot L=0$ too. All the limiting ratio differences are zero, contrary to the choice of center. This proves Theorem 1.

## A uniform estimate on finitely many diagonals

For a variation $(\dot p,\dot w,\dot z)$ define
$$
 f_i=\dot p_i/p_i,\quad
 d_i=(\dot w_i-f_i w_i)/p_i,\quad e_i=(\dot z_i-f_i z_i)/p_i,\qquad
 R=\dot L-X\dot P X.
$$

**Theorem 2.** For $r=2,\infty$ there are $N,K$ depending only on (1) such that
$$
 \| (f_{i+1}-f_i,d_i,e_i)_i\|_{\ell^r}
      \le K\sum_{n=0}^N \| (R_{i,i+n}/p_i)_i\|_{\ell^r}.              \tag{9}
$$
For any fixed $0<|\theta|<1$, with constants now allowed to depend on $\theta$, one also has
$$
 \|(p_i^\theta(f_i,d_i,e_i))_i\|_{\ell^r}
      \le K\sum_{n=0}^N \|(p_i^{\theta-1}R_{i,i+n})_i\|_{\ell^r}.       \tag{10}
$$
In each statement assume the norm on the left is finite. The reverse bounds hold for each fixed $N$ with possibly different constants.

**Proof.** Consider only $n\ge2$ at first, so $\dot L$ drops out. In (10) put $u_i=p_i^\theta f_i$. The operator taking $u$ to $-p_i^{\theta-1}R_{i,i+n}$ has kernel
$$
             (p_k/p_i)^{1-\theta} X_{ik} X_{k,i+n}.                  \tag{11}
$$
It decays exponentially in $|i-k|$ uniformly for each fixed $n$ by (3) and (4). In (9) use (11) with $\theta=0$, replacing $f_k$ by $f_k-f_i$ since $XPX$ has bandwidth one. Expanding the differences as sums of $u_j=f_{j+1}-f_j$ gives another uniformly exponentially decreasing kernel. Each of these kernels depends continuously, entrywise, on the profile by the same domination.

If no uniform supremum estimate from finitely many $n\ge2$ held for $u$, we could choose profiles and sequences of norm one with outputs tending uniformly to zero on every fixed diagonal $n\ge2$. Center where $|u_0|\ge1/2$, normalize the profile to $p_0=1$ and keep the translated $u$ unchanged, since all kernels are invariant under common rescaling. Take pointwise limits of both. Then (6) holds for $f_i=p_i^{-\theta} u_i$ in (10), or for the primitive of $u$ with $f_0=0$ in (9). In the former case take $a=|\theta|$ and in the latter $a=1/2$. In the former case a nonzero constant $f$ would give an unbounded $u$ at one of the ends. In the latter case a constant $f$ gives $u=0$ directly. Both contradict $|u_0|\ge1/2$.

Here are details of the transfer to $\ell^2$. Write $T_n$ for the finitely many kernels just obtained and $\chi_j(i)=(1-|i-j|/m)_+$ for an integer $m\ge1$. Apply the supremum estimate to $\chi_j u$ to control $|u_j|$. Bound the supremum of each output by its $\ell^2$ norm and sum squares over $j$. In the resulting $\ell^2(i,j)$ norm,
$$
 \|(\chi_j T_n u)_j\|_2\lesssim \sqrt m \|T_n u\|_2,\qquad
 \|([T_n,\chi_j]u)_j\|_2\lesssim m^{-1/2}\|u\|_2.
$$
For the second estimate split the kernel by $k-i=l$, use
$\sum_j |\chi_j(i+l)-\chi_j(i)|^2\lesssim l^2/m$, and sum the exponentially decaying bounds times $|l|$. Taking $m$ sufficiently large absorbs the last terms. This proves both estimates for $u$.

To recover $d,e$, subtract $f_i L_{i,i+n}$ from both $\dot L_{i,i+n}$ and $(X\dot P X)_{i,i+n}$ for $n=1,0$. The second difference is a bounded operator on the indicated $u$ after normalization, by the same kernel estimates including the subtraction. The first differences divided by $p_i$ are
$$
          -d_i,\qquad
 d_i+e_i+\frac{p_{i-1}}{p_i}d_{i-1}
                +\frac{w_{i-1}}{p_i}(f_{i-1}-f_i),
$$
respectively. This gives the forward and reverse bounds by (1). $\square$

## The trace deficit

For profiles $x=(p,w,z)$ and $x'=(p',w',z')$ put $\bar x=(x+x')/2$, also satisfying (1), and use bars for the matrices it determines. Define
$$
 D(x,\bar x)=\sum_i p_i\langle(X-\bar X)\delta_i,\bar Y(X-\bar X)\delta_i\rangle,\qquad
 \mathcal H=\sum_i\frac{(p'_i-p_i)^2+(w'_i-w_i)^2+(z'_i-z_i)^2}{p_i+p'_i}.
$$
This controls the squared Hellinger distance on the spine and measures changes of singleton masses in units of column mass.

**Corollary 3.** If $\mathcal H<\infty$, then
$$
         \mathcal H\lesssim D(x,\bar x)+D(x',\bar x).                 \tag{12}
$$
In fact, on this whole class,
$$
         \mathcal H\asymp\sum_v(x'_v-x_v)(g_v(x)-g_v(x')),           \tag{13}
$$
where $v$ ranges over columns, forward edges and singletons, and the three prices $g$ are $X_{ii}$, $v_i^* Y v_i$ and $Y_{ii}$. Either one-sided trace deficit $D(x,x')$ or $D(x',x)$ is comparable to $\mathcal H$, with uniform constants. No comparison between the two column mass sequences is required.

**Proof.** Apply (10) at $\bar x$ with $\theta=1/2$ to the differences. In the residual subtract the expression below from its primed version,
$$
           L-\bar X P\bar X=(X-\bar X)P X+\bar X P(X-\bar X).
$$
At a fixed diagonal $j=i+n$ use Cauchy–Schwarz with weights $p_k$. We have $\sum_k p_k X_{kj}^2=L_{jj}\lesssim \bar p_j$ and $\sum_k p_k \bar X_{ki}^2\le2\bar L_{ii}\lesssim\bar p_i$. Since $\bar p_j\asymp_n\bar p_i$, the sum of the squared entries divided by $\bar p_i$ is bounded by a constant times $\sum_k p_k\|(X-\bar X)\delta_k\|_2^2$. Use $\bar Y\asymp I$ and repeat for $x'$. This proves (12).

For clarity, on a finite principal interval let $E(x)=2\operatorname{Tr}(P X)$. By the [trace identity](ray-linear.md#a-trace-comparison-with-a-moving-cut), the finite version of $D(x,y)$ equals $x\cdot g(y)-E(x)\ge0$. Here both exterior edge masses appear as shunts. Thus
$$
 D(x,\bar x)+D(x',\bar x)=2E(\bar x)-E(x)-E(x')
           \le \min(D(x,x'),D(x',x)).
$$
The sum $D(x,x')+D(x',x)$ equals the finite version of the right side in (13), without the implicit constant. We give the details of passage to the limit. Neither trace defining $E$ need be finite on the line.

In each finite window put $H=X'-X$. Using $XPX=L$ and its primed version gives
$$
 P H Y'+Y H P'=Y(L'-L)Y'-(P'-P)=R_0.                              \tag{14}
$$
For the real Frobenius pairing the left side defines a positive self-adjoint operator on **all** matrices $H$, with quadratic form uniformly comparable to $\sum_{i,j}(p_i+p'_j)|H_{ij}|^2$. The source satisfies, uniformly in each window,
$$
                 \sum_{i,j}\frac{|R_{0,ij}|^2}{p_i+p'_j}
                            \lesssim \mathcal H.                    \tag{15}
$$
In fact $P^{-1/2}YP^{1/2}$ is uniformly bounded by (3) and (4). For $i<j$, both entries from this pair are $O(\rho^{(j-i)/2})$. The same holds for the primed profile. For $D=L'-L$, split the contributions at $k$ to the shunt and the forward edge according as $p_k\ge p'_k$ or $p_k<p'_k$. Call the two sums $D_1,D_2$. Then
$$
 \|P^{-1/2}D_1\|_{\rm HS}^2+
 \|D_2(P')^{-1/2}\|_{\rm HS}^2\lesssim\mathcal H
$$
by adjacent comparability and bounded overlap, including an exterior edge collapsed to a shunt. For example the part of (15) due to $D_1$ alone is bounded by
$\|P^{-1/2}Y P^{1/2}\|^2\|P^{-1/2}D_1\|_{\rm HS}^2\|Y'\|^2$. Use the primed bound on the right for $D_2$. The diagonal source is immediate.

In (15) we may retain any subset of the sources on both sides, keeping $Y,Y'$ unchanged. Thus the scaled source arrays, extended by zeros, converge in $\ell^2(\mathbb Z^2)$. First retain a fixed finite set of sources, using (3) and (4) for summable domination as above. Then use (15) for the remainder. Conjugate the positive operator in (14) on both sides by entrywise multiplication by $(p_i+p'_j)^{-1/2}$ and extend by the identity outside the window. These operators converge strongly. Indeed on a single matrix unit the tails are bounded by those of fixed rows and columns of $Y,Y'$ times constants depending on the unit, and all entries converge. Their inverses converge strongly by the uniform positive lower bound and the inverse difference identity. Consequently the arrays $\sqrt{p_i+p'_j}H_{ij}$ converge in $\ell^2$, with squared norm $O(\mathcal H)$. Strong convergence of $Y,Y'$ proves convergence of both deficits to their infinite sums. The same argument applies to the midpoint.

Finally the pairing of $H$ with $R_0$ in (14) is exactly the finite price pairing, since $Y H Y'=Y-Y'$. Restricting (15) to any set of sites or edges also shows that the absolute sum of those price terms is bounded by a constant times $\sqrt{\mathcal H}$ times the square root of their part of $\mathcal H$, by inserting independent signs before (15). Thus the price pairing passes to the limit. This proves (13) and the one-sided comparisons. $\square$

**Corollary 4 (rigidity at finite distance).** Two profiles at the same price with the same optional singleton set coincide if $\mathcal H<\infty$. It suffices to have this bound on one left half-line after rescaling one profile. Indeed the right side of (13) is nonpositive by complementarity, and the positive half of $\mathcal H$ is always finite by (1). For different optional sets the same proof works if the singleton prices of each profile are feasible on the positive support of the other.

In particular suppose $t_*\le t<\sqrt2$ and take the bare solution at that price as reference. This applies for every optional set by the [geometric singleton calculation](lambert.tex#L65-L101). If the left ratios approach the bare ones with errors $O(\beta^i)$ for $i\to-\infty$, $q\beta^2>1$, $\beta>1$, then the profiles coincide. Normalize the limiting mass quotient to one by summing the logarithmic errors and use $\sum_{i<0}q^i\beta^{2i}<\infty$. This gives the last step of [one-sided rigidity](ray-linear.md#why-a-solution-cannot-leave-to-the-right) whenever the weighted rate holds. Forward exponential decay alone gives no such estimate.

## Realization on a finite core

**Theorem 5.** Let the connected simple graph on columns be bipartite, with a finite core and a positive finite number of disjoint infinite rays. Include at least one singleton, with at most one at each column. Suppose the Schur norm $t$ is less than $\sqrt2$ and outside a finite set the norm is at most $t'<t$. Then the maximizing probability in the symmetric trace formula is unique.

In particular this holds for **every continuation in the 366 lower cylinders**. Their norms exceed $t_*>T_2$ and are at most $M<\sqrt2$ by [the fork comparison](fork-boxes.md#effect-on-the-rank-question). Any tail has price at most $T_2$. Thus a persistent continuation would have a single optimizing profile to account for, including at its finite core.

**Proof.** Change signs to use differences on all edges. By [the support theorem](balance.tex#L88-L139) and [its corollary](balance.tex#L171-L193), an optimizer exists, every column is active, the active graph is connected, and it has an active singleton. Inactive rows have weight zero. The hypotheses (1) hold on each sufficiently late ray, using also $t^2 z_i\le p_i$ from $Y L Y=P$ at an active singleton. By [the Gram identity and Hardy estimate](lambert.tex#L114-L151), a fixed optimal factorization gives the same positive invertible $X$ for every maximizing probability and $XPX=L$ for each one. Here $P,L$ include the core. The Green formulas hold on this graph by the same spectral calculus. In particular $X_{ij}\le0$ off the diagonal and $\sum_{j\ne i}|X_{ij}|\le X_{ii}$. For the latter, sum the off-diagonal integrands and use $s^2\sum_j G_{ij}/p_j\le1$. This inequality follows first on finite grounded restrictions by the maximum principle, then by exhaustion. The restrictions converge for $s>0$ by the variational formula for the inverse, since finite sequences are dense in the form norm of $L+s^2P^{-1}$.

Fix a ray and an entrance $a$ beyond a path to an active ground. Separate off the sites strictly after $a$ on this ray. In the remaining graph with boundary value one at $a$, let $K_i(s)$ be the solution at $i$ with frequency shunts $s^2/p$ and zero exterior data at infinity. For $s>0$ it is the increasing limit under grounded exhaustion, and $0<K_i(s)\le1$ by the maximum principle and connectedness. As $s\downarrow0$ it increases to $h_i\in(0,1]$. This is harmonic for $L$ off $a$ on the retained side, by the local equations, and $h_a=1$. The incoming conductance $J_a(s)$ from the retained side, excluding both shunts at $a$, tends to $C_a>0$ by the finite path to ground. Extend $h$ forward by the recursion above, so $Lh=0$ everywhere. For $j>a$ one has $G_{ij}(s)=K_i(s)G_{aj}(s)$ for every $i$ on the retained side, by elimination and exhaustion.

On the selected ray (3) and (4) still hold with profile-dependent constants. To check the only change, propagate the input difference at $a$ by the exact series differences. Each step multiplies the difference of inputs by at most $\eta_k(0)^2$. Hence
$$
 0\le J_k(s)-C_k\le (h_a/h_k)^2(J_a(s)-C_a)+O(s^2/p_k).
$$
The resistance bound from $C_a$ gives $C_k\asymp p_k$ and (3). The extra contribution to the sum of the logarithms of $\eta_k(0)/\eta_k(s)$ for $a\le k<j$ is at most a constant times $\sum_{k\ge a}p_k<\infty$, uniformly in $s$, since $J_a(s)$ is bounded by the incident conductances. Thus the previous proof applies.

Consequently
$$
 \frac{p_i X_{ij}}{p_a X_{aj}}\longrightarrow h_i\quad(j\to+\infty),
 \qquad
 \left|\frac{p_i X_{ij}}{p_a X_{aj}}\right|\le C h_i\quad\text{for all }i,\ j>a.
$$
For $i$ off the selected tail this is just averaging $K_i(s)\le h_i$ against the positive integrand for $-X_{aj}$, concentrated at frequencies tending to zero. On the tail use (5). Dividing $(XPX)_{uj}=0$ for fixed $u$ and sufficiently distant $j$ by $p_a X_{aj}$ gives $Xh=0$. The majorant $\sum_i |X_{ui}|h_i$ is finite by the row bound off the tail and (4) on it, using $K_u(s)\le1$ if $u$ lies on the retained side.

For a second optimizer, $Xh'=0$ gives $Lh'=0$ as well. Indeed $\sum_i|X_{ui}|h'_i=2X_{uu}h'_u$, and $p$ is bounded, so application of $XPX$ is absolutely convergent. On the retained side $h'-h$ is bounded, harmonic for $L$ away from $a$, and zero at $a$. Its energy vanishes by pairing with itself there. All sums converge absolutely since the weights are summable. Connectivity gives equality and then the equations at $a$ and along the selected ray give $h'=h$ everywhere. The ratio limit shows $p'_i/p'_a=p_i/p_a$ at every column. Off-diagonal entries of $XPX$ recover all edge masses up to this same factor, then its diagonal recovers the shunts. Normalization fixes the factor. $\square$
