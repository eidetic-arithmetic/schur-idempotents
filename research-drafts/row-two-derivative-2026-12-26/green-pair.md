# A weighted Green matrix inequality for incidence rays

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

## Consequence for the row-two problem

Use the notation and the compact price window $K\subset(t_*,1.276829]$ of [Signed averages](ray-current.tex#L26-L75). Put $q_*=r_*^2$, with $r_*=.87639172099\ldots$ the [singleton transition](lambert.tex#L65-L101), and $I=[0,q_*]$.

**Theorem.** For persistent optimizers there are $\eta>0$ and $N$ depending only on $K$ such that on every sufficiently late interval of length at least $N$,
$$
 \operatorname{avg}_i\big((q_{i+1}-q_i)^2+\operatorname{dist}(q_i,I)^2\big)\ge\eta .
$$
Here $q_i=p_{i+1}/p_i$ is the ratio of successive column masses. In particular even **one** optimizer with late long intervals on which the left side tends to zero forces a free tail, for every optimizer. There is no condition on oscillations of the edge weights or on the missing singleton prices.

This removes the signed-current hypothesis on an interval containing the entire bare branch of this window. It does not establish rank three. A profile with persistently varying ratios or with constant ratio above $q_*$ is not excluded by this argument. The matrix inequality and a separate two-site resistance bound overlap at $.41$.

## A finite inequality

Let $G,G^0$ be positive definite Green matrices on a finite interval. We need only the Markov identity $G_{ik}=G_{ij}G_{jk}/G_{jj}$ for $i<j<k$, and nonnegative adjacent regressions at most one in both directions, likewise for $G^0$. At sites take $v_i=e_i$ and on edges $v_{i+1/2}=e_i-e_{i+1}$. Form
$$
 H_{ab}=(v_a^T G v_b)(v_a^T G^0 v_b),
 \qquad D_a=q^{-a},\qquad .41\le q<1 .
$$
At each adjacent pair write
$$
 a=G_{i,i+1}/G_{ii},\quad b=G_{i,i+1}/G_{i+1,i+1},
 \quad A=G^0_{i,i+1}/G^0_{ii},\quad B=G^0_{i,i+1}/G^0_{i+1,i+1},
 \quad u=ab,\quad v=AB .
$$
Assume $0<A,B$, $v\le q$ and $q\le A/B\le1/q$.

**Lemma.** $H$ is positive definite. For $y=H\xi$, $h_i=G_{ii}G^0_{ii}$, $x_i=\sqrt{D_i/h_i}\,y_i$, one has
$$
 \xi^T D H\xi\ \ge\
 (1-c_q)\sum_{i\text{ with right neighbor}}
       \frac{(1-u)(1-q)}{4(1-uv)}(x_i^2+x_{i+1}^2),
 \qquad c_q=\frac{(1-\sqrt q)(q+q^{-1})}{\sqrt q(1+\sqrt q)}<1 .
 \tag{1}
$$
Indeed $c_q$ decreases and $c_{.41}<.98$.

**Proof.** Represent $G,G^0$ by vectors $f_i,g_i$. The site vectors of $H$ are $f_i\otimes g_i$. The edge vector is $(f_i-f_{i+1})\otimes(g_i-g_{i+1})$. Regress it on its two site vectors with coefficients $\alpha,\beta$. The squared residual norm is $\nu$. By the Markov identity its inner products with **all** vectors supported to the left agree with those of the regression, since each is the inner product at the left endpoint times the two propagation factors. The same holds on the right. Thus residuals are mutually orthogonal and orthogonal to the site span.

The two by two regression gives
$$
 \alpha=\frac{(1-a)(1-A)-aA(1-b)(1-B)}{1-uv},
 \quad \beta=\frac{(1-b)(1-B)-bB(1-a)(1-A)}{1-uv}.
$$
Both absolute values are at most $(1-u)(1-v)/(1-uv)$ since each numerator is a difference of two numbers in $[0,(1-u)(1-v)]$. Project the edge tensor onto $f_{i+1}^\perp\otimes g_i^\perp$. Both site vectors vanish, so
$$
 \nu\ge G_{ii}G^0_{i+1,i+1}(1-u)(1-v)>0 .
$$
Interchanging the endpoints gives the other bound. In particular
$$
 \frac{\alpha^2 h_i+\beta^2 h_{i+1}}{\nu}
 \le(q+q^{-1})\frac{(1-u)(1-v)}{(1-uv)^2}.                 \tag{2}
$$

The site correlation matrix is Markov with successive correlations $r=\sqrt{uv}$. Its inverse form on normalized coordinates $l_i=y_i/\sqrt{h_i}$ is the first $l_i^2$ plus the sum of $(l_{i+1}-r l_i)^2/(1-r^2)$, by orthogonal innovations. The full inverse form adds $(y_{i+1/2}-\alpha y_i-\beta y_{i+1})^2/\nu$ for each edge by the orthogonal residuals. This proves invertibility.

Polarize this inverse form at $y,Dy$ to obtain $\xi^T D H\xi$. The site part, apart from half the two endpoint squares in $x$, is a sum of
$$
 \frac{(1+r^2)(x_i^2+x_{i+1}^2)/2
          -r(\sqrt q+1/\sqrt q)x_i x_{i+1}}{1-r^2}.
$$
Its coefficient lower bound on the sum of squares is
$$
 \frac{(1-r/\sqrt q)(1-r\sqrt q)}{2(1-r^2)}
 \ge \frac{(1-u)(1-q)}{4(1-uv)}
$$
since $r/\sqrt q\le\sqrt u$ and $r\sqrt q\le q$.

The edge part is a product of two affine functions of $y_{i+1/2}$. Minimizing over that variable gives the negative of
$$
 \frac{\big(\alpha(D_{i+1/2}-D_i)y_i+
           \beta(D_{i+1/2}-D_{i+1})y_{i+1}\big)^2}
      {4D_{i+1/2}\nu}
 \le \frac{(1-\sqrt q)^2}{4\sqrt q}
        \frac{\alpha^2h_i+\beta^2h_{i+1}}{\nu}
        (x_i^2+x_{i+1}^2).
$$
By (2) and $1-v\le1-uv$ this costs at most $c_q$ times the site lower bound. This proves (1).

## Small column ratios

Here is a separate argument for $0<q\le .41$. Take any translated persistent profile with this fixed ratio throughout. Let
$$
 d=\inf_i w_i/p_i>0,\qquad x=d/q,\qquad e_i=z_i/p_i .
$$
There is a positive shunt by [the block theorem](sided-middle.tex#L55-L87). The resistance to ground through the left edges is at most $\sum_{j<i}1/(d q^j)=1/((1-q)x p_i)$. At frequency $s$ one can keep this ground, the shunt at $i$ and the frequency term, dropping all other contributions. The [inverse Gram formula](fork-prices-tail.tex#L28-L45) gives
$$
 b_i\le\frac2\pi\int_0^\infty
 \frac{ds}{p_i((1-q)x+e_i)+s^2/p_i}
 =\frac1{\sqrt{(1-q)x+e_i}} .
$$
Since $b_i=t$ at every positive shunt, $(1-q)x<t^{-2}$ and $e_i\le t^{-2}-(1-q)x$ **everywhere**.

Next use two local bounds. In the finite grounded matrices of [the limit construction](ray-current.tex#L137-L166), $X P X=L$ and $Y L Y=P$ with $Y=X^{-1}$. Testing the second identity on the difference of neighboring coordinate vectors and keeping just that edge gives $w_i t^2\le p_i+p_{i+1}$ in the limit. Also $|X_{i,i+1}|\ge 2/t-t$ in the limit inferior. Indeed the column vectors with Gram $X$ have inner products $1,-1$ with their common difference row of squared norm tending to $t$ (take $X^{-1/2}(e_i^{\rm coord}-e_{i+1}^{\rm coord})$ against columns of $X^{1/2}$). Project onto the row and use Cauchy–Schwarz on its complement. The diagonal of the first identity, keeping the two neighbors and center, gives
$$
 \frac{w_{i-1}}{p_i}+\frac{w_i}{p_i}+e_i
       \ge t^2+(q+q^{-1})(2/t-t)^2 .
$$
Taking the infimum in the incoming term and using both upper bounds yields
$$
 qx\ge t^2+(q+q^{-1})(2/t-t)^2-(2+q)t^{-2}.
$$
The right side decreases in $q$ here and is greater than $.38$ even at $.41$, bounding $t$ below by $1.275$ in $t^2$ and $-t^{-2}$ and above by $1.277$ in $2/t-t$. Thus every $w_i/p_i>.38$ and $(1-q)x>.38\cdot .59/.41>.53$.

Now improve the first resistance test by keeping just **one right neighbor** as well. Scale $p_i=1$ and put $\sigma=s/p_i$ in the original units. A right edge in series with the next frequency shunt contributes at least $.35\sigma^2/(.35\cdot .41+\sigma^2)$. Therefore with $h=.53$, $w=.35$, $Q=.41$,
$$
 b_i\le \frac2\pi\int_0^\infty
 \frac{d\sigma}{h+\sigma^2+w\sigma^2/(wQ+\sigma^2)}
 =\frac{1+\sqrt{wQ/h}}{\sqrt{h+w(1+Q)+2\sqrt{hwQ}}}<1.23 .
$$
For the integral take the first inverse square root diagonal of the two by two matrix with diagonal $h+w,wQ$ and off-diagonal $-w\sqrt Q$. This contradicts $b_i=t$ at a positive shunt.

## Comparison at fixed column ratio

Suppose there is a stationary law of the [translated limits](ray-current.tex#L109-L166) with fixed price $t\in K$ and fixed column ratio $.41\le q\le q_*$. Normalize $p_i=q^i$, put $P=\operatorname{diag}(p_i)$ and write the path Laplacian with shunts as $L=\sum_a l_a v_av_a^T$, $l_i=z_i$ and $l_{i+1/2}=w_i$. By stationarity the normalized conductances and shunts $l_a/q^a$ have shift-invariant joint law. The edge conductances are comparable to $p_i$ and $0\le z_i\lesssim p_i$.

Compare with the bare geometric $L^0$ of the same ratio rescaled to have **edge** price $t$. Write $T=T(\sqrt q)$ and $F=F(\sqrt q)$ from [the bare formula](lambert.tex#L65-L101). The comparison edges are $p_i[2q/(1+q)](T/t)^2$. Its column and singleton prices are $T^2/t$ and $tF$, by homogeneity. Let $\xi_a=l_a-l_a^0$.

At frequency $s>0$ take $G=(L+s^2P^{-1})^{-1}$ and $G^0$ analogously. These are the infinite grounded Green matrices, equivalently limits on expanding principal windows. They have the Markov property by eliminating the separating site and adjacent regressions in $[0,1]$ by the maximum principle. For the reference the backward regression $B$ is at most $q$. Indeed the leftward series resistance from $i$ is $q/((1-q)w_i^0)$ before frequency shunts, and adding shunts only decreases it. Also
$$
 A/B=G^0_{i+1,i+1}/G^0_{ii}
     =q^{-1}G^0_{ii}(s/q)/G^0_{ii}(s)\in[q,1/q]
$$
by scaling and comparison of the positive forms. Thus (1) applies on every finite set of consecutive sites with its internal edges, **restricting the true Green matrices**.

For clarity, $L,L^0$ are both comparable to $P$ as forms. For the lower bound on finitely supported vectors, the squared edge form with weights $q^i$ is the squared norm of $f_i-q^{-1/2}f_{i+1}$, $f_i=q^{i/2}x_i$, and hence at least $(q^{-1/2}-1)^2\|f\|^2$. The frequency forms have a common domain, with finite sequences dense by truncation. The weak resolvent identity gives
$$
 \sum_b H_{ab}\xi_b=v_a^T(G^0-G)v_a .
 \tag{3}
$$
The series is absolutely convergent. In fact $\sum_b |\xi_b|v_bv_b^T\lesssim P\lesssim L,L^0$, so Cauchy–Schwarz bounds the absolute sum by a constant times $\sqrt{(v_a^TGv_a)(v_a^TG^0v_a)}$. This is integrable against $d\mu=2\,ds/\pi$ by the [inverse Gram formula](fork-prices-tail.tex#L28-L45) and the uniform price bounds. The same estimate holds for arbitrary partial sums.

Apply (1) with $\xi$ restricted to $n$ sites and their internal edges. Integrate, take expectation and divide by $n$. In any summand centered at site $i$, rescale $s=q^i\sigma$. Under translation $G$ scales by $q^{-i}$, $\xi$ by $q^i$, $D$ by $q^{-i}$ and $d\mu$ by $q^i$. Both integrated summands are therefore in stationary units. At centers receding from both ends, (3) and the preceding domination give convergence on the left. Equivalently, average first over a uniform center in the interval, coupling it to $\lfloor nU\rfloor$ for one continuous uniform $U\in(0,1)$ and translating the law back to zero. On the nonnegative right side use Fatou. The left limit is
$$
 \mathbb E\!\left[z_0(tF-b_0)
       +q^{-1/2}(w_0-w_0^0)(t-t)\right]
     =t(F-1)\mathbb E z_0\le0 .
$$
Here the subscript on $w_0$ denotes the forward edge. We used equality of the edge prices and $z_0(b_0-t)=0$. The right side bounds from below the expectation of the integral of
$$
 (1-c_q)\frac{(1-u)(1-q)}{4(1-uv)}
      \frac{(G^0_{00}-G_{00})^2}{G_{00}G^0_{00}},
$$
with $u,v$ on the first forward edge. Its coefficient is strictly positive at every positive frequency. Thus $G_{00}=G^0_{00}$ almost everywhere, almost surely.

For $q<q_*$ we already have $\mathbb E z_0=0$, impossible since every block of fixed length contains a uniformly positive normalized shunt by [the block theorem](sided-middle.tex#L55-L87). At $q=q_*$ equality of the Green diagonals also equates column prices by the direct Gram integral. This would give $t=T^2/t=t_*^2/t$, likewise impossible.

## From stationary laws to intervals

If the theorem failed, use the empirical measures of translates on failing intervals as in [the compactness proof](ray-current.tex#L231-L264). The limit is stationary on persistent profiles. Both nonnegative tests vanish almost surely and hence at all integer translates. The common ratio belongs to $I$. Condition on this ratio and the price, both shift invariant. The preceding contradiction applies to almost every conditional law. Finally apply [the free-tail conclusion](sided-middle.tex#L55-L87) when persistence fails.

The comparison uses a common column matrix $P$. Varying it changes the frequency shunts in (3). For $q>q_*$ the bare singleton slack has the wrong sign. Comparing with a fully marked geometric profile at that ratio would charge absent shunts too, where the singleton price need not equal $t$.
