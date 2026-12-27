# Quantitative recovery by a single cut

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Take the [translated equations](ray-current.tex#L109-L166) with
$w_i\asymp p_i\asymp p_{i+1}>0$, $0\le z_i\lesssim p_i$,
$p_{i+k}\le M\rho^k p_i$ for $k\ge0$, $\rho<1$.
Set $P=\operatorname{diag}p$, $v_i=\delta_i-\delta_{i+1}$ and
$L=\sum_i w_i v_i v_i^*+\operatorname{diag}z$.
As usual $XPX=L$, $Y=X^{-1}$ by grounded limits. Assume
$$
 X_{ii}=v_i^*Yv_i=t,\qquad z_i(Y_{ii}-t)=0,\qquad
 t_*\le t\le 1.2751590669 .
$$
Use the bare reference $X^0,Y^0$, $q=q_t$, $d=2q/(1+q)$, $b^0=Y^0_{ii}$ at this same price, with [$.763<q<.7681$](ray-cuts.md#an-adjacent-entry-estimate), and the [sharp cut sums](ray-cuts.md#statements) $G_m,H_m$.
Put
$$
 r_i=|p_{i+1}/p_i-q|+|w_i/p_i-d|+z_i/p_i,\qquad b_i=Y_{ii}.
$$

**Theorem.** With constants depending only on the comparison and decay bounds,
$$
 G_m\asymp H_m\asymp
 \sum_{i\in\mathbb Z}q^{|i-m|}r_i^2
 \asymp\sum_{i\in\mathbb Z}q^{|i-m|}(r_i^2+|b_i-b^0|^2).            \tag{1}
$$
The same comparison holds with $w_{i+1}/w_i$ added as a fourth ratio, measuring its difference from $q$. In particular each of the two cut sums controls local mass variations quadratically, with the exact geometric weight of the bare inverse, even when singleton locations are arbitrary.

## From the inverse Gram to the masses

Write $A=X^0$, $B=Y^0$, $E=X-A$, $U=Y-B$. Define
$$
 g_i=\|U v_i\|_2,\quad h_i=\|E\delta_i\|_2,\quad
 u_i=\|U\delta_i\|_2,\qquad
 \|f\|_m^2=\sum_i q^{|i-m|}f_i^2 .
$$
The [Hardy comparison](lambert.tex#L133-L225) bounds $X,Y$ uniformly above and below. Since $B_{ij}\asymp q^{|i-j|}$, the sharp cut identities read
$$
 G_m\asymp\|g\|_m^2,\qquad H_m\asymp\|h\|_m^2.                   \tag{2}
$$
For a scalar kernel $K$ with $\sum_n |K_n|q^{-|n|/2}<\infty$, convolution has norm at most this sum in $\|\cdot\|_m$, by the triangle inequality.
Consequently $\|u\|_m\asymp\|h\|_m$ by $U=-Y E B$ and $E=-X U A$, since $|A_{ij}|\lesssim q^{2|i-j|}$. Clearly $\|g\|_m\lesssim\|u\|_m$.

To prove $\|r\|_m\lesssim\|g\|_m$, first recover the neighboring entries of $X$. Set $W=XU$ and $c=t(1-q)/(1+q)>0$. Then
$$
 |W_{ij}-W_{i,j+1}|\lesssim g_j,\qquad
 E=-W A,\qquad \sum_k A_{kj}=c.
$$
Thus
$$
 |E_{ij}+cW_{ij}|\le\sum_k |A_{kj}||W_{ik}-W_{ij}|
 \lesssim \sum_n q^{2|n|}g_{j+n}.
$$
With $E_{ii}=0$, comparison at $j=i,i+1$ gives
$$
 |E_{i,i+1}|\lesssim f_i,\qquad f_i=\sum_n q^{2|n|}g_{i+n}.       \tag{3}
$$
Every fixed offset of $g$ or $f$ is also bounded by a constant times $f_i$.

Put $x=q/(1+q+q^2)$. Using $LY=XP$ at $(i,i),(i,i\pm1)$ now gives the three inequalities
$$
\begin{aligned}
 p_i&=z_i+\tfrac12(w_i+w_{i-1})+O(p_i f_i),\\
 2x p_{i+1}&=w_i-xw_{i-1}-z_i+O(p_i f_i),\\
 2x p_{i-1}&=w_{i-1}-xw_i-z_i+O(p_i f_i).
\end{aligned}                                                     \tag{4}
$$
Indeed each edge term at row $i$ uses one of $Yv_i,Yv_{i-1}$, within $g_i,g_{i-1}$ of the bare values. A positive $z_i$ has $b_i=t$, hence $Y_{i,i\pm1}=t/2+O(f_i)$. For the remaining coefficients use $A_{i,i+1}=-tx$ and $(Bv_i)_i=t/2$, $(Bv_{i-1})_{i+1}=-tx/2$.

Eliminate the two column masses at the ends of edge $i$ by the first equation. The other two give
$$
 (1-x)w_i-x(w_{i-1}+w_{i+1})
     =z_i+2x z_{i+1}+O(p_i f_i)
     =z_{i+1}+2x z_i+O(p_i f_i).
$$
It follows on putting $D_i=w_i-q w_{i-1}$ that
$$
 |z_i-z_{i+1}|\lesssim p_i f_i,\qquad
 |D_i-qD_{i+1}|\lesssim z_i+p_i f_i,                              \tag{5}
$$
since $(1-x)/x=q+q^{-1}$ and $2x<1$.

We need a local way to improve $\rho$ when summing (5). Uniformly on this class of profiles,
$$
 p_{i+1}/p_i>.8\quad\Longrightarrow\quad f_i\ge c_1>0.             \tag{6}
$$
Indeed otherwise shift $i$ to zero, normalize $p_0=1$ and take a coordinatewise limit of the masses and $q$. All fixed translates of $f_i$ tend to zero. The limit satisfies (4)–(5) with zero errors, so $z_i$ is constant, hence zero by decay. Then $D_i=qD_{i+1}$ and decay again gives $D_i=0$. The first equation of (4) forces $p_{i+1}/p_i=q\le.7681$ in the limit, a contradiction.

Divide (5) by $p_i$. The ratios $z_{i+1}/p_{i+1}$ and $|D_{i+1}|/p_{i+1}$ are uniformly bounded, so (6) allows replacing $p_{i+1}/p_i$ by $.8$ in their coefficients at a cost $O(f_i)$. In particular
$$
 z_i/p_i\le.8 z_{i+1}/p_{i+1}+O(f_i),\qquad
 |D_i|/p_i\le.8 q |D_{i+1}|/p_{i+1}+O(z_i/p_i+f_i).
$$
Since $.8<\sqrt q$, convolution gives
$\|z/p\|_m+\|D/p\|_m\lesssim\|f\|_m\lesssim\|g\|_m$.
Substituting $w_{i-1}=(w_i-D_i)/q$ in the first equation of (4) gives the bound for $w_i/p_i-d$. Finally $D_{i+1}/p_i$ bounds the error in $w_{i+1}/w_i$, and the estimates on $w_i/p_i,w_{i+1}/p_{i+1}$ give the column ratio. This proves $\|r\|_m\lesssim\|g\|_m$.

## From the masses to the inverse Gram

It remains to prove $\|u\|_m\lesssim\|r\|_m$. We use the [resolvent](fork-prices-tail.tex#L27-L45)
$$
 K(s)=(L+s^2P^{-1})^{-1},\qquad Y=\frac2\pi\int_0^\infty K(s)\,ds.
$$
The following estimates hold also on grounded finite intervals with common comparison and decay bounds. By the maximum principle and the resistance of the path to the left ground,
$$
 0\le K_{ij}\le K_{jj}\lesssim p_j^{-1},\qquad s^2 K_{ij}\le p_j .
$$
For $i<j$, the voltage on the left of a source at $j$ is at most the voltage when the shunts to its left are removed with the value at $j$ held fixed. The resistance ratio gives
$$
 K_{ij}\le K_{jj}\frac{\sum_{k<i}1/w_k}{1/w_{j-1}}
       \lesssim K_{jj}p_j/p_i.
$$
Thus $Y_{ij}\lesssim p_j/p_i$ for $i<j$.

First assume every column ratio is at most $\lambda=.8$. Change one coordinate of the triple $(p_{n+1}/p_n,w_n/p_n,z_n/p_n)$ at fixed $n$, interpolating linearly to the bare value. Along the change all comparison bounds and the forward decay with base $\lambda$ hold uniformly. On finite intervals differentiation gives
$$
 \partial K=-K(\partial L+s^2\partial P^{-1})K.
$$
A derivative of the edge ratio or shunt ratio costs a single term with coefficient $p_n$ multiplying $v_n v_n^*$ or $\delta_n\delta_n^*$. A derivative of the column ratio may be evaluated separately for each target column $i$ with $p_i$ fixed by homogeneity. The changing masses are then all on the half-line $k\ge n+1$ if $i\le n$, and all on $k\le n$ if $i>n$. Their logarithmic derivatives are bounded by a uniform constant, with zero shunts left zero.

For each changing term based at $k$, the integral of the absolute derivative at $(i,j)$ is bounded by
$$
 C\sum_{l=k,k+1}\min(Y_{il},Y_{jl})
     +C\min(Y_{ik}+Y_{i,k+1},Y_{jk}+Y_{j,k+1})
 \lesssim \lambda^{\max(|i-k|,|j-k|)}.                            \tag{7}
$$
For an edge term bound one Green factor by $C/p_k$ and integrate the other using both endpoints. For a frequency shunt use $s^2 K_{jk}\le p_k$ on one factor. The same estimates hold for the two ground edges of a finite interval, using only the endpoint present. These bounds justify integrating along the interpolation before passing to an infinite interval, by Tonelli applied to absolute values. Thus the $\ell^2$ norm over $j$ in (7) is at most $C\sqrt{1+|i-k|}\lambda^{|i-k|}$. Sum this bound over the affected half-line, interpolate the coordinates on finite grounded intervals and pass to the limit by entrywise convergence and Fatou's lemma. For any fixed $\lambda<\eta<\sqrt{.763}$ this gives
$$
 u_i\lesssim\sum_n \eta^{|i-n|}r_n .                               \tag{8}
$$

For the general case let $N$ be the distance from $i$ to the nearest $n$ where $p_{n+1}/p_n>\lambda$. If none exists, (8) holds. If $N\le2$, the uniform bound on $u_i$ suffices since $r_n\ge\lambda-.7681$. Otherwise replace each ratio exceeding $\lambda$ by $q$, keeping both other coordinates at each site and $p_i$ fixed. The resulting profile has (8), with the same or smaller $r_n$. Compare it to the original by grounding the two sites $b=i\pm(N-1)$. The principal matrices on the interior are identical, as all affected masses lie beyond the grounding sites.

For either profile and one grounding at $b$, the change in $K_{ij}$ is $K_{ib}K_{bj}/K_{bb}$, extending the grounded matrix by zero there and keeping both resulting components. This is at most $\min(K_{ib},K_{bj})$ by the maximum principle. The effect at the second site satisfies the same bound using the original kernel, by positivity and monotonicity. Since $Y_{ib}\lesssim\lambda^{N-1}$ along the common interval and $Y_{jb}\lesssim\rho_1^{|j-b|}$ for $\rho_1=\max(\rho,\lambda)$ globally, the $\ell^2$ norm of the total change in column $i$ of $Y$ is bounded by $C\sqrt{1+N}\lambda^{N-1}$. Indeed split each sum at $|j-b|=\lceil(N-1)\log\lambda/\log\rho_1\rceil$. After both groundings, the column is identical for the two profiles. The change is therefore $O(\eta^N)$ and can be charged to the nearest bad ratio in (8).

This proves (8) in all cases. Convolve in the weighted norm to get $\|u\|_m\lesssim\|r\|_m$. Since $|b_i-b^0|\le u_i$, all comparisons in (1) follow. $\square$

## A positive reconstruction of the column ratios

There is also an exact identity using the covariance of the bare Gram with the actual column masses. This comparison works with no hypothesis on the edge ratios. In the notation above let
$$
 a=-\log q,\qquad b_n'=\frac{\sinh a}{2\sinh(an)\sinh(a(n+1))}\quad(n\ge1),
 \qquad F=A P A,\qquad s_i=F_{i-1,i+1}.
$$
The following formulas hold for arbitrary $p$ with the forward bound and the reverse bound $p_{i-k}\lesssim e^{.422 k}p_i$ for $k\ge0$. The latter is automatic here by [inequality (10)](ray-cuts.md#a-stronger-local-inequality), since $\Phi$ is uniformly bounded.

**Proposition.** For $j-i=n\ge2$ one has
$$
 F_{ij}=\frac{b_n'}{b_2'}
   \sum_{k=i+1}^{j-1}
   \frac{\sinh(a(k-i))\sinh(a(j-k))}{\sinh(a)\sinh(a(n-1))}s_k.      \tag{9}
$$
There is a convolution kernel $L_n'>0$ depending only on $q$ such that
$$
 p_i-q p_{i-1}=\sum_{n\in\mathbb Z}L_n' s_{i-n},\qquad
 L_n'\lesssim q^{3n},\quad L_{-n}'\lesssim q^n\quad(n\ge0).         \tag{10}
$$
In particular a weak sign on the second off-diagonal of $F$ implies that same sign on all farther diagonals. Unless this second diagonal vanishes identically, the corresponding inequality on the column ratios is strict at every site. If the second diagonal is zero, then $p$ is geometric with ratio $q$.

**Proof.** Use the bare kernel $R_{ik}=(1-q^{2(i-k)+1})^{-1}$, with
$A_{ik}=c(R_{ik}-R_{i-1,k})$. Set
$$
 J_i=\sum_k p_k(R_{ik}-1),\qquad h_i=(Ap)_i=c(J_i-J_{i-1}).
$$
All sums converge absolutely since $2a>.422$. For $i\ne j$, partial fractions give
$$
 \sum_k p_k(R_{ik}R_{jk}-1)=\frac{q^{2i}J_i-q^{2j}J_j}{q^{2i}-q^{2j}}.
$$
Take the mixed backward difference and multiply by $c^2$. For $j-i=n\ge2$ this yields
$$
 F_{ij}=c b_n'\left(
   \frac{\sinh(a(n+1))}{\sinh(a(n-1))}\sum_{k=i+1}^{j-1}h_k
     -\sum_{k=i}^j h_k\right).
$$
In particular
$$
 s_i=c b_2'(2\cosh(2a)h_i-h_{i-1}-h_{i+1}).
$$
On $i<k<j$ apply $2\cosh(2a)-\text{shift}-\text{shift}^{-1}$ to the weight
$\sinh(a(k-i))\sinh(a(j-k))/(\sinh(a)\sinh(a(n-1)))$, extended by zero elsewhere. The output is $\sinh(a(n+1))/\sinh(a(n-1))-1$ throughout the interior and $-1$ at each endpoint. This proves (9).

Use $z$ for the shift $(zp)_i=p_{i-1}$. The [bare factorization](lambert.tex#L385-L404) is
$$
 A(z)=\kappa\prod_{m\ge1}
   \frac{(1-q^{2m-1}z)(1-q^{2m-1}/z)}
        {(1-q^{2m}z)(1-q^{2m}/z)},\qquad \kappa=\sqrt{2/(1+q)}.
$$
Indeed the positive-power product has logarithm with terms $-q^j z^j/(j(1+q^j))$. Define
$$
 L'(z)=\frac{q^2}{c b_2'\kappa}\frac1{1-q/z}
 \prod_{m\ge2}
   \frac{(1-q^{2m}z)(1-q^{2m}/z)}
        {(1-q^{2m-1}z)(1-q^{2m-1}/z)}.
$$
Its Laurent coefficients are strictly positive by the geometric series for each ratio, and they have the asserted bounds by the simple poles at $z=q,q^{-3}$ bounding its annulus of expansion. Direct cancellation gives
$$
 L'(z)c b_2'(2\cosh(2a)-z-z^{-1})A(z)=1-qz.
$$
The two growth bounds on $p$ give absolute convergence for the composed convolutions. This proves (10). $\square$

In the translated equations the second off-diagonal satisfies
$$
 |s_i|/p_i\lesssim h'_{i-1}+h'_{i+1},\qquad h'_j=\|E\delta_j\|_2.
$$
Indeed $F-L=-E P A-X P E$, and $L$ is tridiagonal.
One has $\sum_k p_k|A_{kj}|\lesssim p_j$ by the reverse growth estimate and $\sum_k p_k|X_{kj}|\lesssim p_j$ by $XP=LY$ and the uniform decay of $Y$. Thus (10) yields the control of column ratios by $H_m$ alone without any smallness assumption. For the weighted convolution, the kernel after division by $p_i$ is bounded on the two sides by constant multiples of $(q^3 e^{.422})^n$ and $(q\rho)^n$, both with bases strictly below $\sqrt q$.
