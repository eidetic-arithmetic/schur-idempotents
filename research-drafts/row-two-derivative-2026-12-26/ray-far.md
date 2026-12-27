# Two observations far to the right recover absolute mass variations

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use the two-sided profiles and bounds of
[Gram recovery](ray-rigidity.md#two-sided-profiles). In particular
$X P X=L$, $Y=X^{-1}$ and $p_{i+n}\lesssim \rho^n p_i$
with $0<\rho<1$. The result here includes the endpoint of
**bounded absolute** variations. It also gives a direct quantitative
argument using fixed offsets, in place of a compactness argument.

Write $P'=\operatorname{diag}p'$ with arbitrary real $p'_i$ and let
$L'$ be any real symmetric tridiagonal array. Use
$$
 D=L'-X P' X,\qquad C=L'Y-X P'=D Y.
$$
For $0<\theta<2$, put
$$
 d_i=p_i^{\theta-1}|p'_i|,\qquad
 l_i=p_i^{\theta-1}\sum_{|k-i|\le1}|L'_{ik}|.
$$
Assume $d,l\in\ell^r$ with $1\le r\le\infty$.

**Theorem.** There exist positive integers $n,N$ and constants $K,K'$
depending only on the profile bounds and $\theta$, such that
$$
 \begin{aligned}
 \|d\|_r+\|l\|_r
 &\le K\left(
 \sum_{a=n,2n}\|(p_i^{\theta-1}C_{i,i+a})_i\|_r+
 \sum_{a=0,1}\|(p_i^{\theta-1}D_{i,i+a})_i\|_r\right)\\
 &\le K'\sum_{a=0}^N\|(p_i^{\theta-1}D_{i,i+a})_i\|_r
       +\tfrac12(\|d\|_r+\|l\|_r).
 \end{aligned}                                                        \tag{1}
$$
In particular the [finite-diagonal estimate (10)](ray-rigidity.md)
holds for the entire range $0<\theta<2$. When $\theta=1$ a bounded
$p'$ with $X P' X$ tridiagonal must vanish. Indeed $l$ is then
bounded for $L'=X P' X$. There is no price hypothesis.

## Ratios of the inverse entries

Let $h$ be the increasing solution of $Lh=0$ normalized as in the
[Green estimates](ray-rigidity.md#entries-seen-from-the-far-right).
For $j\ge i+2$ and $k=i\pm1$ one has
$$
 \left|\frac{Y_{kj}}{Y_{ij}}-\frac{h_k}{h_i}\right|
     \lesssim (p_j/p_i)^2,\qquad
            -\frac{X_{ij}}{Y_{ij}}\asymp p_j/p_i .                   \tag{2}
$$
In fact, at frequency $s$ the quotient $G_{kj}/G_{ij}$ is
$\eta_{i-1}(s)$ or $1/\eta_i(s)$, where
$$
 \eta_i(s)^{-1}=1+(J_i(s)+z_i+s^2/p_i)/w_i .
$$
It differs from its zero-frequency value by $O(s^2/p_i^2)$ by
the series bound $0\le J_i(s)-J_i(0)\lesssim s^2/p_i$.
Average with weight $G_{ij}$, using
$$
 \frac{\int s^2G_{ij}\,ds}{\int G_{ij}\,ds}
                 =-p_i p_j X_{ij}/Y_{ij}\asymp p_j^2
$$
by the same Green estimates. This proves (2).

## Proof of the estimate

For $j\ge i+2$ write $\beta_{ij}=-p_i X_{ij}/(p_jY_{ij})\asymp1$.
Then (2) gives
$$
 p_i\frac{C_{ij}}{Y_{ij}}
   =p_i\frac{(L'h)_i}{h_i}+\beta_{ij} p_j p'_j
                + O\left(\frac{p_j^2}{p_i}\sum_{|k-i|\le1}|L'_{ik}|\right).
$$
Subtract the equations at $j=i+n$ and $b=i+2n$, then multiply by
$p_j^{\theta-2}$. The term involving $h$ cancels. This yields
$$
 d_{i+n}\lesssim
   \rho^{n(2-\theta)}d_{i+2n}+\rho^{n\theta} l_i
   +K_n p_i^{\theta-1}(|C_{i,i+n}|+|C_{i,i+2n}|).
 \tag{3}
$$
Here $K_n$ is finite by adjacent comparability and the lower bounds
on the two $Y$ entries at fixed distance.

To control $l$, note that
$$
 p_i^{\theta-1}|(X P' X)_{ij}|
 \le\sum_k (p_k/p_i)^{1-\theta}|X_{ik}|\,|X_{kj}|\,d_k.
 \tag{4}
$$
Since $|X_{ik}|\lesssim\min((p_i/p_k)^2,(p_k/p_i)^2)$ and
$|1-\theta|<1$, already the first two factors give uniform
exponential decay in $|i-k|$. In particular
$$
 \|l\|_r\lesssim\|d\|_r+
          \sum_{a=0,1}\|(p_i^{\theta-1}D_{i,i+a})_i\|_r ,
$$
using symmetry and adjacent comparability. Take norms in (3) and
choose $n$ large enough to absorb both small terms involving $d$.
This proves the first inequality of (1).

For the second inequality the right side of (4) gives a summable
majorant in $j-i$ after taking the $\ell^r$ norm in $i$ at a fixed
offset $j-i$. Indeed retain the exponential decay of $X_{kj}$ and
use convolution. Thus the products defining $D Y$ converge absolutely
and give $C$, since $XY=I$. In either observation of $D Y$ truncate
the sum to $|k-i|\le N$ in the product $D_{ik}Y_{kj}$. The discarded
part has weighted $\ell^r$ norm $o(1)\|d\|_r$ uniformly by (4).
Choose $N$ sufficiently large and use symmetry and adjacent
comparability on the finite part. This yields the second inequality
after increasing the constant on the finite sum if necessary.
