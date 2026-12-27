# Determining a ray from either half of its Jacobi matrix

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use the [bounds on translated profiles](ray-response.md#a-boundary-uniqueness-theorem)
$$
 w_i\asymp p_i\asymp p_{i+1}>0,\qquad 0\le z_i\lesssim p_i,\qquad
 p_{i+k}\le C\rho^k p_i\quad(k\ge0),\qquad \rho<1 .
$$
Use the Jacobi operator $A=P^{1/2}LP^{1/2}$, with diagonal $a_i=p_i(w_{i-1}+w_i+z_i)$ and off-diagonal $-c_i=-w_i\sqrt{p_i p_{i+1}}$. Work with the grounded realization, so $A\asymp P^2$ as forms, with finite sequences a form core. In particular the left principal half has a positive spectral gap and the right principal half is bounded. We use
$$
                    (\sqrt A)_{ii}=p_i X_{ii}
$$
from [the column formula](ray-response.md#recovering-the-jacobi-coefficients).

**Theorem.** Retain either principal half of $A$, including index zero. Knowledge of this half and of $(\sqrt A)_{jj}$ on **any infinite subset** of that half determines the other half and the connecting Jacobi coefficient among all such profiles. In particular one entire half of the mass list determines the whole mass list for profiles with $X_{ii}=t$ at a given $t$ and a given crossing edge mass. No edge or singleton price assumption is needed.

More generally we may replace the omitted side by any nonnegative self-adjoint operator, coupled through a vector to index zero, keeping the whole operator nonnegative. If the omitted operator and coupling have a different spectral measure at that vector, then the two diagonals of the square roots differ with constant strict sign at **all sufficiently distant sites** on the retained half.

**Corollary.** No grounded finite-total-mass optimizer has a right tail agreeing exactly, up to scale, with a translated profile at the same column price. In particular it cannot have eventually periodic triples
$$
                    (p_{i+1}/p_i,\ w_i/p_i,\ z_i/p_i)
$$
of **any** period on a ray with positive masses on the spine. This concerns exact agreement. It permits convergence to limiting ratios.

## Resolvent comparison

Write the omitted side as $B$, the coupling as $-v$ and the spectral measure of $B$ at $v$ as $\sigma$. In the reference list $v=c_{-1}\delta_{-1}$ if we keep the right, $v=c_0\delta_1$ if we keep the left. Use primes for the replacement. Put
$$
 m(s)=\int\frac{d\sigma(x)}{x+s^2},\qquad
 G=(A+s^2I)^{-1},\qquad g_j=G_{jj}.
$$
By two Schur complements,
$$
 g_0-g'_0=(m-m')g_0g'_0,\qquad
 g_j-g'_j=V_j^2(g_0-g'_0),\qquad
 V_j=G_{j0}/g_0=G'_{j0}/g'_0 .
$$
Indeed $V_0=1$, and going from zero to $j$ multiply by the traversed $c$ times the diagonal resolvent at the near endpoint of the principal half still ahead, including that endpoint. Each such factor is positive and decreasing in $s$. Hence the square root difference, replacement minus reference, is
$$
        (\sqrt{A'})_{jj}-(\sqrt A)_{jj}
        =\int_0^\infty f(s)V_j(s)^2\,ds,\qquad
        f(s)=\frac2\pi s^2(g_0-g'_0).                                \tag{1}
$$
Here $f$ is integrable, bounded near zero and $O(s^{-4})$ at infinity by $g_0,g'_0\le s^{-2}$ and finiteness of the measures. Each $V_j$ is bounded at infinity. At zero the product in (1) is bounded by the same resolvent inequality at $j$.

Suppose $\sigma\ne\sigma'$. When keeping the right, $f$ has strict constant sign near zero. Indeed compare the moments of $x^{-1}$ in order, starting at power one. The reference measure is supported away from zero. If all these moments agree, the other measure is also supported away from zero by the moment bounds, and polynomial approximation on a compact interval for $x^{-1}$ gives equality of the measures weighted by $x^{-1}$. Otherwise expand $(x+s^2)^{-1}$ in $s^2$ through all the matching terms. After division by $(-s^2)^k$ for $k$ matching terms, the remainder is $x^{-k}/(x+s^2)$. Monotone convergence gives the first different moment, allowing infinity for the replacement. With $k=0$ this argument includes any atom at zero.

When keeping the left, $f$ has strict constant sign at infinity. Now $B$ is bounded in the reference list. Compare nonnegative integer moments in order starting at power zero, expanding $s^2/(x+s^2)$ in $1/s^2$. The remainder after division by $(-1/s^2)^k$ is $x^k s^2/(x+s^2)$, and the same argument applies.

## Keeping the right

Choose $\delta>0$ with constant strict sign on $(0,\delta)$. Then
$$
                     V_j(\delta)/V_j(\delta/2)\longrightarrow0 .
$$
In fact each successive factor in this ratio tends to $1/4$ since the norm of the principal half starting at $k$ is at most $C p_k^2\to0$. The absolute integral in (1) over $(0,\delta)$ is at least $V_j(\delta/2)^2\int_0^{\delta/2}|f|$, whereas the part above $\delta$ is bounded by $V_j(\delta)^2\int_\delta^\infty|f|$. This proves eventual strict sign.

## Keeping the left

For $j\le0$ write
$$
 D_j(y)=\lim_{h\to-\infty}\det(I+y A_{[h,j)}^{-1}).
$$
Here the principal restriction is taken **before** inversion. The limit exists coefficientwise and locally uniformly. Each coefficient increases under enlargement by the principal minor expansion and the Schur comparison of inverses. The trace of the inverse is at most $C\sum_{i<j}p_i^{-2}\lesssim p_j^{-2}$, so the degree $r$ coefficient is at most $(C' p_j^{-2})^r/r!$. In particular $D_j(y)\to1$ as $j\to-\infty$ for fixed $y$.

All traversed resolvents have positive finite values at zero. The diagonal cofactor formula in the products for $V_j$ gives
$$
              \frac{V_j(s)}{V_j(0)}=\frac{D_j(s^2)}{D_0(s^2)} .
$$
Indeed the finite interval determinants telescope, and the resolvents converge by the form core and the spectral gap. In particular $D_j(s^2)/D_0(s^2)=O(s^{-2|j|})$ at infinity. Put $F=f/D_0(s^2)^2$. This function has all moments since $D_0$ dominates a polynomial of every degree with positive coefficients. Its eventual strict sign implies a least $r\ge0$ with $\mu_r=\int_0^\infty s^{2r}F(s)\,ds\ne0$. Indeed the absolute moment from an interval beyond the last possible sign change eventually dominates the entire contribution from before that point.

Write $D_j(y)^2=\sum_{k\ge0}d_{j,k}y^k$. All coefficients are positive, and
$$
                  d_{j,r+n}\le d_{j,r}d_{j,n}.
$$
This holds for elementary symmetric functions of the eigenvalues of the finite inverse repeated twice and passes to the limit. In the integral $\int F D_j(s^2)^2$ the degrees below $r$ give zero. Dividing the remaining polynomial series by $d_{j,r}$ gives a function between $s^{2r}$ and $s^{2r}D_j(s^2)^2$. For $j\le j_0<-r$, the upper bound with $D_{j_0}$ is integrable against $|F|$ by the cofactor formula. Hence
$$
          \frac{1}{d_{j,r}}\int F D_j(s^2)^2\,ds\longrightarrow\mu_r
                           \qquad (j\to-\infty).
$$
Together with (1) this gives eventual strict sign also on the left.

If the measures agree and both lists are Jacobi, the mass of the measure determines the square of the crossing coefficient. The normalized measure gives the endpoint resolvent of the omitted side. The [successive high-frequency limits](ray-response.md#recovering-the-jacobi-coefficients) recover all remaining Jacobi coefficients in order. When $X_{ii}=t$ the square root diagonal determines all $p_i$, then the off-diagonals give all $w_i$ and the diagonals give all $z_i$. This proves the theorem.

## Comparison with an actual grounded optimizer

An exact tail match would give a common principal right half, cutting sufficiently deep so the crossing edge also agrees. It would give identical square root diagonals there. But the omitted side of the finite-total-mass optimizer is bounded since the column masses and the sum of row masses are bounded. The reference spectral measure on the omitted left side has unbounded support. Indeed
$$
                \|B^k v\|\ge c_{-1}c_{-2}\cdots c_{-k-1}
$$
by the unique shortest walk to $-k-1$, and this grows faster than exponentially. The theorem rules out such a match.

For eventually periodic triples, the product of the column ratios over a period is strictly less than one by summability. Extend those triples in both directions to obtain a reference with the displayed bounds. Its column prices are periodic by scaling. They must agree with the actual constant column price. For detail, use physical Green matrices $H=(L+s^2P^{-1})^{-1}$ on the common right portion. At the cut $H_{00}$ and $H'_{00}$ are bounded uniformly in $s$ by the resistance to ground on the left. For the reference use the finite sum of inverse conductances towards $-\infty$. At $j>0$ the diagonal difference is the cut difference times the square of the common voltage ratio $H_{j0}/H_{00}$. This ratio is at most
$$
                 \min(1,w_{j-1}p_j/s^2)
$$
by monotonicity along the path and the last shunt $s^2/p_j$. Therefore the price difference is at most
$$
            C\int_0^\infty\frac{s^2}{p_j^2}
               \min(1,C' p_j^2/s^2)^2\,ds=O(p_j).
$$
It tends to zero, proving the asserted price match by periodicity. The first part of the corollary now finishes the proof.
