# Adjacent Gram entries and mass ratios by finite trials

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Assume the translated price equations and $t_*\le t\le1.2751590669$, as in [the pointwise voltage bound](ray-ratio.md). Put
$$
 x_i=-X_{i,i+1}/t,\qquad a_i=-v_{i-1}^*Yv_i/t,\qquad
 g_i=(Y_{ii}-Y_{i+1,i+1}+t)/(2t).
$$
The following estimates hold at each site, with no assumption of stationarity.

**Theorem.** We have
$$
 \begin{gathered}
 .253<x_i,a_i<.437,\qquad x_{i-1}+x_i>.522,\qquad a_{i-1}+a_i>.522,\qquad
 .350<g_i<.650,\\
 g_i+x_i>.692,\qquad g_i+x_{i-1}>.650,\\
 4g_i+3x_i+x_{i-1}>2.756,\qquad
 2g_{i-1}+3g_i+6x_{i-1}>3.694.
 \end{gathered}                                                         \tag{1}
$$
In particular, with $j=i+1$,
$$
 \boxed{\quad
 1/3.82<p_j/p_i<3.82,\qquad
 1/4<w_j/w_i<4,\qquad
 1/2.22<w_i/p_i,\ w_i/p_j<2 .\quad}                                     \tag{2}
$$
Here both ratios of the edge to its endpoints are in $(1/2.22,2)$. The static bound
$$
                         1+(J_i+z_i)/w_i<1.642                         \tag{3}
$$
holds, with $1.6$ in place of $1.642$ if $Y_{ii}=t$. As usual $J_i$ denotes the incoming conductance from the left ground. The same bounds hold on reversing direction and using the input from the other side.

## Eight integer trials

On $m=23$ consecutive sites take $X^{1/2}\delta_i$ and $Y^{1/2}v_i$, each divided by $\sqrt t$. Their joint Gram is
$$
                 M=\begin{pmatrix}D&S/t\\ S^*/t&L\end{pmatrix},
              \qquad S_{ij}=\mathbf 1_{i=j}-\mathbf 1_{i=j+1}.
$$
Both diagonal blocks have diagonal one and nonpositive off-diagonal entries. They have nonnegative row sums. Indeed the infinite edge block has zero row sum by telescoping, and its off-diagonal signs are the [edge voltage signs](ray-cuts.md#controlling-the-scalar-terms). For $X$ the off-diagonal sign and row sum bound follow from its Green formula. On a grounded window with $K_s=(L_{\rm phys}+s^2P^{-1})^{-1}$, the integrand is $P^{-1}(I-s^2 K_s P^{-1})$. Here $L_{\rm phys}$ is the physical Laplacian with singleton shunts. Use $K_s\ge0$ entrywise and $s^2 K_s P^{-1}\mathbf 1\le\mathbf 1$ by the maximum principle. Restrict first to the fixed block and then pass to the limit. All these block properties are preserved by interchanging $D,L$ and reversing both orders since reversing $S^*$ gives $S$.

For $i<j$ in the same block write $c_{ij}=-M_{ij}\ge0$. To prove a lower bound on $\sum b_{ij} c_{ij}$ choose a positive semidefinite $Z$ of the same size as $M$ and numbers $r_i\ge0$ such that $b_{ij}+2Z_{ij}+r_i+r_j\ge0$ on those pairs. Using $\operatorname{Tr}(MZ)\ge0$ and $\sum_{j\ne i}c_{ij}\le1$ within each block, we get
$$
 \sum b_{ij} c_{ij}\ge
       -\operatorname{Tr}Z-\frac2t\sum_{i,j=0}^{m-1}S_{ij}Z_{i,m+j}
       -\sum r_i.                                                      \tag{4}
$$
All trials use a negative cross sum, so $t$ can be replaced by $1.27516$.

Take $i$ to be site $11$ in the block numbered $0,\ldots,22$. Use the entries $x=x_i,y=x_{i-1}$ in $D$ and partial sums in $L$,
$$
 g=\sum_{j<i}(-L_{ji}),\qquad b=\sum_{j<i-1}(-L_{j,i-1}).
$$
The eight [trials](ray-shares.dat) give lower bounds as follows.
$$
 \begin{array}{c|rrrrrrrr}
  &x&-x&g&g+x&4g+3x+y&2b+3g+6y&g+y&x+y\\ \hline
  \text{strict lower bound}&.253&-.437&.350&.692&2.756&3.694&.650&.522
 \end{array}
$$
Run the [integer checker](ray-shares.py) with standard Python 3,
~~~sh
python3 -B ray-shares.py
~~~
Each trial starts with a rank, the $46$ initial multipliers in units $10^{-7}$, and that many rows of $46$ integers each in the same units. Their column Gram is $Z$. The checker clips any negative initial multiplier to zero and visits each pair in each block, increasing $r_j$ by any deficit in $b_{ij}+2 Z_{ij}+r_i+r_j$. This leaves the previous inequalities valid. It then checks (4) against the required bound by integer arithmetic.

The full left sums in $L$ are $g_i,g_{i-1}$ by telescoping, so the lower bounds give (1), including the $a$ estimates by interchanging the blocks. Reflection gives the upper bound on $g_i$ and the reflected forms of all the inequalities.

## From entries to masses

Take $y=x_{i-1}$, $x=x_i$, $g=g_i$, $h=1-g_{i-1}$. The [share inequalities](ray-cuts.md#controlling-the-scalar-terms) give
$$
                 x p_i\le g w_i\le (1-y)p_i,
      \qquad y p_i\le h w_{i-1}\le(1-x)p_i.
$$
Thus $w_i/p_i\le(1-y)/g<2$ since $g+y>.650$ and $g>.350$. Also $p_i/w_i\le g/x<1+.308/.253<2.22$ by $1-g+x>.692$. Reflect for the other endpoint.

We have
$$
     p_{i+1}/p_i\le (1-g)(1-y)/(g x).
$$
For $g\ge .436$ this is less than $.564\cdot.747/(.436\cdot.253)<3.82$. Below $.436$ use $3x>2.756-4g-y>0$. The resulting bound decreases with $y$ since $2.756-4g>1$, giving
$$
                 \frac{3(1-g)\cdot.747}{g(2.503-4g)}.
$$
This is convex in $g$ by partial fractions, and at both $.350$ and $.436$ it is less than $3.82$.

For the edge ratio $w_i/w_{i-1}\le (1-y)h/(yg)$, suppose $(1-y)h\ge4yg$. By (1), $h<1.5g+3y-.847$, so
$$
              (1.5-5.5y)g>(1-y)(.847-3y).
$$
If $y\ge3/11$, replace $g$ on the left by $.350$ to obtain $-3y^2+1.922y-.322>0$, impossible by the discriminant. For $.253\le y\le3/11$ use $g\le(1-y)h/(4y)<.650(1-y)/(4y)$ to obtain $.650(1.5-5.5y)>4y(.847-3y)$, impossible by checking the two endpoints of this convex difference. Reflection gives the other directions in (2).

## Static input

In the [one-edge spectral test](ray-ratio.md#the-spectral-estimate) put $T=1.27516$, $U=1+(J_i+z_i)/w_i$. The coefficient $.763/\sqrt{.237}$ there bounds $(1-x_{i+1})/\sqrt{x_i}$. By (1) the latter is at most
$$
      (.478+x_i)/\sqrt{x_i}\le .731/\sqrt{.253}<1.454 .
$$
Consequently
$$
 1\le [T(1-g)-(U-1)Y_{i,i+1}]
            (T+1.454\sqrt{U g}/(1-g)).
$$
Use $Y_{i,i+1}\ge1.233-T\min(g,1-g)$. As in that test the right side decreases in $U\ge1.6$ while positive. At $U=1.642$ the maximum is at $g=1/2$, by the same derivatives with $K=1.454\sqrt{1.642}$, and is less than $.999$. If $Y_{ii}=t$, use $Y_{i,i+1}=t(1-g)$ directly with $t(1-g)$ also in the first term. Then $g<.517$. At $U=1.6$ the resulting upper bound $T(2-U)(T(1-g)+1.454\sqrt{U g})$ is increasing through $.517$ and below $.989$ there. This proves (3).
