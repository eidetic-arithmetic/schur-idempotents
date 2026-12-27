# The missing mass at the left end and a test by the entrywise square

Jason Gray and Nick Etz · Research note with AI assistance from OpenAI Codex

The same-price bare line and **every** nonbare solution are on
opposite sides of a test with a uniform gap. The kernel in the
test uses only the two Grams. Its application to the column masses
is sensitive to the order of two absolutely convergent matrix
operations on the bare line.

## A boundary term in transferring the shunt masses

Start with arbitrary [graded masses](ray-rigidity.md#two-sided-profiles).
Use $P=\operatorname{diag}p$, $L$ the edge Laplacian with shunts $z$,
$XPX=L$ and $Y=X^{-1}$. Put
$$
 \lambda=X\mathbf1,\qquad H_{ij}=Y_{ij}\lambda_j .
$$
Use the left input $J_i$, the increasing solution $h$ of $Lh=0$
and the decreasing solution $\psi$ of $X\psi=0$ with
$\psi_i=\lim_{j\to-\infty}Y_{ji}/h_j$ as in
[the two positive solutions](ray-spectrum.md#the-two-positive-solutions-and-the-change-of-inverse).
Write $c_\infty=\lim_{j\to-\infty}J_j h_j$. It exists since
$J_{j+1}h_{j+1}=J_jh_j+z_jh_j$.

**Theorem 1.** The following are equalities of absolutely convergent
sums, with $\lambda_i\asymp1$ and $H$ stochastic.
$$
 \begin{aligned}
 p_i\lambda_i&=(Yz)_i+c_\infty\psi_i,\\
 p_i\lambda_i^2&=(H^\top z)_i+c_\infty\psi_i\lambda_i .              \tag{1}
 \end{aligned}
$$
The coefficient $c_\infty$ is positive precisely when
$\sum_{j<0}z_j/p_j<\infty$. In the absence of that boundary term
$H$ sends the singleton masses to the masses $p_i\lambda_i^2$.

**Proof.** For a fixed $i$ apply $LY=XP$ and sum rows $j\ge l$
of column $i$. Telescoping gives
$$
 p_i\sum_{j\ge l}X_{ji}
  =\sum_{j\ge l}z_jY_{ji}+ w_{l-1}(Y_{li}-Y_{l-1,i}).
$$
The other endpoint term vanishes by decay. The left flux differs
from $J_lY_{li}$ by $o(1)$ since
$1-h_{l-1}/h_l=J_l/w_{l-1}$, $Y_{mi}/h_m\to\psi_i$ and
$w_{l-1}h_{l-1}$ stays bounded there. This proves (1) by
nonnegativity. Now $J_i\asymp p_i$ and the product of the
increments $1+z_j/J_j$ gives the stated criterion.
Using $Y_{ji}\asymp h_j/h_i$ for $j\le i$ and $\psi_i\asymp1/h_i$
in the first equality gives
$$
 p_i\lambda_i\gtrsim
 (c_\infty+\sum_{j<i}h_jz_j)/h_i=J_i .
$$
The upper bound follows from the absolute row sums of $X$.
The identity $H\mathbf1=\mathbf1$ follows by exponential decay.
$\square$

In particular there is an exact formula for the energy of the
differences of $Hf$ along the line. For $\sum_i p_i f_i^2<\infty$,
$$
 \sum_i w_i\big((Hf)_{i+1}-(Hf)_i\big)^2
  =\sum_i z_i\operatorname{Var}_{H_{i,\cdot}} f
          +c_\infty\sum_i\psi_i\lambda_i f_i^2 .                     \tag{2}
$$
Indeed $H^\top L H=\operatorname{diag}(p_i\lambda_i^2)$ and (1)
gives the second moments. First use finite support, then use
$L\asymp P$ and continuity, with the second moments controlling
the integrals of the conditional means squared.

For example write $F_i(m)=\sum_{j>m}H_{ij}$ and
$D_{im}=F_{i+1}(m)-F_i(m)$. Each column of $D$ is a strictly
positive probability, since a Green column decreases strictly
away from its source at positive frequencies. Use the right tail
if $i\le m$ and the complementary left tail otherwise.
Telescoping uses the exponential decay of $H$. For $m\le n$,
polarization on two right tails gives
$$
 \sum_i w_i D_{im}D_{in}
 =\sum_i z_i F_i(n)(1-F_i(m))
      +c_\infty\sum_{j>n}\psi_j\lambda_j .                           \tag{3}
$$

## A kernel with a strict gap on the bare line

Assume now the prices $X_{ii}=v_i^\top Yv_i=t$ everywhere,
$b_i=Y_{ii}=t$ wherever $z_i>0$, and $t_*\le t\le1.2751590669$.
Define
$$
 C=2I-X\circ X,\qquad
 K=Y C-\operatorname{diag}(Xb/t),                                    \tag{4}
$$
where $\circ$ is **entrywise** multiplication. First form this
bounded matrix and only then apply it to $p$.

**Theorem 2.** The rows of $K$ are absolutely summable against $p$.
There is the following dichotomy.
$$
 \boxed{\quad
 \begin{array}{ll}
 (Kp)_i=0                         &\text{on every nonbare solution},\\
 (Kp)_i<-.006\,p_i                &\text{on the bare line}.
 \end{array}\quad}                                                     \tag{5}
$$
In the first case $c_\infty=0$ in (1)–(3). The identity giving
the first line has a one-sided version. If the condition at positive
shunts is weakened to $b_i\ge t$, and $z_i/p_i$ is bounded below
by a positive constant somewhere in each sufficiently long block
far enough to the left, then
$$
                      Kp=Y\,\operatorname{diag}(z)(b/t-\mathbf1)
                      \ \ge\ 0 .                                    \tag{6}
$$

In particular a sufficient sign test for rigidity, using just
the price problem with equality, is
$$
 K_{ii}\le .096,\quad K_{i,i\pm1}\le-.051,\quad
 \sum_{|j-i|\ge2}(K_{ij})_+p_j\le .005 p_i                          \tag{7}
$$
on arbitrarily long blocks. On a nonbare solution (7) would imply
$.051(p_{i-1}+p_{i+1})\le .101p_i$ throughout the block. Dividing
by $p_i$ and summing, each internal edge contributes at least
$.102$ by the arithmetic-geometric mean inequality. This is
impossible for more than 102 sites. The bare line satisfies
the bounds strictly with no positive tail at all.

**Proof of the first line and (6).** The diagonal of $LY=XP$,
with the edge prices, gives
$$
 2tp_i=(Lb)_i+t(w_{i-1}+w_i)+z_i b_i .
$$
The diagonal of $XPX=L$ is $(X\circ X)p$. Hence
$$
              C p=L b/t+\operatorname{diag}(z)(b/t-\mathbf1).        \tag{8}
$$
On any nonbare solution the requisite lower bound on shunts in
backward blocks follows from the
[unmarked theorem and backward limit argument](ray-pure.md#from-stationary-laws-to-individual-lines).
Then $J_jh_j$ decreases at least geometrically over long blocks
toward the left, and $c_\infty=0$. In particular
$\sum_jY_{ij}p_j<\infty$ for each $i$, by $Y_{ij}\asymp h_j/h_i$
to the left and the forward mass decay. The absolute rows of
$C,L$ applied respectively to $p,\mathbf1$ cost $O(p_i)$ by
the diagonal identity and local mass bounds. Thus we can apply
$Y$ in (8) in either order. Now $Y L=P X$, proving (6) and
the first line of (5).

## The sign calculation

Use $A,B$ for the [bare kernels](ray-cuts.md#cauchy-kernels-of-the-bare-gram),
$q=q_t$, $b_0=B_{00}$, $\kappa=t(1-q)/(1+q)$, and
$x_n=-A_{0n}$ for $n\ge1$. In this paragraph subscripts on kernels
denote Toeplitz coefficients. We use
$.763<q<.7681$, $t-.01<b_0\le t$ as in
[the bare comparisons](ray-three-bands.md).
On the bare line $C$ has diagonal $c=2-t^2$ and coefficients
$-x_n^2$. Also $C(q^i)_i=0$ by (8), since $b$ is constant.
The bare series gives
$$
 B_n=\sum_{m\ge0}d_m r_m^{|n|},\qquad
 d_m=\frac{t(1-q)q^m}{2(1-q^{2m+1})},\qquad r_m=q^{2m+1}.
$$
All these computations use ordinary convolution before any tilt
by the masses.

At $n\ge1$ the contribution of $m=0$ to $(BC)_n$ is
$$
 d_0\sum_{l\ge1}x_{n+l}^2(q^{-l}-q^l).
$$
Indeed continue $q^j$ to all negative $j$ without reflection
and use the zero of $C$. For $m\ge1$ an upper bound on the
contribution is
$$
                  d_m r_m^n\big(c-x_1^2(r_m+r_m^{-1})\big).
$$
This keeps only the two neighbors in the subtraction. All such
terms are negative. The first negative term already dominates the
positive one, since
$$
 \begin{aligned}
 d_0 x_2^2 q^{-3}
   \left(\frac{q^{-1}}{1-q^3}-\frac{q}{1-q^5}\right)&<.013,\\
 d_1\big(x_1^2(q^3+q^{-3})-c\big)&>.016 .
 \end{aligned}
$$
For the first bound divide by $q^{3n}$ and use
$x_{n+l}\le x_2 q^{2(n+l-2)}$. Both bounds follow by direct
substitution of the two endpoints for $q$, using
$d_0<.638,\ d_1>.205,\ x_1>.4148,\ x_2<.0811,\ c<.3744$.
This proves strict negativity off the diagonal. The reflected
$m=0$ term is $O(q^{4n})$. The other terms combined are
$O(q^{3n})$ in absolute value by convolution with $C$.
Thus even the full mass tilt is summable.

Finally $B_1=b_0-t/2$ and $B_2=B_1-tq/(2(1+q+q^2))$ give
$$
 K_0\le c b_0-2x_1^2B_1-\kappa b_0/t<.096,\qquad
 K_1\le c B_1-x_1^2(B_0+B_2)<-.051.
$$
Use $1.265<b_0\le t<1.27516$, $\kappa/t>.1311$ and
$q/(1+q+q^2)<.326$ along with the previous bounds.
The two adjacent terms alone give $K_0+(q+q^{-1})K_1<-.006$.
This proves (5). On this branch summing $YC$ first was essential,
since $Yp$ diverges. $\square$

The remaining issue for (7) is to control the positive tail on
actual mixed profiles together with the three central coefficients.
Exponential decay in the ordinary, untilted matrix norm by itself
does not give uniform control of that tail.
