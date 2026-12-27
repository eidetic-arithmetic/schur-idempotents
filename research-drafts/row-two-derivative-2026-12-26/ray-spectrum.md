# The exact range of exponential weights for the column Gram

Jason Gray and Nick Etz · Research note with AI assistance from OpenAI Codex

For a graded line the tilted column Gram can lose invertibility
on a whole closed interval. The endpoints are the two extreme
long-block rates of a scalar static transmission. After the interval
there can be a second range of bounded invertibility. There the
Green formula changes by one rank-one kernel. We determine these
ranges, including the endpoints, without price hypotheses.

## Two rates and two boundaries

Use the [whole-line bounds](ray-rigidity.md#two-sided-profiles),
$XPX=L$, $Y=X^{-1}$. Let $J_i$ be the static incoming conductance
from the left before the shunt at $i$. Write
$$
 x_i=\log(p_i/p_{i+1}),\qquad
 e_i=\log(1+z_i/J_i),\qquad
 u_i=\log(1+(J_i+z_i)/w_i),\qquad h_{i+1}/h_i=e^{u_i},\quad h_0=1.
$$
The series law gives
$$
 u_i=x_i+e_i+\log(J_i/p_i)-\log(J_{i+1}/p_{i+1}).
$$
For any bounded sequence $b$ write $b[I]=\sum_{i\in I}b_i$,
$\underline b=\lim_{N\to\infty}\inf_{|I|=N} b[I]/N$ and likewise
$\overline b$ with the supremum, over consecutive intervals.
These limits exist by superadditivity and subadditivity.
In particular $\underline x>0$, $u_i$ is bounded below by a
positive constant and $\underline{u-x}\ge0$.

For $v=\alpha+\beta x$, $\alpha,\beta\ge0$, set $d_0=1$,
$d_{i+1}/d_i=\exp v_i$ and $M(v)_{ij}=d_j M_{ij}/d_i$.
For example $X(\beta x)_{ij}=(p_i/p_j)^\beta X_{ij}$.
These are entrywise definitions on the whole line. A bounded
operator will always mean one on ordinary $\ell^2(\mathbb Z)$.

**Theorem 1.** The complete tests are
$$
\begin{array}{rl}
 Y(v)\text{ bounded} &\Longleftrightarrow\ \underline{u-v}>0,\\
 X(v)\text{ bounded} &\Longleftrightarrow\ \underline{u+x-v}>0 .
\end{array}                                                          \tag{1}
$$
Within the second range,
$$
 \boxed{\quad
 0\in\operatorname{spec} X(v)
     \quad\Longleftrightarrow\quad
       \underline{u-v}\le0\le\overline{u-v} .\quad}                   \tag{2}
$$
For $\underline{u-v}>0$ the inverse is $Y(v)$.
For $\overline{u-v}<0$ it is
$$
                 (Y-h\psi^*)(v),\qquad
                 \psi_j=\lim_{i\to-\infty}Y_{ij}/h_i .               \tag{3}
$$
The subtraction is made in entries before taking the tilt.
Negative tilts are covered by transpose.

In particular for constant $v=\theta\ge0$ the bounded range of
$X(\theta)$ is $\theta<\underline{u+x}$ and its zero-spectrum set
there is $[\underline u,\overline u]$ intersected with this range.
For the mass tilt define
$$
 \sigma_-=1+\liminf_{|I|\to\infty}\frac{e[I]}{x[I]},\qquad
 \sigma_+=1+\limsup_{|I|\to\infty}\frac{e[I]}{x[I]} .
$$
Then $Y(\beta x)$ is bounded exactly up to but excluding
$\sigma_-$, and $X(\beta x)$ up to but excluding $1+\sigma_-$.
Its zero-spectrum set in this range is
$[\sigma_-,\sigma_+]$ intersected with the range. These
conclusions follow because $x[I]$ is comparable to $|I|$ for
long intervals. On the bare line $\sigma_-=\sigma_+=1$.

## Proof by a bilateral shift

For $i<j$ use the [Green estimates (4)](ray-rigidity.md#entries-seen-from-the-far-right)
$$
 Y_{ij}\asymp h_i/h_j,\qquad
 -X_{ij}\asymp p_j h_i/(p_i h_j).
$$
The tilted lower triangles decay exponentially. For the upper
triangles the two estimates give, respectively, products of
weights $\exp(-b_k)$ with $b=u-v$ and $b=u+x-v$.
Uniform exponential decrease is sufficient for boundedness.
It is necessary as well. A bounded operator has uniformly
square-summable rows, so from each starting index some initial
product of length between one and a common $N$ is at most $1/2$.
Iterate and bound the final incomplete product by a fixed constant.
This proves (1) including the strict endpoints. In the first
range inverse multiplication is absolutely convergent.

For (2) suppose $X(v)$ bounded and $\underline v>0$. The case
$v=0$ is direct. One has a bounded inverse pair $X(v-x),Y(v-x)$
since $\underline{u+x-v}>0$ and $\underline{u-x+v}>0$ control
the two triangles. Set
$$
 (B f)_i=f_i-e^{-u_i} f_{i+1},\qquad C_i=w_i e^{u_i}.
$$
Direct multiplication using $J_{i+1}=w_i(1-e^{-u_i})$ gives
$L=B^*\operatorname{diag}(C) B$. Consequently
$$
 X(v-x)X(v)=(P^{-1}B^*P)(v)\operatorname{diag}(C_i/p_i)\, B(v).      \tag{4}
$$
All products use bounded operators and the covariance identity
entrywise. The first factor on the right is invertible by a
geometric series since the subdiagonal products have rate
$-\underline{u-x+v}<0$. The middle factor is boundedly invertible.
Thus only $B(v)=I-W$ remains, with $(W f)_i=e^{v_i-u_i}f_{i+1}$.

For clarity the spectrum of this invertible bilateral shift is
the entire closed annulus with radii
$\exp(-\overline{u-v}),\exp(-\underline{u-v})$. The norms of the
powers and inverse powers give the radii by the spectral radius
formula. Modulation by $e^{i n t}$ at site $n$ gives rotational
invariance. A missing intermediate circle would give a nontrivial
Riesz projection onto the part inside that circle. It commutes
with every modulation, hence is diagonal, and commutes with $W$,
hence is scalar. This proves (2).

## The two positive solutions and the change of inverse

Let $\eta_i(s)$ denote the left transmission at frequency $s$,
so $\eta_i(0)=e^{-u_i}$. At $s>0$ put
$$
 \alpha_j(s)=\prod_{k<j}\eta_k(s)/\eta_k(0),\qquad
 m_j=\int_0^\infty G_{jj}(s)\alpha_j(s)\,\frac{2\,ds}{\pi},
 \qquad G=(L+s^2P^{-1})^{-1}.
$$
The [transmission estimates](ray-rigidity.md#entries-seen-from-the-far-right)
give $0\le-\log\alpha_j(s)\lesssim s^2/p_j^2$. Thus $m_j\asymp1$
by integrating up to $p_j$ for the lower bound, and
$$
 Y_{ij}=\frac{h_i}{h_j}\int G_{jj}\,\frac{\alpha_j}{\alpha_i}\,
            \frac{2\,ds}{\pi}\quad(i\le j),\qquad \psi_j=m_j/h_j.
$$
The limit defining $\psi$ follows by dominated convergence.
Moreover for $i<j$,
$$
 0\le Y_{ij}-h_i\psi_j
     \lesssim \frac{h_i}{h_j}(p_j/p_i)^2 .                            \tag{5}
$$
Indeed the difference integrand is $G_{ij}(1-\alpha_i)$.
Use $1-\alpha_i\lesssim s^2/p_i^2$ and
$\int s^2G_{ij}\,2ds/\pi=-p_i p_j X_{ij}$.

Both $Xh=0$ and $X\psi=0$. For the first pass to the limit in
$XY=I$ with the column index tending to $+\infty$, dividing the
column by its value at zero. The Green product and concentration
at frequencies $s=O(p_j)$ give the ratio limit $h_k$ for each
fixed $k$ (also immediate from (5)), dominated by a constant
times $h_k$ at all $k$. For the second send the column index
$j$ to $-\infty$ and divide by $h_j$, using domination by
$C/h_k$. The entry estimates for $X$ give summable majorants
in both cases.

When $\overline{u-v}<0$, the tilted difference in (3) has
exponentially decreasing lower triangle by $\psi_j\asymp1/h_j$.
Its upper triangle decays exponentially by (5) and (1).
Multiplying by $X(v)$ on either side now gives the identity
since both rank-one products vanish. This proves (3).

**Theorem 2.** Every nonnegative solution of $X f=0$ with
convergent rows is a nonnegative linear combination of $h,\psi$.

**Proof.** Such a solution obeys $f_i\ge Y_{ij} f_j/Y_{jj}$
for all $i,j$. Indeed on a finite interval containing $j$ use
the column of the inverse principal block of $X$, normalized
to $f_j$ at $j$. The restricted $f$ is superharmonic there
by the off-diagonal signs. Comparison off $j$ follows from
inverse positivity of positive definite matrices with nonpositive
off-diagonal entries. Pass to the limit by the uniform lower
bound on $X$ and Galerkin convergence. Thus
$f_j\lesssim f_0(h_j+1/h_j)$.

Take a tridiagonal matrix $D$ with rows having central coefficient
one and killing $h,\psi$ on either side. More explicitly choose
the two remaining entries by $(Dh)_i=(D\psi)_i=0$.
The systems after row normalization by $h_i,\psi_i$ respectively
are uniformly nonsingular since $h_{i+1}/h_i$ is uniformly
greater than one and $\psi$ is nonincreasing. The latter follows
from the voltage maximum principle on the right of the source
in the limit defining $\psi$. In particular $D$ is bounded.
Equation (5) and its reflection give
$$
 \sum_j |(D Y)_{ij}|(h_j+1/h_j)<\infty
$$
for each $i$. At the right end the subtracted term in (5)
is killed by $Dh=0$, at the left end by $D\psi=0$.
Since $\sum_k |X_{jk}| f_k=2X_{jj} f_j$, we may associate
$(D Y)(X f)=D f=0$. The two outer coefficients of $D$ are
nonzero by the same strict separation, so the solution space
of this recurrence is spanned by $h,\psi$. Positivity at
the two ends fixes the signs of the two coefficients. $\square$

## Reading the boundary from one cut

On the left half ending at $-1$ the [single-cut data](ray-weights.md#a-sum-rule-with-bounded-endpoint-error)
give, for $I=[-N-1,-l-1)$,
$$
 x[I]=\tfrac12\sum_{n=l}^{N-1}\log Q_n+O(1),\qquad
 e[I]=-\sum_{n=l}^{N-1}\log(K_n Q_n^{3/4})+O(1).
$$
The first uses $\lambda_n\asymp p_{-1-n}^2$, the second is the
spectral sum rule. The errors are uniform in both endpoints.
Consequently replacing $x,e$ by these spectral sums recovers
all the preceding extreme rates for blocks in the left half.
For the operator conclusions on the whole line one uses blocks
in the whole line. On a minimal translation family the two
rate calculations agree, since every finite block can be
approximated arbitrarily far in the past.

For the Schur price problem at $t_*\le t\le1.2751590669$, take a
minimal family in a nonbare backward limit, if there is one.
By [backward rigidity](ray-pure.md#from-stationary-laws-to-individual-lines)
and [the sum rule](ray-weights.md#a-sum-rule-with-bounded-endpoint-error)
it has $\sigma_->1$. In particular on such a family the full
mass tilt $P X P^{-1}$ has the bounded inverse $P Y P^{-1}$.
Conversely failure of bounded invertibility at this tilt on a
minimal family forces the bare family. Excluding the strictly
invertible case from the prices is still needed for global rigidity.
