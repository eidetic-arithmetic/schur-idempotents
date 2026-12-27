# A sharp cost for moving the spectral boundary

Jason Gray and Nick Etz · Research note with AI assistance from OpenAI Codex

There is a local formula for the trace entropy in the
[corrected shunt cost](ray-shunt-entropy.md). It is jointly convex
in two rates, the ungrounded resistance slope and the extra growth
of the left harmonic function. At given mean rates the geometric
line with a constant relative shunt is the unique minimizer when
the second rate is positive. At the Schur prices even approach to
this bound on long backward blocks forces the entire line to be bare.

## The two rates

Use the [graded line](ray-spectrum.md#two-rates-and-two-boundaries)
with no prices for now. Denote the ungrounded left resistance by
$R_i=\sum_{j<i}1/w_j$, the actual incoming conductance before
adding $z_i$ by $J_i$, and put
$$
 \begin{aligned}
 H_i&=\tfrac12\log(R_{i+1}/R_i),&
 K_i&=\tfrac12\log(1+(J_i+z_i)/w_i),&
 y_i&=2(K_i-H_i),\\
 x_i&=\log(p_i/p_{i+1}),&
 e_i&=\log(1+z_i/J_i),&
 \zeta_i&=R_i z_i .
 \end{aligned}
$$
All variables are bounded, $H_i$ is bounded away from zero and
$y_i\ge0$ since $J_i R_i\ge1$. The sums of $2H-x$ and $y-e$ on
arbitrary intervals are bounded. Indeed these are the increments
of $\log(p_i R_i)$ and $-\log(J_i R_i)$ respectively.

Define
$$
 \begin{aligned}
 F(H,y)&=\frac{\cosh(H+y)-\cosh H}{\sinh H}
         =\sinh y+\coth H\,(\cosh y-1),\\
 D(H,y)&=F(H,y)-y .
 \end{aligned}
$$

**Theorem.** With $r_i=J_i R_i-1$ one has the pointwise formula
$$
              \zeta_i=F(H_i,y_i)+r_{i+1}-r_i.                       \tag{1}
$$
For a stationary law up to scaling, using
$M_{ij}=\sqrt{R_i/R_j}$ for $i\le j$ and symmetry,
$C=\sqrt\zeta M\sqrt\zeta$ and $L(x)=x-1-\log x$,
$$
 \boxed{\quad
 \tau L(I+C)=\mathbb E D(H_i,y_i)
      \ \ge\ D(\tfrac12\mathbb E x_i,\mathbb E e_i)
      \ \ge\ \frac{(\mathbb E e_i)^2}{\mathbb E x_i} .\quad}          \tag{2}
$$
If $\mathbb E e_i>0$, equality in the first inequality holds
exactly for constant $H_i,y_i$ across the law. In mass variables
this means constant edge ratio and constant $R_i z_i$. The column
masses need only satisfy the grading bounds. For $\mathbb E e_i=0$
both sides vanish without any slope restriction beyond grading.

**Proof.** Set $l_i=r_i+\zeta_i$. Series reduction and the two
slope definitions give
$$
 r_{i+1}=l_i e^{-2K_i},\qquad
 l_i=\frac{e^{y_i}-1}{1-e^{-2H_i}}.
$$
Thus $l_i-r_{i+1}=F(H_i,y_i)$. For the log determinant use
$Z=M^{-1}$. The leading pivots of $Z+\zeta$ with the left inputs
already included are
$$
             a_i=R_i(w_i+J_i+z_i)=e^{y_i}/(1-e^{-2H_i}).
$$
Indeed $Z+\zeta=B^* \operatorname{diag}(a) B$ with
$(Bv)_i=v_i-e^{-H_i-y_i}v_{i+1}$. Multiplication checks both
diagonals. The shifted part of $B$ has norm less than one, so
$\tau\log(B^*B)=0$ by scaling it from zero and differentiating
the trace log. Every positive power of the shifted part has zero
trace. Hence $\tau\log(Z+\zeta)=\mathbb E\log a_i$, and subtracting
the same formula at $y=0$ gives $\tau\log(I+C)=\mathbb E y_i$.
Now use (1).

For convexity of the product $\coth H\,(\cosh y-1)$ the ratios
$g g''/(g')^2$ of its two factors are $2\cosh^2 H$ and
$\cosh y/(1+\cosh y)$ for $y>0$. Their product exceeds one.
Thus $F,D$ have positive definite Hessians in the interior and
extend convexly to $y=0$. The tangent at any positive mean $y$
is strict away from that point, giving the equality condition.
Constant $H,y$ fix $l,r$ and hence $\zeta$, and the converse
follows by scaling the conductance recursion. Finally
$D(H,y)\ge y^2/(2H)$ directly from the hyperbolic functions.
This proves (2).

## The boundary on arbitrary long blocks

Write $\langle\cdot\rangle_I$ for interval means. Along any sequence
$|I|\to\infty$ on which the means of $x,e,\zeta$ converge to $a,b,c$,
respectively, the possible mass exponent $\sigma=1+b/a$ satisfies
$$
 \boxed{\quad
 c\ge F(a/2,b),\qquad
 \sigma\le \tfrac12+
 \frac{\operatorname{arcosh}(\cosh(a/2)+c\sinh(a/2))}{a} .\quad}        \tag{3}
$$
Here $a>0$ by grading. This applies to both endpoints
[$\sigma_-,\sigma_+$](ray-spectrum.md#two-rates-and-two-boundaries)
by taking subsequences. It follows from (1), Jensen and the bounded
endpoint errors. Geometric edges and constant $\zeta$ attain (3)
at every $a>0,c\ge0$ without the prices.

**A rigidity criterion.** Impose now $X_{ii}=v_i^*Yv_i=t$,
$z_i(Y_{ii}-t)=0$ at $t_*\le t\le1.2751590669$. Equality in (3)
along even one such sequence of blocks in $(-\infty,0]$ forces
the entire solution to be bare. Indeed take a weak limit of the
empirical laws on those blocks. The variables used here are continuous
on the compact orbit closure in ratios. For $R_i$ this follows from
a uniform geometric tail in column units, and for $J_i$ from the
same tail using the $1$-Lipschitz resistance recursion. The limiting
law is invariant and supported in the backward limit set. If $b>0$,
the equality case forces a constant edge ratio, impossible with
positive grounding by [the single-ratio theorem](ray-edge.md#the-result).
If $b=0$, there are no shunts in the law and
[the unmarked theorem and backward argument](ray-pure.md#from-stationary-laws-to-individual-lines)
give the assertion. In particular for any nonbare solution the gap
in the first inequality of (3) is uniformly positive over all such
backward limiting triples by compactness.

## Entropy retained after the shunt correction

Under the hypotheses of the
[grounded covariance inequality](ray-shunt-entropy.md#an-inequality-for-a-grounded-markov-covariance)
one can pay the full negative term and still retain a fixed fraction
of the trace entropy. In the order of the three parameter pairs there,
use
$$
       (\epsilon,\delta')=(.03,.005),(.06,.007),(.10,.008).
$$
Then
$$
       \mathcal P\ge\delta'\,\mathbb E[\zeta_i^2 M'_{ii}]
                     +\epsilon\alpha\omega\,\tau L(I+C).             \tag{4}
$$
In particular on an actual stationary line (2) applies to the last
term.

To prove this put $f_\infty(x)=L(1+x)-x^2/(2(1+x))$. The scalar
remainder $f$ in (1) of the covariance inequality satisfies
$$
 f'(x)=(1-1/\omega)^2(1+2/(\omega+x)) f_\infty'(x),\qquad
 f_\infty'(x)=x^2/(2(1+x)^2).
$$
Thus $f(x)\ge\epsilon f_\infty(x)$. Apply the diagonal Jensen step
to $L(1+x/\omega)$, then this bound in spectral calculus. The
correlation argument is unchanged with
$v=\alpha\omega(1-\omega^{-2}-\epsilon)/2$. It increases with
$\omega$. The [same integer test](ray-shunt-entropy.py) gives lower
bounds $5254,7736,8459$ in millionths for the three modified
margins. This proves (4). The two mixed terms of the
[full trial](ray-shunt-entropy.md#where-the-cost-occurs) remain.
