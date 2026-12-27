# Fitting a bare past to an arbitrary future

Jason Gray and Nick Etz · Research note with AI assistance from OpenAI Codex

Fix the future, vary the scale of the bare past and allow a signed
change of the diagonal at the join. **There is a unique optimal
pair, found from two scalar moments of one Green diagonal.** This
works even at a missing singleton. The resulting nonnegative
deficit measures the full future change of the mass ratios, with
no price or entrance hypotheses on that future.

For a solution of the prices this gives a second, separately
positive part of the [two-square comparison](ray-response.md#transport-of-a-signed-comparison)
and an exact stationary formula after optimizing the two parameters.
The formula retains the change in reference scale.

## The trial and its minimum

Fix $t_*\le t\le1.2751590669$, using $q=q_t$, $d=2q/(1+q)$,
$d\mu=2\,ds/\pi$ and writing $\int$ with this measure. Let $L,h$
be the incoming conductance and full Green diagonal of the unit bare
site. Put
$$
 L_a(s)=a L(s/a),\qquad h_a(s)=h(s/a)/a,\qquad
 b=\int h,\quad g=t-b,\quad V^0=\int (L-s L')h .
$$
Thus $aV^0$ is the bare [tail pressure](ray-response.md#a-scalar-test-for-any-stationary-law)
at scale $a$, with penalty $t$ on each mass. Fix a future from
column $i$ onward with the [comparison and decay bounds](ray-rigidity.md#two-sided-profiles).
Write $p=p_i$ and $B_i$ for the incoming conductance from the right,
omitting the shunt at $i$. In this section no past and no value of
$z_i$ are needed.

Use the bare past of scale $a$ at $i$, including its entering edge.
Use the fixed future with shunt **$c$ in place of** $z_i$. Denote
the resulting pressure from $i$ onward by $V_i(a,c)$, using input
$L_a$ in formula (8) of the pressure lemma. Set
$$
 S_{a,c}=L_a+c+s^2/p+B_i,\qquad H_{a,c}=1/S_{a,c},
 \qquad a>0,\quad a L(0)+c+B_i(0)>0.
$$
The domain is exactly positive static conductance at the join.
For signed $c$ add $\int\log(S_{a,c}/S_{a,0})-tc$ to $V_i(a,0)$.
Define
$$
 \mathcal R_i(a,c)=a V^0-V_i(a,c)-g\left(c+\sum_{k>i}z_k\right).
                                                                    \tag{1}
$$
The last subtraction uses the **bare** singleton price $b$ at
every site. It does not matter which marks are available.

**Theorem 1.** The function in (1) is nonnegative and strictly
convex jointly in $a,c$. It has a unique minimum at the solution
$(a_i,c_i)$ of
$$
 \boxed{\quad
 \int H_{a,c}=b,\qquad
 \int [L(s/a)-(s/a)L'(s/a)] H_{a,c}(s)\,d\mu(s)=V^0 .
 \quad}                                                             \tag{2}
$$
One has $a_i\asymp p$, $|c_i|\lesssim p$ and
$S_{a_i,c_i}(0)\asymp p$. Writing
$\mathcal R_i^\circ=\mathcal R_i(a_i,c_i)$, we have
$$
 \boxed{\quad \mathcal R_i^\circ\asymp
 \sum_{k\ge i}\frac{(p_{k+1}-q p_k)^2+(w_k-dp_k)^2}{p_k}
       +\sum_{k>i}\frac{z_k^2}{p_k} .\quad}                          \tag{3}
$$
For any $a\asymp p$, $|c|\lesssim p$ and $S_{a,c}(0)\asymp p$,
$$
 \mathcal R_i(a,c)-\mathcal R_i^\circ
        \asymp \big[(a-a_i)^2+(c-c_i)^2\big]/p .                      \tag{4}
$$
Constants may depend on the comparison and decay bounds, including
the stated bounds on the pair in (4).

### Convexity and the two moments

The trace tangent inequality at the bare line gives (1) with
nonnegative sign. On principal intervals retain the bare past,
use the new future and subtract the tangent at the bare list.
Elimination cancels every past pivot. The pressure difference
converges by [conditional optimality](ray-response.md#a-scalar-test-for-any-stationary-law)
for $c=0$. The remaining signed change is the rank-one formula
above. The principal static inputs approach the infinite ones from
above, so the stated domain yields positive matrices. The log
correction is bounded at zero and $O(s^{-2})$ at infinity. The
linear prices converge by summable domination, giving exactly
(1) as the limit of finite one-sided trace deficits.

At fixed future the dependence of the pressure on $a,c$ is through
the log determinant and $-tc$. Hence (2) is the corrected
stationarity equation. With $H=H_{a,c}$ held at the evaluation
point the Hessian of (1) is
$$
 \int H^2(\delta c+\partial_a L_a\,\delta a)^2
       -(\delta a)^2\int H\partial_{aa} L_a .                       \tag{5}
$$
The second term has a strict sign for $\delta a\ne0$, although
the pointwise second derivative can change sign. Indeed use the
[positive mixtures](ray-centered.md#centering-a-tangent)
$$
 L(s)=L(0)+\int\frac{s^2}{s^2+x^2}\,d\nu(x),\qquad
 H(s)=\int\frac{d\rho(y)}{s^2+y^2}.
$$
The spectral representation for $H$ uses the positive joined
matrix, and holds also for a negative shunt in the stated domain.
For a variable $u>0$,
$$
 \int H L_u=uL(0)\int H+\iint\frac{u}{ux+y}\,d\nu(x)d\rho(y).
$$
Thus $-\int H\partial_{aa} L_a$ is the integral of
$2xy/(ax+y)^3$. The mass of $\nu$ is $d>0$ and that of $\rho$
is $p$. All differentiations on compact subsets of the open domain
are justified by the mixtures and domination by a constant times
$(1+s^2)^{-1}$ for the differentiated integrands in (5).

For fixed $a$ the first equation in (2) has a unique solution $c(a)$.
Indeed $S_{a,c}(s)-S_{a,c}(0)$ is between $s^2/p$ and
$s^2/p+C s$ by the [slope estimate](ray-slope.md#the-envelope)
on both inputs. Thus $\int H$ decreases from infinity to zero
and the equation gives $S_{a,c(a)}(0)\asymp p$ independently of $a$.
The minimized function of $a$ has positive second derivative by
(5). Its derivative tends at the two ends to
$$
                 V^0-b L(\infty)<0,\qquad V^0-b L(0)>0.
$$
For these limits use $\partial_a L_a=L(s/a)-(s/a)L'(s/a)$ and the
uniform bounds just obtained. The strict inequalities follow by
differentiating the mixture integral with $H=h$ frozen at $u=1$.
The additional term above $bL(0)$ is the integral of
$y/(x+y)^2$, strictly between zero and $b\int d\nu$. This proves
existence and uniqueness. The limits are uniform in units $p=1$
by domination and compactness of the bare parameters, giving the
asserted bounds on the minimizing pair.

On any range as in (4), $H\asymp p/(p^2+s^2)$. In units $p=1$
the measure $\rho$ has bounded second and inverse second moments
by the expansion at infinity and the static value. Thus a compact
subinterval of $(0,\infty)$ carries uniformly positive mass.
The same holds for the bare $\nu$. Formula (5) therefore controls
$(\delta a)^2$ and then $(\delta c)^2$ since $\partial_a L_a$
is bounded. Its upper bound follows also from
$2xy/(ax+y)^3\lesssim1/y$ in these units. Integrate along the
segment to the optimum and restore scale to obtain (4).

### What the minimum measures

The joined precision matrix at the optimum is uniformly comparable
to the joined diagonal mass matrix. To check the lower bound, start
with $c=0$ and use the [path form comparison](ray-rigidity.md#two-sided-profiles).
The best possible constant for control of the squared value at $i$
by that form is $1/S_{a,0}(0)$ by static elimination. For $c<0$
the new form therefore dominates the old one times
$S_{a,c}(0)/S_{a,0}(0)$, bounded below at the optimum. The upper
bound is immediate. Apply the [signed splice estimate](ray-three-bands.md#splicing-into-a-bare-past)
to the trace deficit (1). This proves the lower bound in (3),
even with $[(p-a_i)^2+c_i^2]/p$ added on its right. For the upper
bound choose $(p,0)$ and use the upper estimate there. Equivalently,
the usual two-sided trace estimate bounds the finite deficit limit
by the squared mass distance using denominators $p_k+p_k^0$, and
the square-root recursion in the splice estimate bounds this
distance by the right side of (3). $\square$

## The second pressure on a price line

Now assume the [whole-line prices](ray-edge.md#the-result) and
write $J_i$ for the physical input from the left, excluding
$z_i$, $A_i=J_i+z_i$, $G_i=(A_i+s^2/p_i+B_i)^{-1}$,
$b_i=\int G_i$, and $V_i$ for the actual pressure from $i$.
In particular $(b_i-t)z_i=0$. Define two oriented excesses
$$
 \begin{aligned}
 U_i(a)&=aV^0-V_i+\int h_a(J_i-L_a),\\
 K_i(a)&=V_i-aV^0+\int G_i(L_a-J_i).
 \end{aligned}                                                       \tag{6}
$$
The first is the [past tangent](ray-centered.md#centering-a-tangent)
minus actual pressure. The sum is the signed pairing
$\int(J_i-L_a)(h_a-G_i)$. The dependence of each on $a$ is
strictly concave, for $K_i$ by the frozen mixture calculation
above. Neither excess is asserted positive at every scale.

**Theorem 2.** Use $j=i+1$, $p=p_i$, $w=w_i$,
$$
 F=A_i+s^2/p+w,\qquad F_0=L_p+s^2/p+dp,\qquad
 \nu=w/F,\qquad \nu_0=dp/F_0,\qquad D(x)=x-\log(1+x).
$$
With all quantities in the same physical units one has
$$
 \begin{aligned}
 U_i(p)-U_j(qp)&=g z_i+
   \int [D(F/F_0-1)+F h_{qp}(\nu-\nu_0)^2],\\
 \Gamma_i:=K_i(p)-K_j(qp)&=
   \int [D(F_0/F-1)+F_0 G_j(\nu-\nu_0)^2].
 \end{aligned}                                                       \tag{7}
$$
Each integral is comparable to
$$
        (w-dp)^2/p+\int h_p^2(A_i-L_p)^2 .                           \tag{8}
$$
For every pair in the domain of (1),
$$
 \boxed{\quad K_i(a)+g\sum_{k>i}z_k+\mathcal R_i(a,c)
       =\int D\big(G_i(L_a+c-A_i)\big)+(b-b_i)c.\quad}                \tag{9}
$$
In particular at any cut on a nonbare solution the term
$\mathcal R_i(a,c)$ is strictly positive, even at its joint minimum.

**Proof.** Compare the one-step pressure differences in (6).
Use $G_i=1/F+\nu^2G_j$ and its bare counterpart, and
$J_j=w-w^2/F$. The integral edge equations at the actual and
bare networks are $\int(G_i+G_j-2\nu G_j)=t$ and the analogous
equation with $h_p,h_{qp},\nu_0$. For example in the first
difference the remaining edge expression has coefficient $h_{qp}$
and equals
$$
 \nu_0^2(F-F_0)-2\nu_0(w-dp)+w^2/F-(dp)^2/F_0
                    =F(\nu-\nu_0)^2 .
$$
The pivot ratio and log give $D(F/F_0-1)$. Reversing the two
networks gives the second equation, with zero charge from
$z_i(b_i-t)$. The sum recovers the [signed identity](ray-response.md#transport-of-a-signed-comparison).
The pivot ratios are bounded above and away from zero,
$G_j\asymp h_{qp}\asymp 1/F\asymp h_p$ and
$\int h_p^2\asymp 1/p$. This proves the comparisons by using
$w-dp=F(\nu-\nu_0)+\nu_0(F-F_0)$ and
$A_i-L_p=F-F_0-(w-dp)$.

For (9), changing the input and the shunt in the actual future
adds $\int\log(1+G_i(L_a+c-A_i))-t(c-z_i)$ to $V_i$. Substitute
in (1) and use complementarity. If the right side of (3) vanishes,
the original line has a bare future from $i$ onward except possibly
at the joining shunt. The [analytic recovery at a join](ray-projective.md#equality-determines-the-whole-line)
then gives $A_i=L_{p_i}$ and recovers the entire line. $\square$

### A quantitative exchange of tails

In the [exchange inequality (9)](ray-projective.md#a-two-parameter-inequality-by-exchanging-tails),
the difference between the left and right sides is at least
$\mathcal R_i(a,-\delta)$, taking $a=\lambda$ in units $p_i=1$.
Indeed this is exactly the deficit on the bare window in that
proof. The deficit on the other window is nonnegative. Thus the
gap controls the full sum in (3) uniformly over **all** admissible
exchange parameters. When $a\asymp p_i$, $|\delta|\lesssim p_i$
and $S_{a,-\delta}(0)\asymp p_i$, it controls in addition
$[(p_i-a)^2+\delta^2]/p_i$ by (4) and the strengthened lower
bound in the proof of (3). This improves the equality statement
to an estimate in the original masses.

### A stationary test with the scale change explicit

Let $R_i=\sum_{k<i}1/w_k$. Write
$$
 M_i(a)=\int G_i L_a-a V^0,\qquad
 N_i(a,c)=\int D\big(G_i(L_a+c-A_i)\big)+(b-b_i)c.
$$
For any stationary choice up to scale of the trial pair, with
the bounds in (4), equation (7) gives
$$
 \begin{aligned}
 \mathbb E\left[
 R_i\Gamma_i+\frac{\mathcal R_i(a,c)+g\sum_{k>i}z_k}{w_{i-1}}\right]
 &=\mathbb E\left[
 \frac{N_i(a,c)}{w_{i-1}}
 +R_i\{M_i(p_i)-M_i(a)\}\right.\\
 &\hspace{26mm}\left.{}-R_{i-1}\{M_i(qp_{i-1})-M_i(a)\}\right].
 \end{aligned}                                                       \tag{10}
$$
Indeed shift the second $K$ term back once, subtract $K_i(a)$
in both terms and use (9). The right side is minimized exactly
by (2) by the pointwise identity (9). The left side there controls
the stationary mean of the squared changes of all three mass
ratios by (3) and adjacent comparability. Equation (10) uses
no derivative of an actual input. It leaves the problem of
bounding the right side in terms of the two positive costs.
