# Choosing the reference mass from the past

Jason Gray and Nick Etz · Research note with AI assistance from OpenAI Codex

The affine pressure comparison has a unique best scale. It can
be chosen using just the varying part of the incoming conductance.
Even after maximizing separately at every cut over all possible
next column masses allowed by the adjacent bounds, the excess
dissipates. At an active singleton there is a second scalar
elimination. At the critical price the two together measure the
entire future by the past modulo a constant, with no hypothesis
that either side has entered a neighborhood of the bare line.

## Centering a tangent

Assume the [translated prices and bounds](ray-edge.md#the-result)
at $t_*\le t\le1.2751590669$. Use physical units and $d\mu=2\,ds/\pi$.
Let $q=q_t$, $d=2q/(1+q)$. Write $J=J_i$ for the input **before** the shunt, $L,h$ for the
unit bare left input and full Green diagonal at price $t$, and
$L_a(s)=aL(s/a)$, $h_a(s)=h(s/a)/a$. Put
$$
 b=\int h\,d\mu,\quad g=t-b,\quad m=\int sL'h\,d\mu,\qquad
 B_a(J)=\int h_a J\,d\mu-ma .
$$
This is the [affine tangent](ray-pressure.md#the-exact-decomposition).
It differs from the pressure of the fixed bare trial at input $J$
by $\int D(h_a(J-L_a))\,d\mu$, with $D(x)=x-\log(1+x)$.

**Proposition 1.** There is a unique maximizer $\hat a>0$ of
$B_a(J)$. It is comparable to $p_i$ and unchanged by adding
a constant to $J$. For $v(s)=-1-sh'(s)/h(s)$ it is characterized by
$$
 \int v(s/\hat a)h_{\hat a}(s)(J(s)-L_{\hat a}(s))\,d\mu=0 .          \tag{1}
$$
For a closed interval of positive masses, project $\hat a$ onto
that interval to get the maximizer there.

To see this, use the spectral representations
$$
 J(s)=J(0)+\int\frac{s^2}{s^2+x^2}\,d\nu(x),\qquad
 h(s)=\int\frac{d\rho(y)}{s^2+y^2}.
$$
Here $\rho$ is a probability, $\int d\rho/y=b$, $\int y\,d\rho=t$.
For $w=w_{i-1}$, $p_-=p_{i-1}$ we have
$$
 \int d\nu=w-J(0),\qquad \int x^2\,d\nu=w^2p_-,\qquad
 \int x^{-2}\,d\nu\le\sum_{k<i}1/p_k .
$$
Indeed $w-J$ is $w^2p_-$ times the endpoint resolvent of the
grounded past, and the last estimate follows by testing at
[zero frequency](ray-rigidity.md#entries-seen-from-the-far-right).
The statements for $\rho$ are the Green formulas for the two prices
at the bare column. All spectral variables are positive, using the
form lower bounds there and the finiteness of $h(0)$.

Integrating the product gives
$$
 B_a(J)=b J(0)-ma+\iint\frac{a}{x+ay}\,d\rho(y)d\nu(x).
$$
Consequently $B$ is strictly concave and the exact remainder is
$$
 B_c(J)+(a-c)B'_c(J)-B_a(J)
  =(a-c)^2\iint\frac{xy}{(x+cy)^2(x+ay)}\,d\rho(y)d\nu(x).            \tag{2}
$$
For the bare input $B'_1(L)=0$ by definition. In particular
$m>0$ and, using $x/(x+y)^2\le1/(4y)$ and the bare incoming
dynamic mass $d=2q/(1+q)$, we have $m\le bd/4<.279$.
On the other hand the [adjacent estimates](ray-shares.md#static-input)
give $w-J(0)>w/1.642$ and $w/p_->1/2.22$. Thus
$$
 B'_{0+}(J)+m=\int x^{-1}\,d\nu
 \ \ge\ \frac{(w-J(0))^{3/2}}{w\sqrt{p_-}}>.318 .
$$
Since $B'_\infty=-m$, the maximizer is interior.
Differentiation at $a$ using $a\partial_a h_a=v(s/a)h_a$
and $B'_a(L_a)=0$ with the input frozen gives (1).

All comparison constants below are uniform in the price range.
The upper bound on $\hat a/p_i$ follows from
$B'_a+m\le b w/(4a)$. For the lower bound use
$B'_0-B'_a\le 2at\int x^{-2}d\nu$ and the
[uniform mass decay](ray-gain.md#from-1-to-2).
Also, when $a,c\asymp p_i$, the double integral in (2) is
comparable to $1/p_i$. In units $p_i=1$ a fixed compact subinterval
of $(0,\infty)$ carries uniformly positive $\nu$-mass by the
three moments. The same holds for $\rho$ by its two moments.
The upper bound follows from $xy/(x+cy)^2\le1/(4c)$ and
$\int x^{-1}d\nu\lesssim1$.

## Dissipation with moving scales

For definiteness choose $a_i$ by maximizing the tangent on
$$
 \mathcal I_i=[p_{i-1}/3.82,3.82p_{i-1}]
                   \cap[w_{i-1}/2,2.22w_{i-1}] .
$$
Both endpoints use only past masses. Given the entering edge,
one can also recover $p_-$ from the coefficient of $s^{-2}$
in $J_i$ modulo a constant. The interval contains
$p_i$ by the [adjacent bounds](ray-shares.md#from-entries-to-masses).
No clipping occurs near the bare data. Write $V_i$ for the
[actual conditional pressure](ray-response.md#a-scalar-test-for-any-stationary-law)
with all charges included. Set
$$
 A_i=J_i+z_i,\quad W_i=B_{a_i}(J_i)-V_i-g z_i,\qquad
 H_i=\int h_{a_i}^2(A_i-L_{a_i})^2\,d\mu .
$$

**Theorem 2.** With $j=i+1$, we have
$$
 \boxed{\quad
 H_i\asymp W_i\asymp W_i-W_j-g z_j
 \asymp \int h_{p_i}^2(A_i-L_{p_i})^2\,d\mu+
                       \frac{(p_i-a_i)^2}{p_i}.\quad}               \tag{3}
$$
In particular
$$
 W_i-W_j-g z_j\ \gtrsim\
       \frac{(a_j-q p_i)^2+(w_i-dp_i)^2}{p_i}.                        \tag{4}
$$
The same conclusions hold for any smaller closed intervals
containing $p_i$. The restriction in this assertion is on
comparison scales, with no further restriction on a solution.

**Proof.** The excess $W_i$ is the physical excess of
[the gain estimate](ray-gain.md) with the tangent gain
$B_{a_i}(J_i)-B_{p_i}(J_i)$ added. This gain is at least
a constant times $(p_i-a_i)^2/p_i$ by (2) and the variational
inequality at the constrained maximum. In the difference
$W_i-W_j-g z_j$ first use the tangent at $p_i$ for the current
site and at $a_j$ for the next. This is precisely the scalar
one-step expression in [the pressure bound](ray-state.md#reduction-to-a-scalar-integral)
with $r=a_j/p_i$, $u=w_i/p_i$ and the current shunt charge
removed. In fact the next input $J_j=w_i-w_i^2/(A_i+w_i+s^2/p_i)$
is independent of the next column mass. Both that bound and
[the lower gain proof](ray-gain.md#lower-bound-in-1) hold for
every such $r$ in $[1/3.82,3.82]$. They use only the current
input and its bounds. They give (4) and the lower estimate by
$1/800$ times the integral on the right of (3). Now add back
the tangent gain. The difference is at most $W_i$ by nonnegativity
at $j$ and $g\ge0$.

The bare trial at scale $a_i$ retaining $z_i$ gives
$$
 W_i\le\int D\big(h_{a_i}(A_i-L_{a_i})\big)\,d\mu\lesssim H_i.
$$
Indeed $1+h_{a_i}(A_i-L_{a_i})$ is uniformly bounded above and
away from zero by $J_i(0)\gtrsim p_i$, $A_i\lesssim p_i$ and
$a_i\asymp p_i$. Finally $H_i$ is bounded by a constant times
the far right of (3), since $h_{a_i}\asymp h_{p_i}$,
$|\partial_a L_a|\le L_a/a\lesssim1$ by the mixture, and
$\int h_{a_i}^2\,d\mu\lesssim1/p_i$. This closes the comparisons.

In particular $H_i$ controls the [entire weighted future](ray-gain.md#a-two-sided-estimate-for-a-whole-tail),
including the normalized errors in both admittances. Equations
(3) and (4) dissipate in physical units. They still allow a loss
from dividing by a smaller mass at the next column.

## Removing a constant at an active singleton

Suppose $z_i>0$. For this paragraph put $a=a_i$, $J=J_i$ and
$$
 N(c)=\int D\big(h_a(J+c-L_a)\big)\,d\mu,\qquad c>-J(0).
$$
Then
$$
 \boxed{\qquad W_i+g z_i\ \le\ \min_{c>-J(0)} [N(c)+g c].\qquad}     \tag{5}
$$
Even **negative** $c$ are allowed. In the finite trace tangent
comparison replace the future by the bare one, with diagonal
increment $c$ at $i$. At zero frequency the incoming Schur
complement plus $c$ is positive, since the grounded past
conductance is at least $J(0)$. The new matrix is therefore
positive definite. The old price at that diagonal is $t$ in the
limit, so the linear charge still cancels. The proof of
[conditional optimality](ray-response.md#a-scalar-test-for-any-stationary-law)
applies verbatim to the trial with zero shunt. The further
change by $c$ adds just the rank-one log determinant and $-tc$,
with passage to the limit by $J(0)+c>0$ and the $O(s^{-2})$
Green tail. This gives (5). Strict convexity gives a unique
minimum where
$$
 \int\frac{d\mu}{h_a^{-1}+J+c-L_a}=t .
$$
The left side tends to zero as $c\to\infty$ and diverges at
the lower endpoint. Indeed $J(s)-J(0)=O(s^2)$ and the bare
right input is $O(s)$ there.

At $t=t_*$ this gives the exact order
$$
 W_i\asymp \inf_{c\in\mathbb R}\int h_a^2(J+c-L_a)^2\,d\mu .           \tag{6}
$$
One inequality uses $c=z_i$ in the squared distance and (3).
For the other, normalize $p_i=1$. If the distance tends to zero,
the least-squares constants are bounded since $J,L_a$ are bounded
and $\int h_a^2$ is bounded below. Necessarily
$J(0)+c-L_a(0)\to0$ for those constants, by the uniform derivative
[envelope](ray-slope.md#the-envelope) and the positive lower bound
on $h_a$ near zero. Thus for sufficiently small distance those
$c$ have $J(0)+c$ uniformly positive. As in (3), $N(c)$ is then
bounded by a constant times the squared distance. Use (5) and
$g=0$. Away from zero use boundedness of $W_i$.

This second elimination needs the singleton equality. At an
absent mark the constant cannot in general be removed this way.
