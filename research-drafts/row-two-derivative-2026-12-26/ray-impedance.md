# Eliminating the entire spine in the cut response

Jason Gray and Nick Etz · Research note with AI assistance from OpenAI Codex

The scalar response needed at the optional marks can be studied
through a nearest-neighbor system with **no edge variables**.
Its unknowns are one function and one scalar per site.
The function equation is zero on the fields of the
[extremal obstruction theorem](ray-obstruction.tex#L82-L126).
This allows an arbitrarily large positive square of that equation
in the weighted test. We show that the resulting form on triples
of consecutive sites tests precisely the response after solving
for the functions, when that solution operator exists.

## Two elimination orders

Use the [graded line](ray-rigidity.md#two-sided-profiles) and
the [linearized transmission formula](ray-scatter.md#the-formula).
Write $g_i=G_{ii}$ for the Green diagonal. All function spaces at
individual sites are $\mathcal F=L^2((0,\infty),2\,ds/\pi)$,
using **physical** frequencies. Put $n_i=\sqrt{p_i}g_i$. For
edge $e=ij$, $j=i+1$, use the matrices $\lambda,J,F,D$ of that
formula, so $J$ interchanges the two endpoints and $D$ is already
integrated. Define
$$
 E_e=\operatorname{diag}(p_i^{-1/2},p_j^{-1/2}),\qquad
 A_e=\lambda J,\quad B_e=F E_e,\quad D_e=E_e D E_e,\qquad
 M_e=(I-A_e)^{-1},\qquad D'_e=D_e+B_e^*M_e B_e .
$$
These letters are local to this note. In particular $A_e,M_e$
act by multiplication, while $B_e:\mathbb R^2\longrightarrow
\mathcal F^2$ has rank at most two. Define the self-adjoint
operator
$$
 Z_e=2M_e-I-2 M_e B_e(D'_e)^{-1} B_e^* M_e .                         \tag{1}
$$
It is the Cayley transform $(I+\mathcal S_e)(I-\mathcal S_e)^{-1}$
of the zero-flux transmission $\mathcal S_e=A_e-B_e D_e^{-1}B_e^*$,
by inversion of a rank-two perturbation. No individual positivity
of $Z_e$ is assumed.

Use the [normalized incidence variations](ray-local-correction.md#the-local-matrices)
$x_{ei}=\sqrt{p_i}(\dot w_e/w_e-\dot p_i/p_i)$ and
$y_i=(\dot z_i-z_i\dot p_i/p_i)/\sqrt{p_i}$.
For $j_i\in\mathcal F$ introduce two currents per site with
prescribed sum, taking $+$ at the outgoing edge,
$$
   d_i^\pm=\pm j_i-n_i y_i,\qquad
   (T(j,y))_e=d_e=(d_i^+,d_{i+1}^-).
$$
The unknown $j_i$ is the half-difference of the currents.
Set
$$
 \boxed{\qquad
 \mathscr Z=\tfrac12 T^* \operatorname{diag}_e(Z_e)T .
 \qquad}                                                            \tag{2}
$$

**Theorem 1.** The nearest-neighbor operator $\mathscr Z$ is
bounded and uniformly positive on the ordinary direct sum of
the site spaces $\mathcal F\oplus\mathbb R$.
With $\mathcal K$ the negative physical mass Hessian in $(x,y)$
from [the local formula](ray-local-correction.md#the-local-matrices),
$$
 \mathscr Z_{yy}-\mathscr Z_{yj}\mathscr Z_{jj}^{-1}\mathscr Z_{jy}
    =\mathcal K_{yy}-\mathcal K_{yx}\mathcal K_{xx}^{-1}\mathcal K_{xy}.
                                                                         \tag{3}
$$
In particular the response after eliminating every incidence
variation requires solving just a tridiagonal system in the
currents. No price constraints are used here.

**Proof.** The common quadratic form on $(x,j,y)$ is the sum
over edges of
$$
    x_e^\top D'_e x_e+2\langle d_e,M_e B_e x_e\rangle
                  +\tfrac12\langle d_e,(2M_e-I)d_e\rangle .          \tag{4}
$$
All coefficients are bounded uniformly. Indeed $\lambda\le\kappa<1$
from [static transmission](ray-scatter.md#the-formula).
At $s=p_i u$ the probabilities $\pi_i,\pi_{i+1}$ there are
$O((1+u^2)^{-1})$, with positive lower bounds on $[1,2]$.
Both logarithmic derivatives of half-admittances lie between
zero and two and between strict uniform interior bounds on
$[1,2]$. For the latter, the local frequency term contributes
to the derivative, and the series connection to the next neighbor
contributes to its deficit from twice the value. Both contributions
are comparable to $p_i$ on the indicated interval. Thus $D_e$
has a uniform positive lower bound, by the integrand in the
transmission formula. Explicitly its two diagonal entries
dominate the squares of the probabilities, and the absolute
off-diagonal is bounded by the product of the probabilities
times a number strictly below one on $[1,2]$. Also $\|n_i\|\asymp1$
from the Green bounds.

For given $x,j,y$ set
$$
 r_e=M_e(d_e+B_e x_e),\qquad l_e=r_e-d_e,\qquad
 \omega_e=r_e+l_e .
$$
Then $l_e=A_e r_e+B_e x_e$. Half the derivative of (4) in
$x_e$ is $D_e x_e+B_e^*r_e$, the normalized component flux.
The derivative in $d_e$ is $\omega_e$. Thus stationarity in
$j_i$ says exactly that the two values of $\omega$ there agree.
Together with the sum of the two currents this is the
[junction condition](ray-scatter.md#the-junction-at-a-singleton).
Half the derivative in $y_i$ at that point is
$-\langle n_i,\omega_i\rangle=-\sqrt{p_i}\,\dot b_i$.
The $jj$ block is uniformly positive since $2M_e-I$ is,
so this stationary point in $j$ is the unique minimum.

For finite lists $x,y$ the electrical states from the transmission
formula are indeed this solution. The equation for all inputs
$r$ is the junction swap of $A r+B x$ minus the two copies of
$n_i y_i$. The linear part has norm at most $\kappa$ on the
ordinary direct sum, and also at each frequency on bounded
sequences. The physical rates are bounded for these finite lists,
with a possible constant rate on a half-line. The half-network
energy bound $L\asymp P$ on functions with the endpoint value
fixed, or the voltage derivative formulas, bound $r$ pointwise
uniformly over the sites. More explicitly the energy of the
minimizing voltage controls $\sum_k p_k V_k^2$ on the left
component by the grounded path inequality. On the right it
suffices to use $|V_k|\le1$ and $\sum_{k\ge i}p_k\lesssim p_i$.
Multiplication by $g_i$ absorbs these bounds and the frequency
term. The two Neumann solutions therefore agree. This identifies
the reduced form with $\mathcal K$ on finite lists by its two
outputs, hence everywhere by continuity. By the unweighted
gap for $\mathcal K$ and the $jj$ gap, (4) summed over the line
is uniformly positive by triangular completion of the square.
Eliminating $x$ first instead gives (1)–(2). This proves both
assertions, since minimizing in $(x,j)$ has the same value in
either order. $\square$

## The two growth rates and a test on triples

Use $R_i=\sum_{k<i}w_k^{-1}\asymp1/p_i$. For $\delta=1,-1$
let
$$
 \Lambda_i=R_i^{\delta/2},\quad
 \mathscr Z_\delta=\Lambda\mathscr Z\Lambda^{-1},\qquad
 P_j(j,y)=j,\quad P_y(j,y)=y .
$$
The conjugation is in blocks, giving a bounded operator.
The two signs give adjoints. Define
$$
  \mathcal Q_{\delta,c}(u)
    =\operatorname{Re}\langle u,\mathscr Z_\delta u\rangle
                  +c\|P_j\mathscr Z_\delta u\|^2 .                    \tag{5}
$$
In real spaces the real part is redundant. Each summand indexed
by site $i$ uses only $i-1,i,i+1$, regardless of the size of $c$.

**Theorem 2.** A uniform positive lower bound by $\epsilon\|u\|^2$
in (5) for some $c\ge0$ excludes the corresponding field of
[the singularity theorem](ray-obstruction.tex#L82-L126) on this line.
Here $\delta=1$ tests bounded ratios and $\delta=-1$ tests bounded
absolute variations. It suffices to get the bound for one sign on
one member of each candidate minimal family. No entry into a
neighborhood of the geometric profile is required in this test.

More precisely, if $J_\delta=(\mathscr Z_\delta)_{jj}$ is
boundedly invertible then such a $c$ exists **if and only if**
the symmetric part of
$$
  S_\delta=(\mathscr Z_\delta)_{yy}
      -(\mathscr Z_\delta)_{yj}J_\delta^{-1}(\mathscr Z_\delta)_{jy}  \tag{6}
$$
is uniformly positive. In this case (5) works for **both** signs,
possibly with different constants. Conversely, if (5) holds for
both signs then $J_\delta$ is boundedly invertible. The test has
no free operator-valued correction. Its scalar parameter can
always be increased.

**Proof.** For a field put $d=r-l$ and
$j_i=(d_i^+-d_i^-)/2$ in the electrical formulas. The two fields
have zero flux and the junction sign by the
[transmission argument](ray-scatter.md#the-two-null-fields).
Thus $x_e$ is exactly the minimizing edge value in (4) and,
in entries at every site,
$$
 P_j\mathscr Z(j,y)=0,\qquad
 (P_y\mathscr Z(j,y))_i=-\sqrt{p_i}\,\dot b_i,\qquad
                  (\dot z_i-z_i\dot p_i/p_i)\dot b_i\ge0 .           \tag{7}
$$
The weighted list $u=\Lambda(j,y)$ has at most polynomial growth
in site norm. Indeed rescale the half-network estimates in
[the line limit](ray-scatter.md#passage-to-the-whole-line) by
$p_i$. The relative rates after subtracting the one at $i$
grow at most linearly with distance, with uniform coefficients.
For bounded absolute variations the resulting estimate for
$r_i$ at $s=p_i v$ is $O(p_i^{-1}(1+|\log v|)/(1+v^2))$.
For the relative case omit $p_i^{-1}$ in this bound. The factor
$\sqrt{p_i}$ from the function norm and then $\Lambda_i$ give
bounded norms in either case. The same holds for $l$ by the
edge equation and for $y$ by its definition.

Now weight $u$ again by $\chi_i=\exp(-\alpha|i|)$.
The error from commuting $\chi$ through $\mathscr Z_\delta$
is at most $C\alpha\|\chi u\|$, since the operator is
nearest-neighbor. By (7) the first term of (5) on $\chi u$
is at most $C\alpha\|\chi u\|^2$, and the positive square is
at most $c C^2\alpha^2\|\chi u\|^2$. Take $\alpha$ sufficiently
small to conclude $u=0$. Then $x=0$ by (4), leaving only common
scaling, which gives the zero ratio field and cannot be a nonzero
bounded absolute variation.

For the minimal-family statement, translate the inequality along
one dense orbit, rescaling physical frequencies by the unitary
change of mass units. For finitely supported tests in a fixed
frame, local convergence of the profiles gives convergence of
(5). Indeed the multiplication parts converge strongly by the
uniform transmission bound and pointwise convergence at positive
frequency. The finite-rank factors converge in norm by the same
Green and probability bounds as in (4). $R_i$ is continuous by
the uniform tail bound. Thus the inequality extends to the whole
family by density.

Finally, assuming invertibility of $J_\delta$, write
$$
 u=(j_*(y),y)+(v,0),\qquad
 j_*(y)=-J_\delta^{-1}(\mathscr Z_\delta)_{jy}y .
$$
At $v=0$ the square in (5) vanishes and the first term is
$\operatorname{Re}\langle y,S_\delta y\rangle$. Conversely a
positive gap there absorbs the mixed term at the cost of a
fixed multiple of $\|v\|^2$, and the square gives $c\|J_\delta v\|^2$.
This proves the equivalence. Use $S_{-\delta}=S_\delta^*$ to
reverse the weight. If (5) holds for both signs, use $u=(v,0)$
to bound $J_\delta$ and its adjoint below, giving invertibility.
$\square$

## What remains to be signed

Removing the rank-two term in (1) leaves a uniformly strict
inequality on current lists with $y=0$, even without the square
in (5). In fact the block in (4) contributed by an edge then
has diagonal $(1+\lambda^2)/(2(1-\lambda^2))$ and off-diagonal
$-\lambda/(1-\lambda^2)$ in current coordinates. This is
[the tilted Markov bound](ray-local-correction.md#a-tridiagonal-inequality-for-the-corrected-sign)
since $\lambda\le R_i/R_{i+1}\le\kappa<1$. On a finite window
the only remaining terms in (5), relative to this positive
current block with its own square and an identity on the scalar
coordinates, are of finite rank bounded by a constant times
the number of sites. Indeed each edge contributes at most two
function directions in (1), there is a single scalar per site,
and expansion of the square preserves a linear bound on rank.
For a supported input keep both neighboring sites in its output
before squaring.

This reduces the infinite-dimensional part on each window to
inversion of a uniformly positive multiplication operator in
frequency followed by ordinary matrix operations. The uniform
bound in (5) for the full response of arbitrary candidate
families is still open. The unweighted gap in Theorem 1 alone
does not show it at either of the two growth rates.
