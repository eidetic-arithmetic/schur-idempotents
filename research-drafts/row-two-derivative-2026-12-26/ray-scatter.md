# A rank-two formula for linearized transmission across a cut

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use a two-sided incidence profile with the
[comparison and decay bounds](ray-rigidity.md#two-sided-profiles).
No price equations are needed for the transmission formula. As usual
$P=\operatorname{diag}p$, $L=\sum_e w_e v_e v_e^\top+\operatorname{diag}z$,
$G=(L+s^2P^{-1})^{-1}$ and $\int$ means integration over positive
frequencies against $2\,ds/\pi$. Put
$$
 b_i=\int G_{ii},\qquad a_e=\int v_e^\top G v_e,\qquad
 c_i=(P^{-1/2}(P^{1/2}LP^{1/2})^{1/2}P^{-1/2})_{ii}.
$$

Fix one edge $e=ij$, $j=i+1$, and write $w=w_e$. Delete it and let
$u_i,u_j$ be the admittances seen at the two endpoints, each including
its local $s^2/p$ and singleton $z$. Write
$$
 a_i^*=\frac{w}{w+u_i},\quad
 m_i=\frac{s u_i'}{u_i},\quad
 \lambda=a_i^* a_j^*,\qquad
 \pi_i=\frac{w/u_i}{1+w/u_i+w/u_j}
      =\frac{a_i^*(1-a_j^*)}{1-\lambda}.
$$
Use the same conventions interchanging $i,j$. In particular
$$
 G_{ii}=\frac{1}{u_i+S(w,u_j)}
       =\frac{a_i^*}{w(1-\lambda)},\qquad
 S(w,u)=\frac{wu}{w+u},\qquad u_iG_{ii}=1-\pi_i .
$$
One has $0\le m_i,m_j\le2$ by the series and parallel rules or the
Dirichlet principle. Also $\lambda\le\lambda_0<1$ uniformly. Indeed
$u_i(0)\gtrsim p_i$ by the left path to ground.

Allow either of the following kinds of variations
$(\delta p,\delta w,\delta z)$ on the whole line.

* The absolute variations are bounded.
* The relative variations are at most linear, meaning the three
  variations at $k$ divided by $p_k$ are $O(1+|k|)$.

Derivatives are the linear responses, equivalently limits of derivatives
on principal intervals. Define
$$
 x_i=\delta p_i/p_i,\quad
 f_i=\delta w/w-x_i,\qquad
 r_i=-G_{ii}\big[\delta u_i-x_i(u_i-s u_i')\big],\qquad
 l_i=-G_{ii}\big[\delta S(w,u_j)-x_i(S(w,u_j)-s\partial_s S(w,u_j))\big].
$$
The letters $r,l$ distinguish input and output at the current edge.
In particular
$$
 \omega_i=r_i+l_i=\delta\log G_{ii}-x_i(-1-s\partial_s\log G_{ii}),
 \qquad \int G_{ii}\omega_i=\delta b_i.                             \tag{1}
$$
The endpoint on the right has the analogous definitions.

## The formula

Use the two by two matrix $J$ swapping the coordinates, and let $F$
send $f=(f_i,f_j)$ to the two functions obtained by multiplication by
$$
 F(s)_{ii}=-\pi_i(1-a_j^* m_j),\qquad
 F(s)_{ij}=\pi_i a_j^*(1-m_j).
$$
The adjoint is $F^*r=\int F(s)^\top r(s)$. Define $D=\int D(s)$ by
$$
 D(s)_{ii}=\pi_i^2+\pi_i\pi_j m_j(2-m_i),\qquad
 D(s)_{ij}=\pi_i\pi_j(1-m_i)(1-m_j).
$$

Entries in the second row of each matrix are obtained by interchanging
$i$ and $j$ in the first row, including the column labels.

For the flux, index the masses by $\alpha$, write $M_\alpha$ for
$p_k,w_k$ or $z_k$ and let $H_{\alpha\beta}$ be the derivative of the
corresponding price $c_k,a_k$ or $b_k$ with respect to $M_\beta$.
For $I$ the left or right component after deleting $e$, including all
its internal masses, put
$$
 {\cal F}_I=\sum_{\alpha\in I,\ \beta\notin I}
      H_{\alpha\beta}(M_\alpha\delta M_\beta-M_\beta\delta M_\alpha).
 \tag{2}
$$
The deleted edge mass belongs to neither component. Write
$\mathcal F=(\mathcal F_{\rm left},\mathcal F_{\rm right})$.

**Theorem.** At every edge,
$$
                 l=\lambda J r+F f,\qquad
                 {\cal F}=D f+F^*r .                                \tag{3}
$$
Here $D(s)$ is positive semidefinite at each frequency and $D$ is
positive definite. In particular at zero flux,
$$
                 l=\mathcal S r,\qquad
                 \mathcal S=\lambda J-FD^{-1}F^* .                 \tag{4}
$$
It suffices for zero flux that one of the two components have zero
flux and $\delta a_e=0$, since their sum is $-w\delta a_e$.

**Proof of the first formula.** By differentiating the series rule,
$$
 \delta S-x_i(S-s\partial_s S)
 = w(1-a_j^*)^2 f_i
   +(a_j^*)^2\big[-r_j/G_{jj}+(f_i-f_j)(u_j-s u_j')\big].
$$
Multiplication by $-G_{ii}$ gives the first part of (3). Equation (1)
uses $\int (G_{ii}+s G_{ii}')=0$.

### The cut Hessian

First work on a grounded principal interval. The prices are the gradient
of $2\operatorname{Tr}(P^{1/2}LP^{1/2})^{1/2}$. By the determinant
lemma this function is the sum of its values on the two disconnected
pieces and
$$
                  B=\int \log(1+w/u_i+w/u_j).
$$
Indeed at a scalar eigenvalue $d>0$ the formula for the trace uses
$\int\log(1+d/s^2)=2\sqrt d$. Let $\partial_i$ denote differentiation
with respect to the log scale multiplying all masses on the left
component, and $\partial_j$ the corresponding right operation.
Let $\delta_i$ be the variation restricted to the left component.
In these coordinates
$$
 \mathcal F_{\rm left}=\delta(\partial_i B)-\delta_i B.
 \tag{5}
$$
The isolated pieces give zero in this expression by homogeneity.
Equation (5) follows also by the product rule and Hessian symmetry.
Summing for the two components and using homogeneity on the full
interval gives $-w\delta a_e$.

On a component scaled by $e^x$ the admittance becomes
$e^x u_i(e^{-x}s)$. Hence
$$
                 \partial_i B=-\int\pi_i(1-m_i).
$$
For variations consisting of the two component scales and the edge
scale, (5) vanishes on their common scaling. Keeping the edge fixed,
the coefficient of $f_i=-x_i$ in (5) is
$\partial_i B-\partial_i^2 B$ and that of $f_j=-x_j$ is
$-\partial_i\partial_j B$. The latter gives $D_{ij}$ directly.
For the former, write a dot for $s\,\partial_s$ and use
$$
 \dot\pi_i=\pi_i[-(1-\pi_i)m_i+\pi_j m_j].
$$
Then
$$
 \begin{aligned}
 \partial_i B-\partial_i^2 B
   &=\int[-\pi_i(1-m_i)-\pi_i(1-\pi_i)(1-m_i)^2+\pi_i\dot m_i]\\
   &=\int[-2\pi_i+\pi_i^2+2\pi_i(1-\pi_i)m_i-\pi_i\pi_j m_i m_j]\\
   &=\int[\pi_i^2+\pi_i\pi_j m_j(2-m_i)] .
 \end{aligned}
$$
The second and third lines integrate by parts, using
$\int(\pi_i+\dot\pi_i)=0$ in the last one.

It remains to perturb the component shapes after subtracting the two
scale variations. Thus only for this computation write
$\delta u_i/u_i=h_i=-r_i/(1-\pi_i)$ and likewise at $j$.
In (5) the first endpoint contributes
$$
 \int[\pi_i(1-\pi_i)(1-m_i)h_i+\pi_i\dot h_i+\pi_i h_i]
   =\int\pi_i(1-\pi_i-\pi_j m_j)h_i
   =\int F(s)_{ii}r_i .
$$
The second contributes
$-\int\pi_i\pi_j(1-m_i)h_j=\int F(s)_{ji}r_j$.
This uses $\pi_j/(1-\pi_i)=a_j^*$ and its reflection.
All integrations by parts here are on the grounded finite interval,
where the admittances are positive at zero, and $\pi_i=O(s^{-2})$
at infinity with $m_i,h_i$ bounded. This proves (3).

Finally $D(s)_{ii}\ge\pi_i^2$, $D(s)_{jj}\ge\pi_j^2$ and
$|D(s)_{ij}|\le\pi_i\pi_j$. On the whole line $0<m_i,m_j<2$ at
positive frequencies, since each component contains the positive
frequency shunt and a nontrivial connection to a neighboring site.
Thus $D$ is positive definite, and (4) follows.

### Passage to the whole line

In (2) only distinct-mass entries occur. For a column mass at $k$ use
$g_\alpha=e_k$ and $\gamma_\alpha=-s^2/p_k^2$. For a singleton use
$g_\alpha=e_k$ and $\gamma_\alpha=1$, and for an edge use its incidence
vector and $\gamma_\alpha=1$. The formula on distinct indices is
$$
 H_{\alpha\beta}=-\int\gamma_\alpha\gamma_\beta
                       (g_\alpha^\top G g_\beta)^2 .
$$
For masses at $a<b$ with $b-a\ge5$ one has
$|H_{\alpha\beta}|\lesssim p_b/p_a^2$. Indeed the
[Green estimates](ray-rigidity.md#entries-seen-from-the-far-right)
and series elimination give
$$
 |g_\alpha^\top G g_\beta|
     \lesssim p_a^{-1}\min(1,(p_b/s)^4).
$$
For the high-frequency estimate use $G_{kk}\lesssim1/p_a$ at the left
endpoint $k=a$ or $a+1$, and the right-going product of voltage ratios
at most one, the last two of which are each $O((p_b/s)^2)$.
The estimate also holds with the roles of $\alpha,\beta$ interchanged.
Thus (2) is absolutely convergent, uniformly under grounded exhaustion.
For example, with bounded absolute variations the resulting summand
is $O(p_b/p_a)$, and for relative variations growing at most linearly
it is $O((1+|a|+|b|)p_b^2/p_a)$. Both are summable across a fixed cut.
The extra grounds at the endpoints have zero variation and obey the
same bounds. Entrywise convergence follows from the Green formulas.

For the states, fix the crossing edge and normalize $p_i=1$.
At a fixed endpoint $k=i,j$ the input $u_k$ is its own shunt
$s^2/p_k+z_k$ plus the series contribution from the remaining half.
The latter has mass derivative bounded by $C(1+|\log s|)$ for $s<1$
and by $C$ for $s\ge1$, uniformly on principal intervals, with constants
allowed to depend on the fixed edge. To verify this, in a half with unit
voltage at the endpoint let $V_n$ denote the voltage at site $n$.
Every shunt derivative in the series contribution uses $V_n^2$ and
every edge derivative uses a squared voltage difference, by the
Dirichlet principle. The voltages decrease away from the endpoint and
$V_n\lesssim\min(1,p_n^2/s^2)$ in the exterior by the last series step.
On the right, for bounded absolute variations the sum of contributions
is therefore bounded by a constant times
$\sum_{n>j}\min(1,p_n^2/s^2)$ plus a constant for the first edge,
as required by the geometric bound. For linearly growing relative
variations each summand gains the factor $(1+|n|)p_n$.
On the left we also have $V_n\lesssim1/p_n$ by the left path estimate
on the product of voltage ratios at zero frequency. For $s>1$ one
may combine this bound with the last series step to obtain
$V_n\lesssim p_n^{-1}\min(1,p_n^2/s^2)$, using it first at the
preceding site towards the endpoint. The same estimate holds at
$s\le1$ after adjustment of the constant. It gives a summable bound
for either kind of variation. The bounds also apply to the frequency
derivative times $s$ since it just varies the frequency shunts.

These arguments give convergence for every $s>0$ by the series rules
and domination. The local frequency term cancels in $r_k$. Consequently
$r_k=O((1+|\log s|)/(1+s^2))$, and $F$ and $D(s)$ are bounded by a
constant times $(1+s^2)^{-1}$. Thus the states are in $L^2$ and
(1)–(4) pass to the limit. Under the two respective normalizations
the same estimates in units $p_i=1$ have constants proportional to
$1/p_i$ for bounded absolute variations and to $1+|i|$ for the relative
ones. Here for the former bound it suffices to normalize only the
base profile, so the variations in the new mass units are at most a
fixed constant times $1/p_i$.

## The junction at a singleton

Use superscripts $-,+$ for the states at the same site $k$ on its
left and right incident edges. Then
$$
 r_k^-=l_k^+-G_{kk}\zeta_k,\qquad
 r_k^+=l_k^--G_{kk}\zeta_k,\qquad
 \zeta_k=\delta z_k-x_k z_k .
$$
This is the admittance recursion, since the local frequency term cancels.
In particular
$$
 \|l_k^-\|^2+\|l_k^+\|^2-\|r_k^-\|^2-\|r_k^+\|^2
                 =2\zeta_k\,\delta b_k .                            \tag{6}
$$
All function norms use the physical frequency measure. The right side
is nonnegative if $\delta b_k=0$ on positive shunts and
$\delta z_k\,\delta b_k\ge0$ on the others.

More generally (6) gives a contraction for any common positive definite
metric on the two copies at $k$ having $G_{kk}$ as an eigenvector.
In this case the right side is multiplied by the corresponding eigenvalue.
One can also use separate input metrics $W_k^-,W_k^+$ and the reversed
output metrics $W_k^+,W_k^-$ if $G_{kk}$ is a common eigenvector with
the same eigenvalue. This follows by expanding the two squared norms.

## The two null fields

Both alternatives of the [extremal obstruction theorem](ray-obstruction.tex#L82-L126)
meet the zero-flux and junction hypotheses. For the adjoint, (2) on
the right component is precisely the [cut current](ray-obstruction.tex#L488-L501):
that current groups the removed edge with the left side. For the
ratio variation choose $x_0=0$ and sum the log ratio increments to
recover the $x_i$. Then the relative variations grow at most linearly.
On the right component $I$,
$$
 sum_{\alpha\in I} M_\alpha\delta\mathrm{price}_\alpha=0
$$
since $\delta c=\delta a=z\delta b=0$. This sum equals (2).
Indeed, subtract
$\sum_{\alpha\in I}\delta M_\alpha (H M)_\alpha=0$ by
homogeneity and cancel the internal pairs by symmetry. All internal
terms are absolutely summable by the
[exponential Hessian bound](ray-obstruction.tex#L463-L489) and
geometric decay to the right. In both cases $\delta a_e=0$ gives
the other cut equation and the respective signs give (6).

## An edge criterion

Suppose (2) vanishes at every cut and the junction sign in (6) holds.
Take common site metrics $W_k$ as above, uniformly comparable to $p_k I$
for bounded absolute variations, or to $I/p_k$ for the relative ones.
If every edge operator (4) contracts the sum of its two endpoint norms
by a uniform factor strictly below one, all variations vanish except
for a possible common scaling in the relative case.

Indeed the squared norms at a site are bounded for absolute variations
and grow at most quadratically for the relative ones, by the normalized
bounds above and the change of measure. Multiply site contributions
by $\exp(-\epsilon|k|)$. The edge contraction survives for small
$\epsilon>0$ since adjacent multipliers have ratio at most
$e^\epsilon$. Summing and using (6) makes every state vanish.
Then $D f=0$ gives $f=0$ at every edge and the junction gives
$\zeta=0$. The common scaling must vanish for bounded absolute
variations, since the masses are unbounded at the left end.

For scalar site metrics the test on one edge reduces to a matrix of
order four. Write $W=\operatorname{diag}(W_i,W_j)$ with positive
scalar entries. Assume
$\sup_s\lambda^2<\min(W_i/W_j,W_j/W_i)$ and set
$$
 A_0(s)=\begin{pmatrix} W&\lambda W J\\ \lambda J W&W\end{pmatrix},
 \qquad U(s)=\begin{pmatrix} W F(s)&0\\0&F(s)\end{pmatrix}.
$$
Then strict contraction is equivalent to
$$
 \int U(s)^\top A_0(s)^{-1}U(s)
             -\begin{pmatrix}0&D\\D&0\end{pmatrix}
 \quad\text{having two positive and two negative eigenvalues}.        \tag{7}
$$
Indeed $A_0$ is uniformly positive on this edge. The positive
definiteness test for contraction is the block matrix with diagonals
$W$ and upper off-diagonal $W\mathcal S$. This equals
$A_0-U\begin{pmatrix}0&D^{-1}\\D^{-1}&0\end{pmatrix}U^*$.
Taking the two Schur complements with the auxiliary block
$\begin{pmatrix}0&D\\D&0\end{pmatrix}$ proves (7).
The criterion is conditional. Positivity of $D$ alone does not
establish the required contraction with varying weights.
