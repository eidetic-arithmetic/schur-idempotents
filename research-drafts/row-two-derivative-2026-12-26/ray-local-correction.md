# A local test for positivity at both growth rates

Jason Gray and Nick Etz · Research note with AI assistance from OpenAI Codex

There is an exact test of the weighted sign using **one correction
perpendicular to the Green diagonal at each site**. The only
matrix on the frequency space in the test is tridiagonal with a
uniform positive lower bound. If the sign is uniformly strict
then a correction of finite range exists. The test at the opposite
growth rate is equivalent, with reciprocal singleton weight.

The sign for arbitrary solutions remains to be shown. The order
matters here. We minimize over the singleton variables **after**
putting in the weights.

## The local matrices

Use a [graded line](ray-rigidity.md#two-sided-profiles) and
$G=(L+s^2P^{-1})^{-1}$, $g_i=G_{ii}$, $d\mu=2\,ds/\pi$. In
addition to the site and incidence spaces with counting measure
use the Hilbert space of site lists of functions in $L^2(d\mu)$.
All transposes between different spaces are Hilbert adjoints.
For an incidence of a site $i$ with an edge $e=ij$ use
$$
 v_i=\dot p_i/p_i,\quad l_e=\dot w_e/w_e,\quad
 x_{ei}=\sqrt{p_i}(l_e-v_i),\qquad
 y_i=(\dot z_i-z_i v_i)/\sqrt{p_i}.
$$
On a path these are independent modulo common scaling. Use
the map $N$ from sites to functions and coefficients on $e$
given by
$$
 \begin{aligned}
 (Ny)_i&=\sqrt{p_i}g_i y_i,\qquad a_i=-1-s\partial_s\log g_i,\\
 \phi&=w_e G_{ij},\quad H=\frac{\phi(1+\phi)}{1+2\phi},
 \quad m=\tfrac12+\phi-H,\quad
 E_e=\operatorname{diag}(p_i^{-1/2},p_j^{-1/2}).
 \end{aligned}
$$
Define $D$ by adding the following blocks on the sites. The map
$B$ adds each edge's output at its two sites and $C$ is block
diagonal on edges.
$$
 \begin{aligned}
 D_e&=\begin{pmatrix}m&-H\\-H&m\end{pmatrix},\\
 B_e&=\begin{pmatrix}
 w_e g_i-H(2+a_j)&H a_j\\
 H a_i&w_e g_j-H(2+a_i)
 \end{pmatrix} E_e,\\
 C_e&= E_e \int H
 \begin{pmatrix}
 -2a_i-a_i a_j&a_i a_j\\ a_i a_j&-2a_j-a_i a_j
 \end{pmatrix}d\mu\, E_e .
 \end{aligned}                                                       \tag{1}
$$
On a finite interval add $1/2$ at each missing neighbor in $D$.
Include the boundary ground masses in $z$.

**Proposition 1.** The negative physical Hessian in these
coordinates is
$$
 \mathcal K=
 \begin{pmatrix}C&0\\0&0\end{pmatrix}
       +\binom{B^*}{N^*}D^{-1}\begin{pmatrix}B&N\end{pmatrix},
 \qquad
 (D^{-1})_{ij}=\frac{G_{ij}^2}{g_i g_j}.                             \tag{2}
$$
On a graded line $\mathcal K$ is bounded and uniformly positive.
Its singleton output is $-\sqrt{p_i}\,\dot b_i$. Its output at
$ei$ is the [component flux (2)](ray-scatter.md#the-formula)
on the $i$ side divided by $\sqrt{p_i}$.

**Proof.** The squared correlations in (2) multiply along
the path. On an edge the correlation is
$\rho=\phi/(1+\phi)$ by two-site inversion. Here
$H=\rho/(1-\rho^2)$ and $m=(1+\rho^2)/(2(1-\rho^2))$, giving
the inverse by multiplication. In the [one-kernel
formula](ray-stieltjes.md#eliminating-all-distant-edge-terms)
put $(k_i,k_j)^\top=E_e x_e$. The two edge variables there
are $w_e(k_i+k_j)/2$ and $(k_i-k_j)/2$. The site variable
at $i$ is $\sqrt{p_i}y_i+\sum_{e=ij} w_e(k_i-k_j)/2$.
Multiplying the resulting source by $g_i$ gives $Bx+Ny$ since
$(G s^2 P^{-1}G)_{ii}=g_i(1+a_i)/2$.
For the integrated edge block use
$$
 \int g_i a_i\,d\mu=0,\qquad
 \int H(2+a_i+a_j)\,d\mu=\int\phi\,d\mu .
$$
These are integrations of $(s g_i)'$ and $(s\phi)'$, the
second using $\phi(1+\phi)=w_e^2g_i g_j$. The off-diagonal in
the $k$ variables is then $\int H a_i a_j$ and the first row
sum is $-2\int H a_i$, giving (1). An isolated increase of
$k_i$ by one scales the $i$ component negatively with the
edge omitted. Pair with the negative physical Hessian and
use homogeneity on the component to get the stated flux.
The singleton output follows directly.

For clarity about the line, the form bounds give
$g_i\asymp p_i/(p_i^2+s^2)$, $|a_i|\le1$ and
$\rho\le R_i/R_j\le\kappa<1$ for $j=i+1$,
$R_i=\sum_{k<i}1/w_k$. The last bound uses the
[static transmission estimate](ray-stieltjes.md#a-positive-weighted-principal-block).
Thus $D,D^{-1},B,C,N$ are bounded and $N^*N$ is bounded below.
The finite formula passes to finite sets of cuts by the
[component flux limit](ray-scatter.md#passage-to-the-whole-line)
and exponential decay in (2). For the lower bound use the
physical Hessian norm $2\operatorname{Tr}P\dot X Y\dot X$ on
compactly supported mass variations. It controls
$\sum_{i,j}p_i|\dot X_{ij}|^2$. Consequently on any fixed band
the entries of $\dot L-X\dot P X=\dot X P X+X P\dot X$ divided
by $\sqrt{p_i}$ have squared sum bounded by a constant times
this form. Indeed $P^{1/2}XP^{-1/2}$ has exponential decay
and masses on a fixed band are comparable. These estimates
apply on grounded intervals and pass to the limit first on
finite bands. Apply [Gram recovery
(10)](ray-rigidity.md#a-uniform-estimate-on-finitely-many-diagonals)
at exponent $1/2$. This controls $\|x\|^2+\|y\|^2$.
The images of compact variations are dense. For finite $x,y$
take $v=0$ far to the left, recover $v$ by increments and
truncate the final constant on the right. The new incidence
errors tend to zero since the masses there tend to zero.
$\square$

## A tridiagonal inequality for the corrected sign

On all three spaces let $\Lambda$ multiply by
$R_i^{\delta/2}$ at site $i$, including its incidences,
where $-1\le\delta\le1$. For a matrix $A$ between any of
the spaces write $A_\pm=\Lambda^{\pm1} A\Lambda^{\mp1}$ in
entries. Use $M=D^{-1}$, $H_0=\operatorname{sym}D_+$,
$\operatorname{sym}A=(A+A^*)/2$. In particular $N_\pm=N$.
We have $D_- = D_+^*$ and
$$
 H_0\succeq cI,\qquad M_\pm=D_\pm^{-1},\qquad
                \operatorname{sym}M_+\succeq c'I .                   \tag{3}
$$
In fact $M_\pm$ have exponentially decaying entries since each
factor is at most $\sqrt\kappa$. On an edge the least eigenvalue
of the symmetric part of the tilted $D_e$ is
$m-H\cosh(\tfrac{\delta}{2}\log(R_j/R_i))$. Using
$m/H=\cosh(\log(1/\rho))$ and $\rho\le R_i/R_j\le\kappa$
gives a uniform positive bound, including the limit $1/2$ at
$\rho=0$. Inverting gives the last assertion of (3).

For any $\gamma>0$ let
$$
 Q_{\delta,\gamma}(x,y)=
 \left\langle\binom{x}{\gamma y},\mathcal K_+\binom{x}{y}\right\rangle,
 \qquad
 U=(\gamma B_+-B_-)/2 .
$$
All inequalities are on the real spaces, or on real parts for
complex data. At $\delta=1$ this tests ratio variations and at
$-1$ it tests absolute variations. The singleton test uses
the change relative to its own column, including at a zero
shunt. No shift to the outgoing edge is used.

**Theorem 2.** Uniform strict positivity of $Q_{\delta,\gamma}$
is equivalent to the existence of a **finite-range** bounded map
$J$ from incidences to site functions satisfying $N^*J=0$ and
the uniformly strict block inequality
$$
 \boxed{\quad
 \begin{pmatrix}
  \operatorname{sym} C_+ + 2\operatorname{sym}(J^* B_+)
     &(D_-J+U)^*\\
  D_-J+U&\gamma H_0
 \end{pmatrix}\ \succeq\ \epsilon I .
 \quad}                                                             \tag{4}
$$
Finite range means a uniform bound on the distance from an
input incidence to any of its output sites. Bounds and ranges
can be taken uniform on any graded family with a common
positive gap and common comparison constants. The sign at
$(\delta,\gamma)$ is equivalent to the sign at
$(-\delta,1/\gamma)$.

**Proof.** For a given $x,y$ put $v=M_+(B_+x+Ny)$. Then
$$
 Q_{\delta,\gamma}=\langle x,C_+x\rangle+
               \gamma\langle v,H_0v\rangle-2\langle Ux,v\rangle.
$$
For every admissible correction $J$ we may add
$2\langle Jx,B_+x-D_+v\rangle=0$. Completing the square gives
$$
 Q_{\delta,\gamma}\ \ge\
 \langle x,C_+x\rangle+2\langle Jx,B_+x\rangle
       -\gamma^{-1}\|H_0^{-1/2}(D_-J+U)x\|^2 .                       \tag{5}
$$
With second argument $-v$, the full expression before completing
the square is the block form (4). This proves sufficiency since
$N$ is bounded below and $Ny=D_+v-B_+x$.

There is a single bounded linear map giving equality in (5)
at the infimum over $y$, for all $x$ at once. Indeed the
singleton block $\gamma N^*\operatorname{sym}M_+ N$ is
uniformly positive by (3). Take its unique minimizing list
$y_*(x)$ and corresponding $v_*(x)$. Set
$$
                J_*x=M_-(\gamma H_0 v_*(x)-Ux).
$$
The stationary equation for $y$ is exactly $N^*J_*=0$.
Now $D_-J_*x+Ux=\gamma H_0v_*(x)$, proving equality.
In particular the optimized right side of (5) is the precise
Schur complement, also when it has a negative direction.

If the original form is uniformly positive, the Schur
complement is uniformly positive and so is (4) at $J_*$
by bounded triangular congruence. To see the assertion about
range, $B_\pm,C_\pm,N,D_\pm$ already have finite range and
$M_\pm$ admit finite-range norm approximants by geometric
decay. The inverse singleton block has such approximants by
polynomial approximation on a fixed positive spectral interval.
Hence so do $y_*$ and $J_*$. Project the output of a sufficiently
close approximant by $I-N(N^*N)^{-1}N^*$, which acts independently
at each site and fixes $J_*$. Strict positivity persists.
Finally $\mathcal K_-=\mathcal K_+^*$. Congruence by
$\operatorname{diag}(I,\gamma^{-1}I)$ gives the stated reversal.
$\square$

## Consequence for singular fields

If (4) holds at $\delta=1$ on a whole line there is no nonzero
ratio or absolute field there satisfying the zero-current and
singleton signs in [the obstruction](ray-obstruction.tex#L82-L126).
At $\delta=0$, $\gamma=1$ the criterion holds on every graded
line by Proposition 1. By norm continuity it holds throughout
a uniform interval about zero on every uniformly graded family.

To prove the endpoint assertion take the corresponding unweighted
coordinates $(x,y)$ of the field in Proposition 1, and write
$(X_1,Y_1)=\Lambda(x,y)$ with the appropriate sign of $\delta$.
These are bounded. For the absolute convention this uses
$p_iR_i\asymp1$ and adjacent comparability. The unweighted
output equations, valid in entries by the flux limit, imply
$$
 (X_1,\gamma Y_1)_i\cdot
       (\mathcal K_+(X_1,Y_1))_i\le0
$$
at every site, with the reciprocal choice of $\gamma$ when
reversing. Indeed both incidence outputs vanish and the remaining
product is $-\gamma R_i^\delta(\dot z_i-z_i v_i)\dot b_i$.
Multiply the field by $e^{-\eta |i|}$ for small $\eta>0$.
Commuting this factor through the kernel costs at most $O(\eta)$
times the squared norm of the resulting field by exponential
decay, since $|e^{\eta(|j|-|i|)}-1|\le\eta |j-i|e^{\eta |j-i|}$.
The positive gap forces the field to vanish. A common scaling
is zero in ratio coordinates and cannot give a nonzero bounded
absolute variation.

The remaining question is to prove (4), or a sign on the
constrained fields alone, at full weight on the possible
extremal families. A definite sign of the individual $C_e$
is neither a premise nor a conclusion of this reduction.
