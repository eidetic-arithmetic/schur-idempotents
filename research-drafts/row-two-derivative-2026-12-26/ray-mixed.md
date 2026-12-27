# A mixed Sylvester equation for the full difference of two Grams

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Consider a stationary law of [two-sided profiles](ray-rigidity.md#two-sided-profiles)
at a fixed $t_*\le t\le1.2751590669$. Use the price equations
$X_{ii}=v_i^*Yv_i=t$, $z_i(Y_{ii}-t)=0$. Write $A,B=A^{-1}$
for the same-price bare column Gram and its inverse, $q$ for its
column ratio, and $g=t-B_{00}\ge0$. Set
$$
 R_i=\sum_{k<i}1/w_k,\qquad D=R P,\qquad
 \omega=\frac{1+q}{2(1-q)},\qquad \kappa=\frac{t}{2\omega}.
$$
The only source term in the following test is an explicit matrix
in the column masses. For a bare profile it vanishes identically.

## The test

Let $T$ be symmetric with zero diagonal and
$$
 T_{ij}=\frac{\omega A_{ij}(1-q^n)}2
       \left(q^{-n}\sqrt{p_j/p_i}-\sqrt{p_i/p_j}\right),\qquad n=j-i>0.
$$
This defines a bounded stationary operator with exponentially decaying
entries. Indeed $|A_{ij}|\lesssim q^{2n}$ and
$p_i/p_j\lesssim e^{.42n}$ by the
[uniform long-interval bound](ray-cuts.md#a-determinant-identity-and-a-stationary-bound).

Write $\tau$ for expectation of the central diagonal and
$\|F\|_2^2=\tau F^*F$ for a stationary matrix. With $e=A-X$
and $u=Y-B$, there is a unique pair of stationary matrices $U,V$
of finite $\|\cdot\|_2$ norm satisfying
$$
         A U+V X=e,\qquad U_{ij}=\frac{p_i}{p_j}V_{ij}.
$$
They satisfy also
$$
       BV+UY=u,\qquad Z_{ij}=\sqrt{p_j/p_i}\,U_{ij}
                            =\sqrt{p_i/p_j}\,V_{ij}.
$$
Here and below $Z$ is this matrix, unrelated to the singleton masses.

**Theorem.** Every such law satisfies
$$
 \boxed{\displaystyle
  -\tau T(2Z+Z Z^*)\ \ge\ g\,\mathbb E[R_i z_i]+t\|Z\|_2^2
     +\tau D U^* A U
     +\omega\tau(e-\kappa U)Y(e-\kappa U)^*.}                               \tag{1}
$$
In particular, writing $m=\operatorname{ess\,inf}D_i>0$, the right
side is at least
$$
 g\,\mathbb E[R_i z_i]+t\|Z\|_2^2+
      \frac{\|A-X\|_2^2}{\|X\|_\infty/\omega+\kappa/m}.
$$
Use $\|X\|_\infty$ for an essential upper bound on the operator norm.
Indeed $A\succeq\kappa I$ as shown below, and one can minimize the
last two lower bounds in $U$. In fact the coefficient of
$\|A-X\|_2^2$ exceeds $1.1$. Use $\|X\|_\infty\le 2t$
from the row sums and off-diagonal signs, and
$m\ge1/(2(1-e^{-.496}))>1.27$ from
[the adjacent bounds](ray-shares.md). Indeed
$p_i/w_{i-1} > 1/2$ and $R_i/R_{i-1}<e^{.496}$
by comparing with the left static load.

Thus $\tau T(2Z+ZZ^*)\ge0$ forces $X=A$, hence [bare geometric masses](ray-cuts.md#consequences-for-the-ray-equations).
The expression paired with $T$ can equivalently be taken to be
$Z+Z^*+ZZ^*$. Both signs of the actual changes of the column
ratios are allowed by (1). A general proof of rigidity would
need further control of this pairing.

## The pair of stationary matrices

On stationary matrices with finite $\|\cdot\|_2$ norm, left and
right multiplication by bounded stationary operators have their
usual bounds, by stationarity and Cauchy–Schwarz. Trace cycling
for two such square-integrable factors follows first for matrices
supported on finitely many diagonals, then by approximation.
We use real matrices throughout.

Parametrize $U,V$ by a common square-integrable $F$ by multiplying
its $ij$ entry by
$p_i/(p_i^2+p_j^2)^{1/2}$ and $p_j/(p_i^2+p_j^2)^{1/2}$, respectively.
Thus $\|F\|_2^2=\|U\|_2^2+\|V\|_2^2$. To see that the map
$F\mapsto AU+VX$ is invertible, pair the output with $UY+BV$.
This gives
$$
 \tau U^* A U Y+\tau V^* B V X+2\|Z\|_2^2 ,
$$
using $\tau V^*U=\|Z\|_2^2$. This gives a uniform lower bound on
the map. Apply the same argument on the straight paths from $I$
to $A$ and from $I$ to $X$ using the inverses along the paths.
The maps are norm continuous, and the initial map is an entrywise
multiplier by numbers in $[1,\sqrt2]$. Uniformity of the lower
bound proves invertibility throughout, by openness and closedness
of the invertible parameter set. The second equation follows by
multiplying $AU+VX=e$ by $B$ and $Y$.

## An algebraic identity

Here are finite real matrix formulas using two arbitrary positive
definite matrices $M,N$, with $b=M^{-1},y=N^{-1}$, and
$E=M-N$, $H=y-b$. Let $R,R_0$ be symmetric,
$Q=R N^2$, and $Q_0$ any matrix with $Q-Q_0$ symmetric. Use
$S=\operatorname{sym}Q$, $S_0=\operatorname{sym}Q_0$,
$T=\operatorname{sym}(Q_0 b-M R_0)$ and
$\{L,K\}=LK+KL$. Solve for $Z$ in
$$
       M Z+Z N=E,\qquad bZ+Z y=H.
$$
Either equation implies the other. No symmetry of $Z$ is assumed.
Define
$$
\begin{aligned}
 \mathcal A&=\operatorname{Tr}\big[
   R Z^* M Z+\{R,N\} Z^*Z+S Z^* b Z\big],\\
 \mathcal B&=\operatorname{Tr}\big[
   R_0 Z N Z^*+\{M,R_0\} Z Z^*+ S_0 Z y Z^*\big].
\end{aligned}
$$
Then
$$
 -\operatorname{Tr} T(2Z+Z Z^*)=
    \operatorname{Tr}(Q-Q_0)H
   -\operatorname{Tr}(R-R_0)E+\mathcal A+\mathcal B .               \tag{2}
$$

Indeed, by symmetry of the difference,
$$
\begin{aligned}
 \operatorname{Tr}(Q-Q_0)H
 &=\operatorname{Tr}(Qb+yQ^*-Q_0 b-yQ_0^*)Z\\
 &=\operatorname{Tr}\big[
     \{R,N\}-\{M,R_0\}-R N E b-2T-H Q_0^*\big]Z .
\end{aligned}
$$
Here $Qb=R N-R N E b$ and $yQ^*=N R$.
The traces with the two anticommutators give
$\operatorname{Tr}R(E-E Z)$ and $\operatorname{Tr}R_0(E+Z E)$
before the subtraction. Finally
$$
\begin{aligned}
 \operatorname{Tr}R(E Z+N E b Z)&=\mathcal A,\\
 \operatorname{Tr}(R_0 Z E+ Q_0^* Z H)&=\mathcal B+\operatorname{Tr}T Z Z^* .
\end{aligned}
$$
For these two formulas substitute $E=Z^*M+NZ^*$ and
$H=Z^* b+y Z^*$. This proves (2). A useful alternative for
the second triple is
$$
 \mathcal B=\operatorname{Tr}\big[R_0 E y E+
                   (S_0-M R_0 M)Z y Z^*\big],                        \tag{3}
$$
by expanding $E=MZ+ZN$.

## Balancing the weights

Use (2) with
$$
 M=P^{1/2} A P^{1/2},\qquad N=P^{1/2} X P^{1/2},\qquad
 R_0=\omega P^{-1},\qquad
 Q_0=P^{1/2}(\omega\Lambda+K/2)P^{1/2},
$$
where $\Lambda$ is the unit edge Laplacian and $K$ is the
skew-symmetric nearest-neighbor matrix with $K_{i,i+1}=1$.
Use $R$ from the theorem. The expressions here are entry
notations. In particular their inverses $b,y$ stand for the
similarly weighted kernels of $B,Y$ with both exponents negative.
The equations for $Z$ are precisely the two balanced equations
already proved. We have
$$
 Q=P^{1/2} R L P^{1/2},\qquad
 [R,L]=K,\qquad
 S=P^{1/2}\big(\operatorname{sym}(R L)\big)P^{1/2}.
$$
Hence $Q-Q_0$ is symmetric. The
[bare first differences](ray-cuts.md#cauchy-kernels-of-the-bare-gram)
give $((\omega\Lambda+K/2)B)_{ij}=\omega q^{j-i} A_{ij}$
for all signed distances, so the definition of $T$ agrees.

We detail why the trace manipulations hold with $\tau$ on the
whole line. Balance every factor by canceling its two outer powers
of $P^{1/2}$ against its neighbors before taking the trace.
For example
$$
 \tau S Z^* b Z=\tau\operatorname{sym}(R L) V^* B V,\qquad
 \tau R Z^* M Z=\tau D U^* A U.
$$
In the derivation of (2), one may take the following convention.
The balanced kernels of $M,N,E$ have an exterior $P^{1/2}$ on
each side, and those of $b,y,H$ have $P^{-1/2}$.
For $Q,Q_0$ use the former pair, and for $R,R_0$ the latter.
When a word cannot be balanced in this way, one uses $Z$ with
a half power on either side giving $U$ or $V$, or a half tilt
of $A,X,B,Y$. All those tilts are bounded operators, by the
long-interval bound above with $q e^{.21}<1$, and the
[actual entry estimates](ray-rigidity.md#entries-seen-from-the-far-right).
The factors with two occurrences of $Z$ need no higher tilts.
Explicitly, $Q b, yQ^*, Q_0 b,yQ_0^*, R N, N R,M R_0,R_0 M$
are bounded after matching the adjoining half powers. The two
anticommutators are themselves bounded. For the products
containing $E$ in the final expansions use $EZ,ZE,Z E b Z$
or their transposes with the exterior powers matched to the
diagonal weights. To see the substitutions directly, put
$\widetilde W_{ij}=\sqrt{p_i/p_j}\,W_{ij}$ and
$J=\omega\Lambda+K/2$. For instance the four terms on the left
of the last two expansions in the finite calculation become
$$
\begin{array}{ll}
 \tau R E Z=\tau D e U,&
 \tau R N E b Z=\tau D (\widetilde X)^*\widetilde e\widetilde B Z,\\
 \tau R_0 Z E=\omega\tau V e,&
 \tau Q_0^* Z H=\tau J^* U u .
\end{array}
$$
They involve only bounded stationary operators and at most two
square-integrable factors, as do their expansions.
These identities use trace cycling only after cancellation, with
no trace of a divergent mass taken separately.

Now $\tau(R-R_0)E=0$ by the diagonal prices and
$$
 \tau(Q-Q_0)H=\tau(\operatorname{sym}(R L)-\omega\Lambda)u
                    =g\,\mathbb E R_i z_i.
$$
Indeed $\operatorname{sym}(R L)$ is the edge Laplacian with
conductances $w_i(R_i+R_{i+1})/2$ plus diagonal $R_i z_i$,
by the increments of $R$. Thus all edge terms drop out.
Also $\{R,N\}\succeq0$ by
[the harmonic weight positivity](ray-square.md#the-positive-form)
after congruence by $D^{1/2}$. Hence
$\mathcal A\ge\tau D U^* A U$.

## The bare square

Use (3) in balanced form:
$$
 \mathcal B=\omega\tau e Y e+
             \omega\tau(\Lambda-A^2)U Y U^*.
$$
Here $A\succeq\kappa I$ and
$$
                    A^2-\Lambda\preceq\kappa^2 I .                   \tag{4}
$$
For the first bound, $A$ has nonpositive off-diagonals and row
sum $\kappa$, since $A_n=\kappa(d_n-d_{n-1})$ with
$d_n=1/(1-q^{2n+1})$. For (4), all nonconstant coefficients
of $A^2-\Lambda$ are nonnegative. Indeed for $n\ge0$,
$$
 (d*d)_n=\frac{1}{1-q^{2n+2}}\sum_k(d_k+d_{n-k}-1)
              =\frac{n+1}{1-q^{2n+2}}.
$$
Use $d_{-1-k}=1-d_k$ and telescope the absolutely convergent sum.
For $n\ge2$ the coefficient $(A^2)_n$ is thus $\kappa^2$
times the second difference of the convex function
$x/(1-q^{2x})$ at $n$. Convexity follows by writing the function
as $x(1+\coth(ax))/2$ with $a=-\log q$, and using
$ax\coth(ax)>1$. At distance one, $|A_1|/t\in(.325,.326)$ and
$|A_2|/t>.060$ from the coefficient formulas for
$.763\le q\le .769$ (both ratios increase with $q$).
So $(A^2-\Lambda)_1\ge 1-2(1.276)^2(.326)+
 2(1.275)^2(.325)(.060)>0$. This proves (4) by evaluating the
row sum at one.

Finally
$$
  \tau e Y U^*=\tau A U Y U^*+\tau V U^*
        \ge\kappa\tau U Y U^*+\|Z\|_2^2
$$
by $e=AU+VX$. Expanding the last square of (1) and using (4)
therefore gives
$$
 \mathcal B\ge t\|Z\|_2^2+
        \omega\tau(e-\kappa U)Y(e-\kappa U)^* .
$$
This proves (1).
