# A Stieltjes matrix of spine cuts at arbitrary masses

Jason Gray and Nick Etz · Research note with AI assistance from OpenAI Codex

There is a cut basis in which the ordinary squared norm of the
Gram defect has a positive inverse on the spine. No regularity
of the ratios is needed. One can also keep a separate signed
variable at every possible singleton. Its column in the mixed
block changes sign just once. The physical Hessian uses these
same cut vectors with a different inner product.

## The cut vectors

Use a [graded line](ray-rigidity.md#two-sided-profiles) with
$XPX=L$, $Y=X^{-1}$, without price assumptions. Write
$$
 f_i=X^{1/2}\delta_i,\quad k_i=X^{-1/2}\delta_i,\quad
 d_i=k_i-k_{i+1},\quad u^{[2]}=uu^* .
$$
Order the spine vertices by the integers, putting column $i$
at $2i$ and edge $i$ at $2i+1$. Move each singleton together
with its column in forming
$$
 U_{2i}=p_i f_i^{[2]}-z_i k_i^{[2]},\qquad
 U_{2i+1}=-w_i d_i^{[2]},\qquad
 A_j=\sum_{a>j} U_a .
$$
This last sum converges in trace norm by forward decay. Put
$m_{2i}=m_{2i+1}=p_i$ and define the normalized vectors
$$
                    B_j=A_j/m_j,\qquad C_i=-k_i^{[2]}.
$$
For a variation give the spine vertices rates $v_{2i}=\dot p_i/p_i$,
$v_{2i+1}=\dot w_i/w_i$. If
$x_j=m_j(v_{j+1}-v_j)$ and $y_i=\dot z_i-z_i v_{2i}$, then
$$
 \mathcal A(x,y)=\sum_j x_j B_j+\sum_i y_i C_i
              =X^{-1/2}(X\dot P X-\dot L)X^{-1/2}.                  \tag{1}
$$
Initially take finite input lists $x,y$, choosing $v=0$ at
the far left, and sum in the given order. Common scaling has
zero defect.

## The sign and the inverse

**Theorem.** In Hilbert–Schmidt inner product let $\mathcal W$
be the Gram of $(B,C)$, with blocks in that order. There are
uniform constants $0<c<C<\infty$ such that
$$
 c I\preceq\mathcal W\preceq C I,\qquad
 (\mathcal W_{11})_{jl}<0\ (j\ne l),\qquad
 ((\mathcal W_{11})^{-1})_{jl}>0\quad\text{for all }j,l .            \tag{2}
$$
Both the full matrix and its inverse, and the inverse of any
principal compression on an arbitrary subset of the two lists,
have exponential decay with uniform constants. Use distance
along the spine, putting $C_i$ at $2i$. The mixed columns obey
$$
  \langle B_j,C_i\rangle
     \begin{cases}
       <0&j<2i,\\
       >0&j\ge 2i,
     \end{cases}
 \qquad
                     \langle C_i,C_k\rangle=Y_{ik}^2.                 \tag{3}
$$
For a fixed $i$ the unnormalized column $\langle A_j,C_i\rangle$
decreases weakly on each of its two sides.

**Proof.** By geometric decay, summing the jumps $x_j/m_j$
from the left shows that
$$
 \|(\dot p,\dot w,\dot z)\|_2\asymp \|(x,y)\|_2 .
$$
Indeed the forward summation kernel uses $m_l/m_j$ for $l>j$,
and differences give the reverse bound. The upper bound in (2)
now follows from (1) using boundedness of $X,Y$. Conversely
the [distant-diagonal theorem](ray-consecutive.md#the-sharp-open-range)
at $\theta=1$ controls all absolute variations by the
Hilbert–Schmidt norm of $X\dot P X-\dot L$. This gives the
lower bound even when arbitrary singleton variables are included.

For the sign use the exact pairings
$$
 \langle f_i,k_l\rangle=\mathbf1_{i=l},\qquad
 \langle f_i,d_l\rangle=\mathbf1_{i=l}-\mathbf1_{i=l+1}.
$$
Consequently $\langle U_a,U_b\rangle\ge0$ whenever $|a-b|>1$,
since all oppositely signed terms then vanish. On distinct
even positions it is strictly positive by $X_{ij}<0$ off
the diagonal. For each fixed $b$ one has
$\sum_a\langle U_a,U_b\rangle=0$ by $XPX=L$.
To see absolute convergence separately in the two classes,
for $u=f_i,k_i,d_i$ the two sums are
$$
 \sum_l p_l|\langle f_l,u\rangle|^2
     =\sum_l\left(z_l|\langle k_l,u\rangle|^2+
                        w_l|\langle d_l,u\rangle|^2\right)<\infty.
$$
For $u=k_i,d_i$ use $Y L Y=P$ and for $u=f_i$ use $XPX=L$.

For $j<l$ it follows that
$$
            \langle A_j,A_l\rangle
             =-\sum_{a\le j,\,b>l}\langle U_a,U_b\rangle<0.          \tag{4}
$$
Indeed the right tails converge in trace norm and all summands
on the right before the minus sign are nonnegative. Pairing
instead with $C_i$ gives for $j\ge2i$ the sum of
$z_k Y_{ki}^2$ and $w_k(Y_{ki}-Y_{k+1,i})^2$ on the right of
the cut, each counted at its own spine position. For $j<2i$
one gets minus the sum on the left. Strictness follows from
strict decrease of each Green column away from its source and
integration. This proves (3) and monotonicity.

For locality use $|X_{ik}|+Y_{ik}\lesssim e^{-\epsilon|k-i|}$
and the same estimate with either index changed by one.
The pairings of $U_a/m_a$ and $C_i$ therefore have exponential
decay. The right-tail summation forming $B_j$ also has an
exponentially decreasing kernel, proving locality of $\mathcal W$.
For any principal compression $W$ conjugate by the bounded
diagonal $\exp(\eta\min(N,\operatorname{dist}(\cdot,l)))$.
The change in norm is $O(\eta)$ uniformly in $l,N$ by the row
and column sum bounds. Invert using the gap in (2) and take
$N\to\infty$ on column $l$ to prove exponential decay of the
inverse. Finally for $W=\mathcal W_{11}$ use
$W^{-1}=C^{-1}\sum_{n\ge0}(I-W/C)^n$. Every term is entrywise
nonnegative and the first two give strict positivity. $\square$

## Where the physical metric enters

On a finite positive definite network put
$$
 M=X^{1/2}P X^{1/2},\qquad \mathcal S H=M H+H M .
$$
The same cut sum convention applies with the absent exterior
edge omitted. The negative Hessian of the trace objective in
the original mass variables evaluated on the rates in (1) is
exactly
$$
 \left\langle\mathcal A(x,y),\mathcal S^{-1}\mathcal A(x,y)\right\rangle .
                                                                         \tag{5}
$$
Indeed differentiating $XPX=L$ gives
$\mathcal S(X^{-1/2}\dot X X^{-1/2})=-\mathcal A(x,y)$.
Insert this in $2\operatorname{Tr}P\dot X Y\dot X$.
In particular the operator between the two copies of the
cut map is the identity for (2) and a Sylvester inverse for
(5).

There is also a local formula in the other direction. For
$b=2i$ put $u_b=i$ and for $b=2i+1$ put $u_b=i+1$.
Then
$$
 \mathcal S B_b=(-1)^{b+1}\frac{w_i p_{u_b}}{m_b}
   \langle f_{u_b},d_i\rangle
   (f_{u_b}d_i^*+d_i f_{u_b}^*),\qquad
 \mathcal S C_i=-p_i(f_i k_i^*+k_i f_i^*).                          \tag{6}
$$
To check it write $M$ once as $\sum_i p_i f_i^{[2]}$
and once as $\sum_i(w_i d_i^{[2]}+z_i k_i^{[2]})$.
In the anticommutator with $A_b$ the terms at every incidence
entirely inside the tail cancel. Only the crossing incidence
survives, with the sign of its endpoint in the tail. The same
finite expressions result on the line by these pairings.

Thus (5) can equally be written with the local tensors (6)
and $\mathcal S^{-3}$, consistent with the
[angular formula](ray-cut-kernel.md#the-symmetric-projection).
The sign proof (4) uses ordinary orthogonality at nonincident
pairs. It does not pass through the Sylvester inverse in (5).
