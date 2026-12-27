# Rigidity from the high poles at one cut

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Take the [two-sided bounds](ray-rigidity.md#two-sided-profiles) and
all three price equations at $t_*\le t\le1.2751590669$. Normalize
$p_0=1$ and use the same-price bare reference $p_i^0=q^i$,
$w_i^0=d q^i$, $d=2q/(1+q)$. Use the grounded Jacobi operator
$D=P^{1/2}LP^{1/2}$, with diagonal $a_i$ and off-diagonal $-c_i$,
$c_i=w_i\sqrt{p_i p_{i+1}}$. Let $\mu$ be the spectral measure
of its left principal half $(-\infty,-1]$ at $c_{-1}\delta_{-1}$.
Write $\mu^0$ for the bare analogue, including the bare coupling.

**Theorem 1.** If $\mu$ and $\mu^0$ agree above some finite energy,
the entire line is bare. Nothing is prescribed about the two
measures below that energy.

**Theorem 2.** Each of the following conditions at just site zero
suffices for the same conclusion.

* The full Green diagonal agrees with its bare value at all
  positive frequencies.
* The nonnegative integral in the [pressure decomposition](ray-pressure.md#the-exact-decomposition)
  is zero at the single forward edge from zero.

In either test, equality of the corresponding functions on a set
with an accumulation point inside the positive frequency axis
suffices. These are rigidity results for the individual line, with
no need to sum a stationary inequality. The tests have no prescribed
accuracy at any second site.

## Finite changes of the spectral measure

The left principal half has compact resolvent, since its form
dominates a constant times $P^2$ and $p_i\to\infty$ on the left.
We use [the form and Jacobi facts](ray-unique.md) also for the
bare operator. Thus in Theorem 1 the measure difference is a finite
signed sum $\sum_{j=1}^k e_j\delta_{\lambda_j}$.
This may include deletion of entire atoms. Positive lower bounds
on finite sections of the change of inner product would be
inappropriate here.

Number the half by $n=0,1,\ldots$ starting at $-1$ and conjugate
by alternating signs to give positive off-diagonals. Write
$A_n=a_{-1-n}$ and $C_n=c_{-2-n}$ for the diagonal and the
coupling from $n$ to $n+1$. Use superscript zero for reference
coefficients. For the orthonormal polynomials $P_n$ of $\mu^0$ with positive
leading terms set $R_n=(-1)^n P_n$. They satisfy
$$
 R_{n+1}(x)=\big(\sqrt q(1+q)-\gamma x q^{2n}\big)R_n(x)-q^2R_{n-1}(x)
$$
where $\gamma=1/C_0^0$. Indeed
$A_n^0=2q^{-2n-2}$ and $C_n^0=d q^{-2n-7/2}$.
Equivalently, for the original positive-leading polynomials
$$
 P_n(x)=(-1)^n q^{n/2} F_x(q^n)
$$
for all large $n$, with $F_x$ analytic at zero, for each fixed $x$.

To verify this assertion insert $\lambda^n\sum_{j\ge0}b_j q^{2nj}$
in the sign-changed recurrence. For either root
$\lambda=\sqrt q,q^{3/2}$ set $b_0=1$ and take
$$
 \left(\lambda q^{2j}+\frac{q^2}{\lambda q^{2j}}-\sqrt q(1+q)\right)b_j
      =-\gamma x b_{j-1}.
$$
For $j\ge1$ the factor never vanishes and grows geometrically.
These two convergent solutions span by their distinct leading rates.
Their ratio of leading rates is $q$, giving the asserted analytic
form.

Let $v_n=(P_n(\lambda_j))_j$, $E=\operatorname{diag}(e_j)$,
$K_n=\sum_{l<n}v_l v_l^*$ and $D_n=\det(I+K_n E)$.
These determinants are strictly positive. They equal the Gram
determinants for $\mu$ in the first $n$ bare polynomials by
the rectangular determinant identity, and the new measure has
infinite support. By summing the convergent analytic tails of
$v_l v_l^*$, $K_n$ is analytic in $q^n$ near zero. Explicitly each
power $(q^l)^s$ in the tail has $s\ge1$ and contributes
$(q^n)^s/(1-q^s)$. In particular
$$
 D_n=C q^{rn}(1+O(q^n))
$$
where $r\ge0$ is the integer order of vanishing at zero and $C>0$. The order is finite by positivity on the sequence.

The monic polynomial norms squared are multiplied by $D_{n+1}/D_n$
by the Gram determinant formula. The ratio of successive norms
therefore gives
$$
 \frac{C_n^2}{(C_n^0)^2}=\frac{D_{n+2}D_n}{D_{n+1}^2}\longrightarrow1 .
$$
For clarity, these recurrence coefficients recover the actual
Jacobi entries even if the moment problem is indeterminate. The
three term recursion applied at the initial vector produces
successive coordinate vectors by induction.

For the diagonal, orthogonalize $P_n$ in the new inner product
without changing its leading term. The lower coefficients to
subtract in the bare basis are
$$
 v_l^* E (I+K_n E)^{-1}v_n,\qquad l<n .
$$
This follows by solving the orthogonality equations for the new
polynomial's values at the changed atoms. Thus the change in the
second leading coefficient of the **monic** polynomial of degree
$n$ is
$$
 b_n'=-C_{n-1}^0 v_{n-1}^* E (I+K_n E)^{-1}v_n .
$$
Since $A_n-A_n^0=b_n'-b_{n+1}'$, the quotient $A_n/C_n^0$
is meromorphic in $q^n$ at zero. The two half powers in the
product of evaluation vectors combine into an integer power.
This quotient is bounded on the sequence by $A_n\asymp C_n$
and the preceding ratio limit. The singularity is removable.
Consequently $A_n/C_n^0$ has a positive finite limit.

## Allowing errors in infinitely many weights

In Theorem 1 it suffices that the high supports agree and that
the ratio of the weights tends to a finite, strictly positive
constant. In fact the comparison measure may also have its energy
axis dilated by any fixed positive factor.

To prove this, form an intermediate measure having the actual
low atoms and exactly the scaled comparison weights on the
common high support. Include the limiting weight ratio in this
scaling. The preceding proof applies to its polynomial recursion,
except for the last boundedness step for the diagonal. A constant
rescaling of energy just multiplies all comparison recursion
coefficients by that constant, and an overall measure factor
does not change them.

On the space of the intermediate measure the actual inner
product is given by $I+K$ with $K$ compact, and
$\epsilon I\le I+K\le M I$ for some $\epsilon>0,M<\infty$.
Indeed this is a diagonal operator on the atoms, with entries
tending to one. For its intermediate orthonormal polynomials
$Q_n$, $\|KQ_n\|\to0$. To make $Q_n$ orthogonal to the lower
degrees in the actual measure one subtracts a polynomial of
intermediate norm at most $\epsilon^{-1}\|KQ_n\|$, by solving
the compressed positive system. The resulting actual norm tends
to one. Thus the off-diagonal ratios to the intermediate recursion
tend to one, by ratios of monic norms. The change in the second
leading monic coefficient is $o(C_{n-1}^0)$, since the coefficient
of $Q_{n-1}$ subtracted is $o(1)$ and the intermediate
off-diagonals are asymptotic to the energy-scaled bare ones.
Hence the two diagonals differ by $o(C_n^0)$. Boundedness of
the actual diagonal divided by $C_n^0$ gives the boundedness
required for the meromorphic argument for the intermediate one.
The same limiting ratio conclusion follows.

## Returning to the masses

Center the line at sites tending to $-\infty$ and normalize
their column mass to one. In any subsequential ratio limit the
Jacobi diagonal and off-diagonal both have constant successive
ratio $q^2$ in the original forward direction, by the preceding
two limits. These are still exact price profiles by the
[compactness and continuity argument](ray-pure.md#from-stationary-laws-to-individual-lines).
On the limiting line the shift scales the grounded Jacobi
operator by $q^2$, hence scales its square root by $q$. This
follows also from the shift of the form core. Since
$(\sqrt D)_{ii}=t p_i$, the column ratio is $q$ throughout.
The [single-ratio theorem](ray-edge.md#the-result) gives the
bare point. Thus every backward limit is bare. Apply
[no departure from a bare past](ray-localization.md#no-departure-from-a-bare-past)
to prove Theorem 1, including at the transition.

## One full diagonal

Use the spectral parameter $\xi=-s^2$ for the physical Green
matrix $(L-\xi P^{-1})^{-1}$, understood via the Jacobi
resolvent. At zero the reciprocal of the full diagonal is
$$
 a_0-\xi-\int\frac{d\mu(x)}{x-\xi}
          -\int\frac{d\nu(x)}{x-\xi}
$$
by Schur complementation. The right spectral measure $\nu$ has
bounded support by boundedness of the right half. Equality
with the bare function therefore gives equality of all high
poles and residues, proving the first assertion of Theorem 2.

## One minimizing pivot

Write $H(\xi)$ for the bare Green diagonal at zero and
$H_a(\xi)=a^{-1}H(\xi/a^2)$ for the same function at scale
$a=p_1$. The actual forward pivot is
$$
 U(\xi)=a_0-\xi-\int (x-\xi)^{-1}\,d\mu(x).
$$
At negative $\xi$ this is the $L$ of the pressure calculation.
Vanishing of its integral error gives, first on the negative
axis and then by analytic continuation,
$$
                 H U^2-U=w_0^2 H_a .                              \tag{1}
$$

We detail the spectrum needed to compare poles. The positive
spectrum of the bare Jacobi operator consists of **one** geometric
orbit of simple eigenvalues with successive factor $q^2$.
Indeed its spectral projection $F$ on $[1,q^{-2})$ has shifts
equal to the projections on all the disjoint dilates by powers
of $q^2$, by covariance of the operator. The projections sum
to the identity since the form has zero kernel. Taking the
central entry of this sum gives $\operatorname{Tr}F=1$.
This proves the assertion, including discreteness away from
zero. The physical diagonal at site $k$ is $H_{q^k}$ by scaling.

Every sufficiently high eigenvalue $\lambda$ is a pole of the
diagonal at each fixed site $k$. The right principal half past
$k$ is bounded, so a zero at $k$ would force the eigenvector
to vanish on the right and then everywhere. For a normalized
eigenvector $\psi$ one has, as $\lambda\to\infty$ along the orbit,
$$
 \frac{\psi_{k+1}}{\psi_k}
   =-\frac{c_k^0}{\lambda}(1+O_k(\lambda^{-1})).                     \tag{2}
$$
This is the leading term of the right resolvent applied to the
coupling vector. All the functions in (1) are meromorphic away
from zero.

If $a$ is not a power of $q$, the high poles of $H_a$ have
distance at least a fixed positive multiple of their size from
the spectrum of the bare operator. There $H(\xi)\sim-1/\xi$,
by integration against its probability measure, splitting at
any fixed large energy and using the relative separation on
the tail. Thus (1) would have a simple pole on the right where
the left is regular or has a double pole. Necessarily $a=q^k$
for some integer $k$.

At high bare eigenvalues $U$ cannot have a pole, by comparing
orders in (1). Its other high poles must be zeros of $H$.
At such a pole, $H_a$ is regular, so division by $U$ in (1)
shows that $U$ has exactly the principal part of $1/H$.
The high poles of $1/H$ are precisely those of the bare left
pivot, by boundedness of the right measure. It remains to rule
out infinitely many omissions from this list.

Between successive large bare eigenvalues there is exactly one
zero of $H$, by strict increase between its poles. This zero
is at relative distance $o(1)$ from the **larger** eigenvalue
$\lambda$, since at any fixed fraction strictly between $q^2$
and 1 of $\lambda$ we again have $H(\xi)\sim-1/\xi$.
If the zero is omitted from the poles of $U$, then $\lambda$
is separated by a fixed relative gap from the entire support
of $\mu$ for large such $\lambda$. Indeed adjacent zeros
correspond to the adjacent eigenvalues, and the left measure
is discrete. Consequently $U(\lambda)=-\lambda+O(1)$.

Suppose this occurs infinitely often. At these eigenvalues (1)
gives by taking residues
$$
 U(\lambda)^2=w_0^2 q^k|\psi_k/\psi_0|^2 .
$$
By (2) the right side has order $\lambda^{-2k}$. Thus $k=-1$,
and the leading constants give $w_0=\sqrt q\,c_{-1}^0=d/q$.
These are exactly the bare data looking in the **opposite**
direction. For $\xi<0$ equation (1) has just one positive
root. The pivot obtained by eliminating the bare right half
at zero is this root, by the same two-site inversion with
neighbor $-1$. It has bounded spectral support, whereas the
actual left half has unbounded spectral support at its endpoint
by cyclicity and unbounded diagonal. This is impossible.

All sufficiently high poles and weights therefore agree.
Theorem 1 proves the second assertion of Theorem 2.

**Consequence.** On a compact invariant family separated from
the bare point the integral remainder in the pressure formula,
divided by the current column mass, has a uniformly positive
lower bound at **every** edge. Otherwise take a ratio limit and
apply Fatou at positive frequencies, using continuity of the
incoming admittance by left truncation. This conclusion does
not bound the negative part of the scalar pressure comparison.
