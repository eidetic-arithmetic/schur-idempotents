# Spectral weights detect the total grounding on a block

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use just the [two-sided mass bounds](ray-rigidity.md#two-sided-profiles).
Write $J_i$ for the static conductance from the left before adding
$z_i$. Use **one** left principal Jacobi half, ending at site $-1$,
with its coupling to zero retained in its diagonal. Number its
sites $n=0,1,\ldots$ in order of increasing distance from the cut.
Let $b_n=p_{-1-n}$. The Jacobi matrix $D$ of this half has diagonal
$A_n$ and off-diagonal of magnitude
$C_n=w_{-2-n}\sqrt{b_n b_{n+1}}$. We may take the positive sign by
alternating conjugation. Use grounded realization and the [form
bounds](ray-rigidity.md#two-sided-profiles)
$$
 D\asymp\operatorname{diag}(b_n^2),\qquad A_n\asymp C_n\asymp b_n^2.
$$
The $b_n$ grow at least geometrically over long intervals, with
bounded adjacent ratios. All comparison constants below depend
only on these bounds.

Order the eigenvalues as $\lambda_0<\lambda_1<\cdots$ and use
the weights $m_n$ at the initial vector. The half has compact
resolvent by the form bound and simple spectrum by cyclicity.
Scaling the vector does not affect the two dimensionless quantities
$$
 Q_n=\lambda_{n+1}/\lambda_n,\qquad
 K_n=Q_n^n\sqrt{m_{n+1}/m_n}.
$$
No comparison parameters enter their definition.

## A sum rule with bounded endpoint error

**Theorem 1.** For every $0\le l<N$,
$$
 \boxed{\displaystyle
 \sum_{n=l}^{N-1}\log(K_n Q_n^{3/4})
   =-\sum_{n=l}^{N-1}\log(1+z_{-2-n}/J_{-2-n})+O(1).}               \tag{1}
$$
In particular the error is independent of both endpoints. It is
the difference of two values of a bounded sequence. This is a
statement about the mass bounds alone, without the price equations.

**Consequence at the Schur prices.** Impose all three price equations
at $t_*\le t\le1.2751590669$. Then the following are equivalent.

1. The line is bare.
2. The mean on the left of (1) tends to zero on **some** sequence of
   intervals of lengths tending to infinity.
3. There are no constants $\epsilon>0$ and $B<\infty$ such that
   $\prod_{n=l}^{N-1}K_n Q_n^{3/4}\le B e^{-\epsilon(N-l)}$
   on every interval.

Indeed the bare case follows from (1). In a nonbare solution the
[backward block theorem](ray-pure.md#from-stationary-laws-to-individual-lines)
gives a positive lower bound on $\max z_i/p_i$ in every sufficiently
long fixed-length block sufficiently far to the left. Since
$J_i\asymp p_i$, summing (1) gives the strict exponential bound.
This allows errors of either sign at individual spectral indices.

## Three uniform comparisons

First,
$$
 \lambda_n\asymp b_n^2,\qquad 1+\delta\le Q_n\le C                 \tag{2}
$$
for some $\delta>0$. The first comparison follows from min-max on
the first $n+1$ coordinates and on the tail from $n$ onward. This
also proves the upper ratio bound. For the lower bound, normalized
eigenvectors for $\lambda_n$ are uniformly concentrated about $n$.
On the right in this numbering this follows from the form bound.
On the first $n-L$ coordinates the compression has norm
$O(\rho^{2L}b_n^2)$, $0<\rho<1$, and the coupling to the omitted
part has the same bound. Invert there at $\lambda_n$ to bound this
part of the vector by $O(\rho^{2L})$ for large $L$. These estimates
also apply to $\lambda_{n+1}$. If the gap collapsed, center at $n$,
divide by $b_n^2$ and extract limits of coefficients on fixed
intervals and of the two vectors in norm. The limit would have
two orthogonal eigenvectors in the recurrence at the same energy.
Their discrete Wronskian vanishes at the bounded end by decay of
the couplings, or by the initial boundary equation if that end is
finite. It is constant and all fixed couplings are nonzero, a
contradiction.

Second, for the unit initial vector,
$$
 \sqrt{m_j}\lambda_j^j\asymp\prod_{n<j} C_n .                       \tag{3}
$$
Let $\psi$ be a normalized eigenvector and $D_{<k}$ the initial
$k$ by $k$ principal block. For $k\ge0$ the recurrence gives
$$
 \psi_k=\psi_0\frac{\det(\lambda_j I-D_{<k})}{\prod_{n<k}C_n}.
$$
Take $k=\max(0,j-L)$ for a fixed large $L$. Then
$\operatorname{Tr}D_{<k}/\lambda_j\le1/2$ by geometric growth.
The determinant divided by $\lambda_j^k$ lies in $[1/2,1]$.
Also $|\psi_k|\gtrsim1$. Indeed the preceding coordinate, when
present, is bounded by a constant times $|\psi_k|$ by inversion
on $D_{<k}$. Propagate the recurrence over the fixed interval
from $k$ through $j+L$ with bounded coefficients after dividing by
$\lambda_j$. This interval carries at least half the mass by the
preceding concentration argument. Now $C_n\asymp\lambda_j$ over
the last at most $L$ indices through $j-1$, proving (3).

Third,
$$
 \prod_{j<N}\lambda_j\asymp\det D_{<N}
   \asymp\prod_{j<N} b_j(w_{-1-j}+z_{-1-j}+J_{-1-j}).               \tag{4}
$$
For detail, let $\theta_j$ be the decreasing eigenvalues of the
first $N$ by $N$ block of $D^{-1}$. Then $\theta_j\le1/\lambda_j$
by compression, while $\theta_j\gtrsim b_{N-1}^{-2}$ by the
inverse form bound. Also
$$
 \sum_{j<N}(1/\lambda_j-\theta_j)
 \le \sum_{j\ge N}(D^{-1})_{jj}\lesssim b_{N-1}^{-2}.
$$
Consequently $\sum_{j<N}\log(1/(\lambda_j\theta_j))=O(1)$.
The inverse of this compression is the Schur complement of the
exterior, comparable as a form to $D_{<N}$ and differing by
rank one. Their determinants are comparable by the one possible
exceptional eigenvalue of the relative matrix. Elimination from
infinity gives this same Schur complement determinant as the product
on the right of (4), since each successive pivot has the full
static left load. One may first eliminate on finite grounded
extensions and use convergence of the finitely many pivots.

## Proof of the sum rule

By (3),
$$
 \prod_{j=l}^{N-1}K_j
   \asymp\prod_{j=l}^{N-1}C_j/\lambda_{j+1}
   \asymp\sqrt{b_l/b_N}
    \prod_{j=l}^{N-1}\frac{w_{-2-j}}{w_{-2-j}+z_{-2-j}+J_{-2-j}},
$$
where (4) was applied to two initial blocks. The static recursion
makes each fraction at site $i$ equal to $J_{i+1}/(J_i+z_i)$.
Their product contributes a factor comparable to $b_l/b_N$
besides the shunt factors. Finally
$(\lambda_N/\lambda_l)^{3/4}\asymp(b_N/b_l)^{3/2}$ by (2).
This proves (1). In particular $K_j$ is bounded above and away
from zero, and its products decay uniformly exponentially.

## A local inverse for these spectral data

The logarithmic weight ratio is also the normalization that
makes the inverse map local. No agreement of individual poles
with a reference is needed.

**Theorem 2.** Suppose along centers $s\to\infty$ the sequences
$(Q_{s+k},K_{s+k})$ converge at each fixed integer $k$. Then
the sequences
$$
 (A_{s+k}/\lambda_{s+k}, C_{s+k}/\lambda_{s+k})
$$
also converge at each fixed $k$. Their limit is determined by
the limiting pair of sequences, equivariantly for translation.
In particular any common period is preserved. If the limiting
spectral sequences are constant then the two limiting Jacobi
sequences in units of $\lambda_s$ are geometric with the same
ratio.

**Proof.** Use the Newton polynomials $F_n(x)=\prod_{i<n}(x-\lambda_i)$.
Put $d_n=\sqrt{m_n} F_n(\lambda_n)>0$ and use as columns in the
spectral representation the evaluations
$$
 U_{jn}=\sqrt{m_j} F_n(\lambda_j)/d_n .
$$
This is a lower triangular matrix with diagonal one. Its inverse
as a triangular array is the divided difference formula
$$
 (U^{-1})_{jn}=
 \frac{d_j}{\sqrt{m_n}\prod_{0\le i\le j,\ i\ne n}
                        (\lambda_n-\lambda_i)},\qquad j\ge n .
$$
Indeed the $j$th Newton coefficient of an interpolating polynomial
is the leading coefficient of its interpolation through $j$.
Both matrices are bounded with uniform exponential decay away
from the diagonal. In detail, write $Q_*=\inf Q_n>1$. All
products of factors $1-\lambda_i/\lambda_j$, taken over subsets
of $i<j$ with $j$ fixed, lie between
$\prod_{k\ge1}(1-Q_*^{-k})>0$ and one. The same holds with $i$
fixed and $j$ varying over larger indices. Thus for $j=n+l$,
$$
 \begin{aligned}
 U_{jn}&\asymp
  \prod_{k=n}^{j-1}K_k Q_k^{-(k-n)}
      \ \lesssim\ Q_*^{-l(l-1)/2}\prod_{k=n}^{j-1}K_k ,\\
 |(U^{-1})_{jn}|&\asymp
  \sqrt{m_j/m_n}\frac{\lambda_j^j}{\lambda_n^n
                                    \prod_{k=n+1}^{j}\lambda_k}
  =\prod_{k=n}^{j-1}K_k .
 \end{aligned}
$$
Use (1) and (2) for the product bound. The triangular identities
therefore give actual bounded inverses on $\ell^2$.

Set $G=U^*U$. This matrix is uniformly bounded and bounded below.
All fixed entries of its translates converge at the specified
centers. Indeed the exact formula for $U_{jn}$ is the first product
in the preceding display times
$$
 \prod_{i<n}\frac{1-\lambda_i/\lambda_j}{1-\lambda_i/\lambda_n},
$$
and trimming to $i\ge n-L$ makes an error $O(Q_*^{-L})$ in the
logarithm of this last factor. Also
$$
 \frac{d_{n+1}}{\lambda_n d_n}
 =K_n Q_n
 \frac{\prod_{i<n+1}(1-\lambda_i/\lambda_{n+1})}
      {\prod_{i<n}(1-\lambda_i/\lambda_n)}
$$
has the same locality.

Write $U=O R$ by successive orthogonalization in increasing
column order, with positive diagonal in the upper triangular
factor $R$. Only $R_{nn},R_{n,n+1}$ will be needed. Their
translated limits are also local in the stated sense. Indeed
if $I=[0,n)$ the two entries
$$
 G_{nj}-G_{n,I}(G_{I,I})^{-1}G_{I,j},\qquad j=n,n+1
$$
are $R_{nn}R_{nj}$. Center at $n$ and extend the past compression
by the identity on the missing part of the negative half-line.
These compressions converge strongly by entrywise convergence
and the uniform exponential tails, first on finite vectors.
Uniform lower bounds give strong convergence of their inverses
by the inverse difference identity. The two outside vectors also
converge in norm. All diagonal pivots are bounded away from zero.

Multiplication by the spectral variable takes column $n$ of $U$
to $\lambda_n U_{\cdot n}+(d_{n+1}/d_n)U_{\cdot,n+1}$.
In the orthonormal basis the same operator has Jacobi entries
$A_n,C_n$ by the initial-vector recursion. Comparing the last
two coefficients gives, with $t_n=d_{n+1}/d_n$,
$$
 C_n=t_n R_{n+1,n+1}/R_{nn},\qquad
 A_n=\lambda_n+t_n R_{n,n+1}/R_{nn}
               -t_{n-1} R_{n-1,n}/R_{n-1,n-1}.
$$
Omit the last term at zero. These formulas prove the theorem.

## Rigidity from an approximate spectral pattern

**Corollary.** At the stated prices the line is bare if there
are intervals $I$ of lengths tending to infinity on which, for
one $1\le k\le4$,
$$
 \frac1{|I|}\sum_{n\in I}(|Q_{n+k}-Q_n|+|K_{n+k}-K_n|)\ \to\ 0.     \tag{5}
$$
There is no prescribed pole spacing, weight ratio or phase. For
example, either joint convergence or simultaneous vanishing of
the first differences suffices. The conclusion also holds for
any period for which the periodic price problem has only the
bare solution.

Indeed by taking ever longer subintervals avoiding the indices
of large error and using (1)–(2), one obtains centers tending to
infinity with a $k$-periodic spectral limit. More explicitly,
for each radius $L$ choose a sufficiently long interval where
fewer than a fraction $1/(4L+4)$ of the summands exceed $1/L$,
then center a block of radius $L$ avoiding them. Pass to a
diagonal subsequence. Theorem 2 gives a Jacobi limit which
scales after $k$ sites by the product of the $k$ limiting $Q$'s.
Take a subsequence also converging in the physical profiles up
to scale with center at $-1-s$. This has the same Jacobi limit
up to one overall factor by (2), and the price equations pass to
the limit by [Green convergence](ray-rigidity.md).

In the original orientation the limiting operator scales over
$k$ sites by the reciprocal of that product. This holds on the
finite form core, hence for the grounded realization. Its square
root scales by the square root of that factor. Since its diagonal
is $t p_i$, the column masses scale by the latter factor. The
off-diagonal entries of the Jacobi matrix then give the same
scaling for edge masses, and the diagonal gives it for singleton
masses. Apply the [periodic theorem](ray-periods.md) or, for
$k=1$, the [single-ratio theorem](ray-edge.md). The bare point
therefore occurs in a backward limit, forcing the entire line
to be bare by the [no-departure argument](ray-pure.md#from-stationary-laws-to-individual-lines).

Thus a nonbare profile would have to maintain both strict mean
loss in (1) and uniformly positive mean oscillation in (5) over
all sufficiently long blocks, including blocks arbitrarily far
out in the spectrum. The sum rule alone does not exclude this.

## The converse and the index of an eigenvalue

There is no loss of information in these spectral limits. Take
the set of backward limits in the mass ratios, ordered toward the
left, and the set of limits of translates of $(Q,K)$ toward high
indices. For price solutions they are **topologically conjugate**,
with the same translation index. In particular the former is a
single bare point if and only if the latter is the constant pair
$$
                     (q^{-2},q^{3/2}).
$$
More generally the converse to Theorem 2 holds at the level of
Jacobi data, using centering and normalization by the diagonal
at the center. We give the details because arbitrary relabeling of
a two-sided geometric spectrum by a shift could otherwise change
the data.

Suppose the Jacobi coefficients centered at $s\to\infty$ converge
at each fixed offset after dividing by $A_s$. By (2) and the
concentration argument there, extract simultaneously the limits
$\Lambda_j$ of $\lambda_{s+j}/A_s$ and normalized eigenvectors
$u_j$ at each fixed offset $j$. The vectors are centered in the
same coordinates as the matrix. They have the uniform bound
$$
                 |u_j(i)|\le C\rho_1^{|i-j|},\qquad \rho_1<1 .
$$
This also holds before passing to the limit. They form an
orthonormal basis by taking limits of the two completeness
relations with these tails.

The limiting operator is the grounded one. Indeed, also pass to
a limit of the weights $b_{s+i}/\sqrt{A_s}$ for this argument.
The limiting form on finite vectors is comparable with the norm
squared using those weights, so its closed form domain is just
the intersection of weighted and unweighted square summability.
Each $u_j$ belongs to this domain by Fatou and the eigenvalue
bound. The recurrence against the form core proves that $u_j$
is a genuine eigenvector. The choice of limiting weights has
no effect on the closure of the fixed form on that core.
Simplicity follows from the Wronskian argument at the end of
small coefficients.

The only possible ambiguity in the indexing of this basis in
increasing eigenvalue order is an integer shift. It is fixed by
$$
 \sum_{j<0}\sum_{i\ge0}|u_j(i)|^2
   -\sum_{j\ge0}\sum_{i<0}|u_j(i)|^2=0 .                             \tag{6}
$$
Indeed both projections onto negative indices before passage to
the limit have rank $s$, so the identity holds by subtracting
their common overlap. The displayed tails allow passage to the
limit. Changing the split in the eigenvalue indices by one
changes the difference by one. This proves uniqueness of the
indexed limiting eigenvalues and of the absolute eigenvector
entries, and gives the required limits of $Q$.

For $K_j$ we must recover the remote endpoint coefficient,
which itself tends to zero. Fix a sufficiently large $L$ in
the proof of (3) and let $k=j-L$. Put
$$
 d(j)=\det(I-D_{<k}/\lambda_j),\qquad
 B(j)=|\psi^{(j)}_k|\,d(j)^{-1}
                  \prod_{i=k}^{j-1}\frac{\lambda_j}{C_i}.
$$
The same recurrence gives exactly
$$
 B(j)=\frac{\sqrt{m_j}\lambda_j^j}{\prod_{i<j}C_i},\qquad
 K_j=\frac{C_j}{\lambda_{j+1}}\,\frac{B(j+1)}{B(j)} .
$$
Here $m_j$ uses the unit initial vector. The factors in $B(j)$
have unique local limits bounded away from zero. For $d(j)$,
the sum of absolute entries beyond distance $M>L$ to the left
of $j$ in the normalized matrix is $O(\rho^{2M})$, by the
coefficient bounds and tridiagonal structure. Hence the truncated
operators converge in trace norm after recentering. Alternatively,
expand $\log d(j)$ in traces of powers using the uniform norm
bound $1/2$. This proves uniqueness for $K$ as well.

Finally the Jacobi ratio limits determine the physical ratios
on price solutions, by $(\sqrt D)_{ii}=t p_i$ on the limiting
full line and then the off-diagonal and diagonal formulas for
the masses. Thus in the joint limit set each projection is a
continuous bijection onto its image, by this argument and
Theorem 2. Compactness gives the conjugacy. For a bare line
shift invariance makes the spectral limit constant, (2) fixes
$Q$ by exponential growth, and (1) then fixes $K$. Conversely
a single constant limit suffices by (5).

In particular, spectral agreement at a distant sequence of
centers and physical agreement there are interchangeable in this
qualitative sense. To exclude a nonbare limit set one still needs
a restriction from the price equations beyond this conjugacy.

## Exact endpoint factor

With $J^{(j)}=J_{-1-j}$ an explicit version of (1) is
$$
 \begin{aligned}
 \Delta_j&=\prod_{i=0}^j
     \frac{b_i(w_{-1-i}+z_{-1-i}+J^{(i)})}{\lambda_i},\\
 F_j^*&=\frac{B(j)\Delta_j\lambda_j^{3/4}}{\sqrt{b_j}J^{(j)}},\\
 K_j Q_j^{3/4}\left(1+\frac{z_{-2-j}}{J^{(j+1)}}\right)
     &=F_{j+1}^*/F_j^* .
 \end{aligned}
$$
Here $B(j)=\sqrt{m_j}\lambda_j^j/\prod_{i<j} C_i$ for all $j$.
This follows by cancellation and the one-step static recursion.
The factors $F_j^*$ are uniformly bounded above and away from
zero by (2)–(4). In fact $\Delta_j$ is a function of local
spectral data in the same limiting sense as Theorem 2. To see
this take the Gram matrix $G$ above and
$$
 G^-_{ij}=\sqrt{\lambda_i\lambda_j}
       \sum_{k\ge0}\frac{U_{ki}U_{kj}}{\lambda_k}.
$$
Both matrices are uniformly positive definite with exponential
decay. For $G^-$ the triangular factor is $U_{ki}\sqrt{\lambda_i/\lambda_k}$,
with the inverse scaled in exactly the same way. Thus the decay
bounds for both factors are preserved. The finite determinant
ratio satisfies
$$
 \Delta_j=\frac{\det G_{[0,j]}}{\det G^-_{[0,j]}}.
$$
Indeed the initial polynomial subspace coincides with the first
$j+1$ coordinate subspace in the original Jacobi basis. Its
compression of $D^{-1}$ has determinant
$\det G^-_{[0,j]}/(\det G_{[0,j]}\prod_{i\le j}\lambda_i)$.
Use the Schur complement in the proof of (4).

For either triangular factor $V$ with diagonal one, split its
first $j+1$ columns into the initial square $V_0$ and the remainder
$V_1$. The Gram determinant of those columns is
$\det(I+(V_1 V_0^{-1})^* V_1 V_0^{-1})$. At the recentered cut
$V_1 V_0^{-1}$ converges in Hilbert-Schmidt norm along any
spectrally convergent subsequence by exponential decay in the sum
of distances to the cut and entrywise convergence. Indeed $V_0^{-1}$
is the initial square of the triangular inverse. This proves the
asserted determinant convergence by trace norm continuity. The
other factors in $F_j^*$ are also local on price solutions by
the conjugacy and static continuity, with $B(j)$ as above.
Thus on the two-sided limit set (1) is an exact continuous
difference identity. In every invariant law the mean of
$\log(K Q^{3/4})$ is precisely minus the mean of $\log(1+z/J)$.

[Finite regression test](ray-weights.py). Run `python -B ray-weights.py`
with mpmath. Two principal Jacobi blocks of size 20, one geometric
and one with oscillating masses and loads, check the divided
differences, both Jacobi reconstruction formulas and the exact
endpoint factor. These examples test indexing independently of
the arguments at infinity.
