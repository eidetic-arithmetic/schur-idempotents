# Recovering the Gram by a positive recursion on pairs

Jason Gray and Nick Etz · Research note with AI assistance from OpenAI Codex

There is a positive inverse for the full difference of the two
column Grams, with the column prices already imposed. Its input is
just two signed lists computed from the masses. One list uses only
the column masses. The other subtracts an explicit prediction from
each edge mass. It gives a test at **every** cut and an oppositely
directed test at **every** positive singleton. At the crossing the
two tests use exactly the same lists.

## A walk stopped at the diagonal

Assume the [whole-line bounds and prices](ray-edge.md#the-result)
at $t_*\le t\le1.2751590669$. Set
$$
 R_i=\sum_{k<i}w_k^{-1},\qquad a_i=\sqrt{R_i},\qquad
 C=I-X/t,\qquad W_{i,i+1}=W_{i+1,i}=w_i ,
$$
with $W=0$ elsewhere. Thus $C$ has zero diagonal and strictly
positive off-diagonal entries. We use $R_i\asymp1/p_i$, the
[adjacent bounds](ray-shares.md#adjacent-gram-entries-and-mass-ratios-by-finite-trials)
$1+\delta\le R_{i+1}/R_i<1.642$ (the lower gap can depend on
the profile bounds) and the
[decay](ray-rigidity.md#entries-seen-from-the-far-right)
$|X_{ij}|\lesssim(p_j/p_i)^2$ for $i<j$.

For $.763\le Q\le .7682$ let $A=A(Q)$ be the bare column Gram
at ratio $Q$ **rescaled to diagonal $t$**. Thus $C^0=I-A/t$ has
zero diagonal and, at distance $n\ge1$,
$$
 C^0_n=\frac{(1-Q)^2 Q^{2n-1}}{(1-Q^{2n-1})(1-Q^{2n+1})}.
$$
Put $B=A^{-1}$. The inverse has entries $B_{ij}\asymp Q^{|i-j|}$
by the [bare formulas](ray-cuts.md#cauchy-kernels-of-the-bare-gram)
and rescaling.

On ordered pairs $(i,j)$ with $i\ne j$ define
$$
 (\mathcal K f)_{ij}=
 \frac{p_i}{p_i+p_j}\sum_k C_{ik} f_{kj}
 +\frac{p_j}{p_i+p_j}\sum_k C^0_{jk} f_{ik}.                       \tag{1}
$$
Use zero values on the diagonal. One coordinate moves at a time,
chosen in proportion to the two masses. A move hitting the other
coordinate stops the walk. The missing row sums are also killing
probabilities, since $X\mathbf1\ge0$ and $A\mathbf1>0$.

**Theorem 1.** With the counting transpose and with all inputs
restricted to distinct pairs, put
$$
 F_{ij}=(A P A)_{ij}+W_{ij},\qquad
 U_{ij}=t(p_i+p_j)(A-X)_{ij}.
$$
Then
$$
 \boxed{\qquad U=\sum_{m\ge0}(\mathcal K^\top)^m F.\qquad}          \tag{2}
$$
The inverse is strictly positive from each pair to each other pair.
The series converges geometrically, uniformly in the center $l$,
in the norms
$$
 \|u\|_l=\sum_{i\ne j}a_i a_j e^{-\epsilon(|i-l|+|j-l|)}|u_{ij}|   \tag{3}
$$
for all sufficiently small fixed $\epsilon>0$. In particular (2)
holds on a single line with neither stationarity nor a small
perturbation hypothesis.

**Proof.** Use $A P A-X P X=X P(A-X)+(A-X)P A$ off the diagonal.
The two diagonal factors of $t$ and the zero diagonal of $A-X$
give exactly $U=F+\mathcal K^\top U$.

There are strict positive supersolutions for both coordinates
at the required scale. The inequalities
$C\mathbf1\le\mathbf1,\ CR\mathbf1\le R\mathbf1$ follow from
[the harmonic resistance calculation](ray-square.md#the-positive-form).
Consequently
$$
 1-\frac{(Ca)_i}{a_i}
 \ \ge\ \frac12\sum_k C_{ik}(a_k/a_i-1)^2
 \ \ge\ \epsilon_0>0 .
$$
The last claim uses the forward neighbor alone. For the other
coordinate take $b=tBa$. Then $a\le b\lesssim a$ since the
diagonal of $tB=(I-C^0)^{-1}$ is at least one and
$.7682\sqrt{1.642}<1$. Also $C^0 b=b-a$. Thus $\mathcal K$
maps $a_i b_j$ below $(1-\epsilon_1)a_i b_j$ for some
$\epsilon_1>0$. The same holds with a smaller gap after multiplying
by the exponential in (3). Indeed both
$C_{ik}a_k/a_i$ and $C^0_{jk}b_k/b_j$ decay uniformly exponentially
in the respective jump length, by the entry bounds above.
For small $\epsilon$ the extra factor at each jump is at most
$e^{\epsilon|\mathrm{jump}|}$, changing the row bound by $O(\epsilon)$.

Duality now gives strict contraction of $\mathcal K^\top$ in the
equivalent weighted sum norm using $a_i b_j$ in (3). The actual
$U$ has finite norm uniformly in $l$ since
$a_i a_j(p_i+p_j)|A_{ij}-X_{ij}|$ decays exponentially in $|i-j|$.
This proves (2) and also gives absolute convergence for signed
inputs. The walk can get between any two distinct ordered pairs
by moving one coordinate at a time through unused indices. All
these moves have positive weight. $\square$

## Computing the kernel without a square root

The $C$ in (1) itself has an increasing construction from the
column and edge masses. Start at $C^{(0)}=0$ and use zero
diagonals throughout. Set
$$
 C^{(m+1)}_{ij}=
 \frac{W_{ij}/t^2+\sum_k p_k C^{(m)}_{ik}C^{(m)}_{kj}}{p_i+p_j}
 \qquad(i\ne j).                                                     \tag{4}
$$

**Theorem 2.** The iterates increase to $C$, with geometric
convergence of $(p_i+p_j)(C-C^{(m)})_{ij}$ in (3). In particular
they determine the singleton masses too, by
$$
 z_i=t^2\left(p_i+\sum_{k\ne i}p_k C_{ik}^2\right)-w_i-w_{i-1}.
$$
If the $p_i$ are fixed and two solutions of the column equations
have ordered edge masses, their $C$ and $Y$ are ordered in the
same direction. A strict increase on even one edge strictly
increases all off-diagonal entries of $C$ and every entry of $Y$.

**Proof.** The off-diagonal equations of $XPX=L$ make $C$ a fixed
point. Positivity gives monotone iteration bounded by $C$. The
error in the displayed units is dominated at each step by (1)
transposed with $C$ on **both** coordinates, by expanding the
difference of the two products. The proof with $a_i a_j$ gives
the claimed convergence. The diagonal of $XPX$ gives the singleton
formula. Comparison follows by iteration. For strictness use the
positive products in (4) at the two fixed points to propagate any
strict difference through all pairs. For $Y$ use the inverse
difference formula and positivity of the two Green Grams. $\square$

The construction also works with the nearest entries of $C$
specified in place of $W$. Keep these entries fixed after
initialization and perform (4) only at distances at least two.
The same error bound applies by killing on this larger boundary.
In particular the columns and the nearest entries determine all
other entries of a solution and then all row masses.

## Two lists and two tests

Put
$$
 s_i(Q)=(A P A)_{i-1,i+1},\qquad
 d_i(Q)=w_i+(A P A)_{i,i+1}.
$$
In (2) the input at distance one is $d_i(Q)$, and at distances
at least two it is a strictly positive linear combination of the
$s_k(Q)$ in the open interval between the two indices. This is
[the interval formula (9)](ray-recover.md#a-positive-reconstruction-of-the-column-ratios).
Rescaling $A$ by a scalar multiplies both sides by the same square.
Its convergence condition holds since $-2\log Q>.422$ and the
[long-interval estimate](ray-cuts.md#a-stronger-local-inequality)
gives the required reverse growth bound. In particular if the
lists have a common weak sign and do not both vanish, **all**
off-diagonal entries of $A-X$ have that strict sign.

Let $q$ be the same-price bare ratio. Define $q_b$ by
$$
                 B(q_b)_{00}=t .
$$
Then $q\le q_b<.7682$, with $q=q_b$ exactly at $t=t_*$.
Indeed $C^0_n$ increases strictly in $Q$ by its hyperbolic formula
$$
 C^0_n=\frac{\sinh^2(u/2)}
 {\sinh((n-1/2)u)\sinh((n+1/2)u)},\qquad u=-\log Q .
$$
Strict increase of $B_{00}$ follows by inverse comparison.
At $q$ use the [Lambert crossing](lambert.tex#L65-L102).
For the upper endpoint with $Q=.7682$,
$tB(Q)_{00}=T(\sqrt Q)^2 F_{\rm Lam}(\sqrt Q)>1.62607>t^2$.
For reproducible rational bounds, in the Lambert formulas use
$$
 \frac{1-Q}2\sum_{k=0}^{99}\frac{Q^k}{1-Q^{2k+1}}>1.000166,\qquad
 \sum_{k=0}^{99}\sigma_1(2k+1) Q^k+
 \frac{201^2 Q^{100}}{1-Q(203/201)^2}<40.48232.
$$
The first is a lower bound on $F_{\rm Lam}$ and the second bounds
the denominator series for $T^2$ after removing $\sqrt Q$, by
$\sigma_1(n)\le n^2$. Multiply the first bound by
$2(1+Q)/((1-Q)^2\,40.48232)$.

**Theorem 3.** A nonbare solution must satisfy both strict tests.

* At $Q=q$ there is a strictly positive term in the two lists.
* At $Q=q_b$ there is a strictly negative term in the two lists.

In fact for the first assertion, at **every cut** $l$ a strictly
positive linear combination of the list entries is positive.
For the second, at **each positive singleton** a strictly positive
linear combination of the list entries vanishes. The coefficients
are obtained by (1)–(4). At $t=t_*$ a nonbare solution therefore
requires both signs among the entries of a single pair of lists.

**Proof.** At $q$ the first [sharp cut formula](ray-cuts.md#statements)
gives
$$
          \sum_{i\le l<j}\frac{(A-X)_{ij}}{\sinh((j-i)|\log q|)}>0
$$
unless $X=A$, which already implies the bare solution by
[recovery](ray-cuts.md#consequences-for-the-ray-equations).
At $q_b$ the other test is
$$
 0=Y_{ll}-B_{ll}=\sum_{ij}Y_{li}(A-X)_{ij} B_{jl}\qquad(z_l>0).
$$
Here we used the singleton equation. There is such an $l$ on any
nonbare line by [unmarked rigidity](ray-pure.md#from-stationary-laws-to-individual-lines).
Both tests give the asserted positive coefficients by (2). For
absolute convergence after inserting the list entries, use the
positive interval formula with $|s_i|$ in place of $s_i$. To see
the required bound directly, the hyperbolic ratio in (9) there
is bounded uniformly, $b'_n=O(Q^{2n})$, and $|s_k|\lesssim p_k$.
For $i<k<j$ one has $p_k\lesssim p_i$ and
$\sqrt{R_j/R_i}\le 1.642^{(j-i)/2}$. Hence these absolute inputs
belong to (3). The final cut and singleton functionals are continuous
on (3) for small $\epsilon$, by
$(p_i+p_j)a_i a_j\gtrsim1$ and their exponential kernels.
If both lists vanish at $q_b$, (2) gives $X=A(q_b)$.
Its edge price is $T(\sqrt{q_b})^2/t$, so it can coincide with
$t$ only at $q_b=q$. This finishes the strict assertion. $\square$

The two signs must already occur with a uniform nonzero margin
in every sufficiently long block sufficiently far to the left,
using the respective reference in each test and dividing the
entries at $i$ by $p_i$. Otherwise take a backward limit centered
on longer and longer violating blocks with margin tending to zero.
Both lists are continuous there by their exponential tails and
the common growth bounds. The limit remains nonbare by the
[backward block theorem](ray-pure.md#from-stationary-laws-to-individual-lines),
contrary to Theorem 3.

What remains is to separate the two positive families of weights
when the inputs change sign. Positivity of the inverse in (2)
does not by itself give the sign of the corrected quadratic form
in [the transport problem](ray-square.md#after-both-price-corrections).
