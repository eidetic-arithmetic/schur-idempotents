# How far a singleton can matter on a fork

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

## A sharp finite cutoff

Use the [row-two conventions](rank.tex#L36-L67). In a fork $F(S,E)$ the initial column has two short arms, each one edge in the column graph, and a ray with columns $1,2,\ldots$. There are marks on a set $E$ of short-arm tips and at $S$ along the ray. The initial column has no mark. Write $t$ for its Schur norm. All assertions apply with any column bound at least three and any girth lower bound, including infinity.

**Theorem 1.** Suppose $E\ne\varnothing$ or $S$ meets $[1,11]$. Then
$$
 t(F(S,E))=t(F(S\cap[1,23],E)).
$$
Every mark after column 23 can be represented simultaneously at squared cost at most $t-10^{-7}$ in one optimal factorization. Every optimizer puts zero mass there. The cutoff **23 is sharp**, even with both tips unmarked. The prices for $S=\{11\}$ and $S=\{11,23\}$ differ by more than $2\cdot10^{-9}$.

Let $U$ be the fork with no tip marks and with every mark from 12 onward. Then
$$
 M=t(U)=t(F(\{12,\ldots,22\},\varnothing)),\qquad
 1.2751590667<M<1.2751590669 .
$$
Here every singleton from 23 onward has the same strict slack guarantee.

For first marks 1 and 2 use [the early-mark theorem](dormant.tex#L86-L101). For the rest, the [certificate](#replay) uses 1,047 finite prefixes and one test for $U$. The bits are two tips first, with one marked tip always placed first by symmetry, then successive ray columns. Two stars allow any tip pattern. Every leaf stands for **every** continuation. The second bit string lists the marks used with positive mass. The four exceptions where fixed tip bits change are important. For example with marks at $7,8,9$ on the ray and none later, both additional tips are free, even though for the single ray mark at 7 the tips can be active. All dropped tips are tested for strict slack. The checker descends both children from every required starting word and checks the preceding price separation. The proof of the test follows below.

**Exact count.** Among the forks with a marked tip or a mark through 11, excluding marks at 1 and 2, there are exactly **1,043 distinct norms**. For the row-two spectrum $D$,
$$
 \#\bigl(D'\cap(M,1.276829]\bigr)=997,\qquad
 D''\cap(M,1.276829]=\varnothing.
$$
Indeed the 1,047 leaves give 1,071 prefixes including the tip choices up to reflection. Their active strings, with trailing zeros stripped, give identical masks whenever the stripped strings agree. There are 1,043 such strings. The trial prices of their representatives are separated by more than $2.05\cdot10^{-14}$, larger than twice the proved error $1.002\cdot10^{-14}$. Exactly 997 exceed $1.275159067$ and the others are below $1.2751590666$. All are below $1.276829$. Use [connected realization](rank.tex#L281-L295), the shape test below and the bound by $U$ for all remaining forks with unmarked tips. The prices with a mark at 1 or 2 are above this window by [the intermediate classification](dormant.tex#L53-L100). The upper endpoint is separated on the right from the next prices by that classification.

## Effect on the rank question

**Corollary 2.** The grounded persistence alternative [in the rank reduction](sided-middle.tex#L75-L97) requires unmarked tips, first mark **12, 13 or 14**, and one of the **366 lower cylinders** in the [threshold proof](fork-prices.tex#L33-L73). Its price must belong to
$$
 (1.27507412558577642586,\ M).
$$

Indeed every candidate in $(t_*,1.276829]$ is a fork by the [shape tests](fork-prices.tex#L21-L39), since the other two-arm shape already costs over $1.277339$. Theorem 1 and strict slack leave only submasks of $U$. Even at equality with $M$ the factorization of $U$ works and forces zero mass at all sites from 23 on. The upper cylinders and the case of no mark before 15 are excluded by the threshold proof. Conversely all the remaining shapes with those lower prefixes are above the threshold. They need not all exhibit persistence.

## Testing an infinite word by prices

Give the root mass $p_0=1$, the two tips positive column and edge masses, and the ray ratios
$$
 d_i=w_i/p_i,\qquad q_i=p_{i+1}/p_i,\qquad i\ge0
$$
for forward edge masses $w_i$. On the designated active set $A$ put $z_j=e_jp_j$ with $e_j>0$, and put $z_j=0$ elsewhere. Use variables in this order:

* the price $t$, then the logs of column and edge masses for each tip,
* the $e_j$ on $A$ in word order,
* the pairs $(\log d_i,\log q_i)$.

Write $P=\operatorname{diag}p$, let $L$ be the edge Laplacian plus $\operatorname{diag}z$, and use $G=(L+s^2P^{-1})^{-1}$ in the sense of [the network formulas](fork-prices-tail.tex#L27-L47). Integrate with measure $2\,ds/\pi$. The integrands for the column $c_j$, edge $a_{jk}$ and singleton $b_j$ are
$$
 p_j^{-1}(1-s^2 G_{jj}/p_j),\qquad
 (\delta_j-\delta_k)^TG(\delta_j-\delta_k),\qquad G_{jj}.
$$
Let $\Phi$ be the prices minus $t$, ordered by root column, then column and edge of each tip, then the active singletons, then the pairs $(a_{i,i+1},c_{i+1})$. All our trials and perturbations have summable masses. A zero of $\Phi$ and the strictly negative inequalities on the extra singleton prices give exactly the conclusion, by [the trace and factorization argument](dormant.tex#L111-L145). In particular all the extra rows can be used together. Testing this factorization against any maximizing mass list forces zero mass at every strict inequality.

The remaining argument is a uniform existence test for each trial. Its key feature is that **only prices need a truncation bound**. We use the derivative of an auxiliary finite map. No estimate of the difference of derivatives at the truncation is necessary.

## The finite map and right inverse

Set $K=132$, $T=356$, $B=580$. Extend the last of the $K$ stored pairs constantly. Truncate the fork freely at column $B$, retaining edges up to that column. Compute the initial outputs and the pairs with $0\le i<T$ on this tree. Also compute the singleton prices through $T$. For all pairs $i\ge T$, translate the computation of the pair at $T-1$ by $i-(T-1)$ as follows. Freeze the initial variables and all pairs strictly before $K$ at the trial, except that the price variable is always used. Feed the pairs $K,\ldots,B-1$ from the corresponding shifted positions. Use the same rule for singleton costs beyond $T$, translating the cost at $T$. This produces a fictitious finite left end. It agrees with the reference trial at all the inputs used for the constant continuation.

For the finite calculations use $s=(7/6)^j$ for $-1375\le j\le420$, with weights $2s\log(7/6)/\pi$. Write $\Psi$ for this exact finite-sum map repeated as above, and $J$ for its derivative at the trial $x$. Denote the number of variables before the pairs by $h=5+|A|$.

Our right preconditioner $R$ uses an arbitrary finite matrix $V$ of order $h+2\cdot190$, suggested by inverting the leading square section of the computed derivative. Use its initial rows and rows of pairs $0,\ldots,K-1$ unchanged, extended by zeros. For the rows of pair $i\ge K$ take those of pair $K$ in $V$, keep columns strictly before pair 82 fixed and shift the remaining coefficients to the right by $i-K$ pairs, inserting zeros. All rows have finite support.

For outputs $i<T$ the matrix product $JR$ is finite. For all further pairs it suffices to retest the last pair with the input coefficients strictly before pair $K$ zeroed, except for the price. Indeed the copied columns before pair 82 of $R$ stay fixed. All the others translate to the right by the same number of pairs, including the identity coefficient. No overlap with the fixed columns occurs. Each test against the identity is in absolute row sum.

## Error of replacing the infinite map

We will vary the trial by $Ry$ for $\|y\|_\infty\le 10^{-14}$. The checks below bound all row sums of $R$ by $10^4$, its price row by $1.002$, the $e$ rows by $2000$ and the sum of the row norms for $\log q_i$ through $i=B-1$ by $241000$. The same sum bound works in every translated computation, since these row norms are constant from $K$ onwards. In each finite model, therefore, changes of all individual log masses $p,w$ are bounded by $2.6\cdot10^{-9}$. Across the actual infinite tail we use only the bound per ratio.

The elementary checks in [geometry](fork-boxes.py#L27-L55) have the following consequences, also throughout these perturbations. All active marks lie on the tips or at indices through 30, and their $e$ stay positive. We have $.67<q_i<1.26$, $.76<d_i<1.13$, and $q_i<.77$ from 30 onwards. The tip column and edge masses lie between $.15$ and $.61$. Write $r_j$ for $p_j$ times the least resistance of a path from $j$ to a ground via one active shunt. At the reference
$$
 \max r_j<50,\qquad \sum_{j\in A} r_j<110,\qquad r_K<8.1.
$$
Use the tested paths to $K$, then $r_{i+1}\le q_i(r_i+1/d_i)$. All path sums are positive, and rounding in these elementary checks is below $10^{-10}$ in relative value (fewer than 2,000 factors or additions along any path). In the perturbed models we can use $51,111,9$ respectively since $e_j> 4\cdot10^{-6}$ at the trial and each changes by at most $2\cdot10^{-11}$. In particular a path attaining the bound at or beyond $K$ goes to the left.

For an output in the actual initial window, cutting at $B$ changes the incoming right admittance by at most $w_B$, even after passing it back to the test site or the nearer endpoint of the test edge. This follows since $S(u,v)=uv/(u+v)$ has derivative at most one in either argument. In units of the column mass at that site this is at most $2(.77)^{224}$ by the ratio bounds. For sites through 30 and tips use also $p_{30}<4$, $p_j>9\cdot10^{-6}$ and the longer exponent $B-30$. The same right error applies in translated windows after rescaling the common segment to identical masses.

For a translated output the input from the left at the start of that segment can also change. If $J_i$ is the incoming left conductance, its normalized resistance obeys
$$
 R_i'=p_i/J_i,\qquad R_{i+1}'=q_i\left(1/d_i+
 \frac{R_i'}{1+(e_i+(s/p_i)^2)R_i'}\right).
$$
At the initial cut both normalized resistances belong to $[0,9]$. Each step contracts by $.77$, and from one step on each resistance is at least $.67/1.13$. Thus the incoming left conductances differ by at most $30(.77)^{223}$ in local column units. All these comparisons are at a common physical frequency after rescaling. The prices are invariant under common rescaling by substitution in their integrals.

To pass from admittance to price, normalize the test column or the left endpoint of a test edge to mass one. A diagonal perturbation of size $\epsilon$ at a test vertex costs at most $10^6\epsilon$ in any of the three integrals. Indeed the resolvent identity gives a product of two responses there. Each is bounded by $200\min(1,s^{-2})$, using the grounded path or the frequency shunt, the maximum principle, and adjacent mass comparability. For an edge this also follows by subtracting the two nonnegative entries of the response. Integrate the square of this bound with the possible extra factor $s^2$ for the column. For a tip with the exterior to the right, first pass the change to that tip or to the root endpoint of its edge, allowing a factor of seven for tip scaling. The combined truncation error is below $10^{-17}$.

For quadrature, each integrand on a finite tree is a positive sum of multiples of $1/(\lambda+s^2)$ for $\lambda>0$, by the spectral theorem on $P^{1/2}LP^{1/2}$. For a column use $1-s^2 G_{jj}/p_j$ to get numerators $\lambda$. With $a=\log(7/6)$ the infinite log trapezoid has relative error at most
$$
 2\sum_{\ell\ge1}\operatorname{sech}(\pi^2\ell/a)<10^{-26}.
$$
This follows by periodizing the shifted $\operatorname{sech}$ after including the measure, using its Fourier transform $\pi\operatorname{sech}(\pi \xi/2)$ at frequencies $2\pi\ell/a$. With $p$ the test mass, the integrands before the measure are at most $200\min(1/p,p/s^2)$. Use the preceding bounds for the two inverse prices, and bound the column by $1/p$ or $L_{jj}/s^2$. For edge tests on the tips take the root as test column. The output masses are between $.67^{356}$ and 4. The omitted grid tails together cost at most $400((6/7)^{1375}/.67^{356}+4(6/7)^{420})$. Thus uniformly
$$
 \|\Phi(x+Ry)-\Psi(x+Ry)\|_\infty < 10^{-16} .                 \tag{1}
$$
The same bound holds for the extra singleton costs.

## Nonlinear error and existence

For any term of the finite sum work with $D=L+s^2P^{-1}$, or the same matrix with the frequency shunt at one test vertex removed. Both are positive definite since the fork is grounded. At the reference
$$
 \sum_{j\in A}p_j v_j^2\le110\, v^TLv
$$
by Cauchy–Schwarz along the tested ground paths. With $\gamma=5\cdot10^{-9}$ the change of either matrix under $Ry$ is bounded by $\gamma D$ in both directions, with first-order remainder bounded by $\gamma^2D$. Indeed every log scaling of $p,w$ has absolute value at most $\ell=2.6\cdot10^{-9}$, and the $e$ increments are at most $u=2\cdot10^{-11}$. Use
$$
 e^\ell-1+110u e^\ell<\gamma,\qquad
 e^\ell-1-\ell+110u(e^\ell-1)<\gamma^2 .
$$

The log of any nonzero inverse quadratic form $v^TD^{-1}v$ changes to first order by at most $\gamma$, with remainder at most $3\gamma^2$. Conjugate by $D^{-1/2}$ at the reference, use the geometric series for the inverse and then the scalar log. The column integrand is $p_j^{-1}C/(C+s^2/p_j)$ with $C$ the reciprocal inverse diagonal using the matrix with that shunt removed, and $C+s^2/p_j$ the reciprocal with it present. Thus for every integrand the log has linear part bounded by $3\gamma$ and remainder by $6\gamma^2$. The relative remainder after exponentiating is bounded by $12\gamma^2$. All reference sums used are less than $1.28$. Consequently
$$
 \|\Psi(x+Ry)-\Psi(x)-JRy\|_\infty < 5\cdot10^{-16}.
$$
The change of any tested extra price is less than $3\cdot10^{-8}$.

With the numerical allowances justified below, the tests give
$$
 \|\Psi(x)\|_\infty < 5\cdot10^{-15},\qquad \|I-JR\|_\infty<.15 .
$$
It follows from (1) that $y\mapsto y-\Phi(x+Ry)$ sends the closed product box of radius $10^{-14}$ into itself. The map is coordinatewise continuous for the product topology. Indeed each input of $R$ used for a fixed coordinate is from a finite row, and actual prices at a fixed vertex are continuous by finite truncation, uniformly in the box by the right admittance bound. Equivalently, solve the first $n$ fixed point equations with remaining coordinates zero by Brouwer and take a pointwise convergent subsequence. At a fixed point $\Phi=0$. The price differs from the stored binary64 value by at most $1.002\cdot10^{-14}$. Every tested extra singleton had measured slack exceeding $10^{-6}$, so the claimed slack follows.

## Numerical inequalities

All checks use round-to-nearest, without fast math or contraction. Stored values are exact binary64 numbers. The inverse from NumPy need not have any guaranteed accuracy. Its stored entries are used as real constants in $R$, with finite norms and the residual verified in [product](fork-boxes.cpp#L182).

**Price evaluation.** In [the finite tree](fork-boxes.cpp#L62-L147) each directed arc toward the test point brings $S(w,F)$, where $F$ is the sum of all other incoming branches and the two site shunts. Put $U=s^2/p$. At a vertex write $C$ for the sum of incident branches and the true shunt. Use $1/(C+U)$ or $C/(p(C+U))$. At an edge joining two components with inputs $F_1,F_2$, use $1/(w+S(F_1,F_2))$ by series reduction.

In the value calculation all operations before subtracting $t$ use positive arithmetic or exact zeros, with unit roundoff $u_L\le 2^{-64}$. The prefactor quoted for $2\log(7/6)/\pi$ has relative error below $3u_L$ including conversion, for instance by 50 terms of $2\operatorname{atanh}(1/13)$ and Machin's formula. The magnitudes are well inside extended range. Count error in absolute log ratio, in units of $1.01u_L$. The powers of $7/6$ cost at most 2750 units and the products defining $p,w,z$ at most 582. A frequency shunt costs at most 6100. A sum propagates the maximum of the input errors plus one unit per addition. The exact $S$ is increasing and homogeneous, so also propagates the maximum, and its evaluation adds three units. At most 583 layers, each costing at most six, give fewer than 9800 units for each $C$, $F$, incoming branch or total. A weighted integrand costs at most 24000 units even for the column quotient. Accumulation uses fewer than 1800 further additions. Thus price errors, including subtraction, are below $3\cdot10^{-15}$ on the tested values. The measured residual is below $10^{-15}$.

**Derivative.** The program differentiates the finite sum in log conductances, then divides the log-shunt derivatives by $e_j$ and takes suffix sums to convert mass derivatives to ratio derivatives. For a directed series contribution the log shares of $w,F$ are $F/(w+F),w/(w+F)$ respectively. For a parallel sum they are the summands divided by the total. At a site, $U$ contributes the negative log-column derivative and $z$ contributes the positive one. Hence the formulas in [flow, vertex and edge](fork-boxes.cpp#L80-L122). For example the log differential of the column integrand, with frequency fixed, is
$$
 -(C/(C+U))\,d\log p+(U/(C+U))\,d\log C .
$$
The forward ratio $q_i$ scales all later column masses and the edges starting at $i+1$ or later.

Here is an absolute rounding allowance for this calculation. Expand signed sums into terms, allowing both terms of each difference separately. At any node of the derivative propagation the nonnegative shares sum to one. The sum of absolute contributions before the conversion to the final variables is at most the value of the integrand for the log $p,w$ coefficients and at most that value again for the log $e$ coefficients. Thus the total after conversion, excluding the exact price coefficient, is at most
$$
 1.28(582+250000).
$$
One uses $e_j>4\cdot10^{-6}$. In particular cancellation in $z-U$ does not require a relative error estimate on the difference.

For the retained paths, $2\cdot10^{-11}$ times this absolute sum bounds derivative roundoff. In detail, each individual share before combination has relative error below $4\cdot10^{-15}$ from the 9800-unit estimates and binary64 conversion. For a difference this allowance applies to each term, since the subtraction introduces a common rounding factor. Along a path of at most 583 edges use at most three such factors and four binary64 operations per step, plus at most 20 initial factors and operations. For one output each site or edge is visited at most once per frequency, by the unique paths of the tree. Allow another 5000 binary64 additions or divisions including accumulation and suffix conversion. Multiplying the resulting error factors gives the stated allowance. Subnormal roundoff can be charged separately at $10^{-300}$ per operation, with no subsequent amplification beyond summation and the displayed conversion. A discarded flow or initial summand has absolute weight at most $2\cdot10^{-26}$, even allowing roundoff. At most 1200 such discards per grid point and the same conversion factor contribute below $10^{-12}$ to the row norm. Thus with $\widehat J$ the computed derivative,
$$
 \|\widehat J-J\|_\infty < 7\cdot10^{-6}.
$$

**Product.** The direct norm checks on $R$ have slack exceeding $10^{-8}$ in relative value, sufficient for sums of fewer than 1400 nonnegative terms and their further sum over the 580 ratios. The computed derivative rows have absolute sums below 21. Dropping entries smaller than $10^{-12}$ in the product costs at most $1200\cdot 10^{-12}\cdot10^4$. The rounding in the product and residual sum costs less than $10^{-6}$, using $10^{-12}(1+21\cdot10^4)$ for the two summations and multiplication errors, since each sum has fewer than 1400 entries. The measured residual bound $.01$ and the derivative allowance multiplied by $10^4$ give $\|I-JR\|_\infty<.15$ as used above.

## Replay

Run the [checker](fork-boxes.py) on [the trials](fork-boxes.txt.xz) with Python, NumPy and a C++17 compiler on x86-64 Linux. The values after each pair of words are the price, the two pairs of tip masses, the active $e$ values, and 132 pairs $d_i,q_i$, all before taking any logs. A leading plus on the first word denotes the extra test of the upper comparison.

```sh
g++ -std=c++17 -O3 -fPIC -shared -fno-fast-math -ffp-contract=off fork-boxes.cpp -o /tmp/fork-boxes.so
OPENBLAS_NUM_THREADS=1 python3 -B fork-boxes.py /tmp/fork-boxes.so
```

The replay passed 629 leaves with fixed unmarked tips, 305 with one prescribed tip, 101 with both and 12 allowing all choices, followed by the comparison $U$. The largest measured price residual was below $2.46\cdot10^{-16}$, the largest measured product residual below $5.40\cdot10^{-6}$, and the smallest measured extra slack above $2.19\cdot10^{-6}$. The trials at the last split of Theorem 1 have prices $1.2751498094058336$ and $1.2751498115461026$ rounded to the digits shown.
