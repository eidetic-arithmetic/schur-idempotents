# Verifying boxes on the lower fork cylinders

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

## The certificate

Use [the simultaneous continuation theorem and its coupled variant](fork-continuation.md#discounting-the-unknown-marks). A certificate record is an index into the lower cylinders, a binary word extending that cylinder and an integer $L$ specifying how much of a quadratic calculation to retain. A record refers to **all** continuations, including infinite ones. The integer has no effect on the graph. The [checker](fork-cover.py) builds its trial and preconditioners anew. We can accept them as dyadic constants whenever the tests pass. Newton, the two finite inverses and the trials from the threshold test are used to find such constants. Only the [earlier lower bounds](fork-prices.tex#L40-L75) are used as inequalities about the norm.

To check a single word with length parameter 36, for example, run in this directory
~~~sh
leancap-run env OPENBLAS_NUM_THREADS=1 python3 -B fork-cover.py \
  --word 00000000000001111110111101011001 --length 36
~~~
The executable uses Python with NumPy and builds [the moment calculation](fork-kernel.cpp) and [the remainder calculation](fork-major.cpp) with a C++17 compiler. The generated binary is local to a temporary directory. The controls for interval selection are zero-based, with the right endpoint excluded. The lower words are sorted by length and then lexicographically. In each tree, after checking prefix-freeness, an integer count of the extensions to length 70 proves coverage. There is no need to trust a search policy for which words were subdivided.

## The arrays and the trial

Let $m$ be the word length. The initial coordinate list is the price, the two arm variables in (4) of [the path calculation](fork-continuation.md#second-derivatives-using-three-ordered-tests), the $m$ pairs of log variables starting with edge 0, and the shunts $e$ on the ones of the word. Its length is $h=3+2m+\#\{\text{ones}\}$.
Number the following triples by $k=0,1,\ldots$. Triple $k$ consists of the two variables on edge $m+k$ and $e_{m+k+1}$. The matching output order before subtraction of $t$ is root column, tip column and edge, pairs of forward edge and next column, specified singleton prices, then triples of forward edge, next column and next singleton. Use
$$
 K=48,\quad N=K+140,\quad B=N+135,\quad D=23,\quad H=28.
$$
Counts $K,N,B$ here and below are **additional** to $m$. For the reference $x^*$ the last pair among the first $K$ triples continues constantly, and all optional shunts from triple $K$ on are zero. Masses, ratios and the price at the trial are binary64 constants. Logarithmic variables use their exact logarithms.

Use the coupled caps of Proposition 2 with $\alpha_i$ the stored number for $.265$ in triples $0,\ldots,15$ and zero elsewhere. Use $\beta_i=85$ from triple 6 onward if the trial price is at most the binary64 number for $1.27507418$, zero in every other case. We use (2) of Theorem 1. We take $t_0$ to be the stored number for $1.275074125585776$, still strictly below the common lower bound.

### Two finite models

In the first model fix the physical frequencies and use the full fork cut freely at column $m+B$. Use all initial outputs and the first $N$ triples. In the second model, kept for every subsequent triple, copy the last triple of outputs, translating the inputs from triple $K$ onwards by the same offset. Freeze all earlier inputs at the trial except the price. In particular there is always a physical past in this auxiliary computation. The cutoff and the input conventions concern the approximation to the price map. The equations at a fixed point will be those of the **uncut** fork.

Both computations use the same grid. Write $a=\log(5/4)$, $s_j=(5/4)^j$, $\mu_j=2a s_j/\pi$.
Keep indices through 174, starting at an index with $s_j<1.01\cdot10^{-17}p^*_{m+N}$. The implementation uses the square of the frequency to locate this index. A star denotes a trial parameter. We allow a shift $\delta$ of the grid, multiplying both $s_j$ and $\mu_j$ by $\exp\delta$. The zero shift is used for the value and the first derivative. Two other shifts are used to bound the second and higher terms.

Here and in the estimates below, for the tip use the collapsed endpoint at array position zero, followed by the root at position one. Its mass parameters are those of (4). The antisymmetric contribution in (4) is kept separately and has no quadrature error.

## Geometric checks

The method <code>conditions</code> checks the following bounds. Throughout, any bound extracted from a numerical check is rounded outwards in the text.

* The trial tip column and edge parameters before collapse are in $(.159,.601)$. All adjacent ratios on the ray stay between $.60$ and $1.35$ and all $d_i$ between $.62$ and $1.36$. From edge $m+K$ onward
$$
  .749<q_i<.7721,\qquad .849<d_i<.901.
$$
* All specified singleton masses are strictly positive throughout. The shunts $e_i$ at the trial are less than $.501$ with absolute changes less than $.016$. For the zero-frequency Green diagonal on the finite trial path put $r_i=p_i^* G_{ii}(0)$. The checker computes these by two series sweeps. They are less than 21. At $m+K$ the normalized resistance to ground on the left is less than $5.01$.
* In either finite model assign radii to the log column and edge changes and to the changes in $e_i$. Let $\ell$ bound all absolute log changes, also after subtracting the log change at **any** one column, and let $Z_i$ bound $|\Delta e_i|$. The two tests are
$$
 \ell<.151,\qquad \gamma=\ell+\sum_i r_i Z_i<.281.                   \tag{1}
$$
  To get $\ell$ add the bounds on both log arm displacements, all log ratio changes and the largest log $d$ change. For a translated computation use suffix maxima for each component from triple $K$ onwards. These suffice since the radii are constant after the stencils and the caps have both become constant. The checks on the actual ratios use $1-u\le\exp(-u)\le\exp u\le1/(1-u)$ for $0\le u<1$.

In particular for any real vector $v$,
$$
 \sum_i p_i^* Z_i |v_i|^2\le\left(\sum_i r_i Z_i\right)v^T L^* v,
$$
by the inverse diagonal inequality at each site. Thus the perturbed $L$ is at least $(e^{-\ell}-e^\ell\sum r_i Z_i)L^*>.53 L^*$. The normalized resistances at the perturbed sites are less than 47. At the cut $m+K$ one can restrict this comparison to the left portion **before** adding the local shunts, by extending test vectors constantly to the right in the trial inequality. The trial has no shunts from the cut onward. Consequently the normalized left resistance there is below 12. It stays below 12 in the actual infinite path by the recurrence below.

### Error from the two exteriors

Changing the incoming right load at a site by $\eta$ changes its value passed to the preceding site by at most $|\eta|$. Indeed the series map $P(w,a)=wa/(w+a)$ has derivative at most one in the second argument. At the free cutoff the omitted load is at most the first omitted edge mass. In units of the output site, or the nearer endpoint of a test edge, this costs at most $(.7721)^{135}$. For sites no earlier than $m+K$ use the ratio bound directly. For earlier ray sites use also $1.35^{118}(.7721)^{140}<1$ since $m\le70$. For the extra tip use $p_{m+K}^*<6$ and the tip bounds.

For a translated output first match all masses in the common segment by rescaling. The price integrals are invariant under this change of units. The normalized resistance $R_i=p_i/J_i$ of the input from the left, **before** adding the local shunts, obeys
$$
 R_{i+1}=q_i\left(\frac1{d_i}+\frac{R_i}{1+(e_i+(s/p_i)^2)R_i}\right).
$$
At the start both the actual and artificial left resistances belong to $[0,12]$ at every frequency. The step contracts by at most $.7721$ and the new resistance is at least $.749/.901$. By the time of the first tested endpoint the difference in incoming **conductances**, in local mass units, is bounded by $18(.7721)^{139}$. The cut on the right costs as before.

Normalize the site of a load change to mass one. Changing the load by at most $\epsilon$ at each frequency costs at most
$$
 \epsilon\,\frac2\pi\int_0^\infty (1+s^2)\min(47,s^{-2})^2\,ds
 <300\epsilon
$$
in any one price. This is the rank one resolvent identity. For an edge, the difference between the two entries of the response to injection at that endpoint is bounded by the diagonal there by the maximum principle. The diagonal is bounded by the grounding resistance and by the frequency shunt. The intermediate networks obey the same bounds, since adding the right load only decreases the inverse diagonal, and either left input alone gives the resistance bound on the common terminal segment. This proves an exterior allowance of $3\cdot10^{-12}$ per price.

## Shifting the quadrature grid

We give details to distinguish a change of scale in the integrals from one in a **finite sum**. For one price on a finite grounded path let $f(s)$ be the integrand before the measure. In addition to $f$ consider $\dot f$, its first derivative along any one of the log and shunt perturbations in (1), evaluated at the trial.

**Sector estimate.** For $\zeta=s e^{i\theta}$, $|\theta|<\pi/2$,
$$
 |f(\zeta)|\le\sec\theta\, f(s),\qquad
 |\dot f(\zeta)|\le 2\gamma \sec^2\theta\,f(s).                       \tag{2}
$$
For the first assertion, $f$ is a positive sum of multiples of $1/(\lambda+s^2)$ by the spectral theorem on $P^{1/2}LP^{1/2}$. For $A_s=L+s^2 P^{-1}$, $\|A_s^{1/2}G_\zeta A_s^{1/2}\|\le\sec\theta$ and
$\|A_s^{-1/2}\dot A_\zeta A_s^{-1/2}\|\le\gamma$ by (1). Here $P$ denotes the column mass diagonal. This proves the second assertion for the inverse prices by differentiating the resolvent.

For a column at $i$ put $U=\zeta^2/p_i$, $g=G_\zeta\delta_i$, $C(\zeta)=1-Ug_i$. With a dot for the directional derivative one has
$$
 p_i\dot f(\zeta)
  =-\dot{\log p_i}\, C(\zeta)^2+
       U g^T(\dot A_\zeta+\dot{\log p_i}\,U\delta_i\delta_i^T)g.
$$
The form between parentheses is bounded by $\gamma$ relative to $A_s-|U|\delta_i\delta_i^T$, by the same argument with this frequency shunt omitted. Also
$$
 |U|g^*(A_s-|U|\delta_i\delta_i^T)g\le\sec^2\theta\, C(s).
$$
Indeed, writing $\mathbb E$ for integration over the spectral measure at $\delta_i$, the left side equals
$$
 \mathbb E\,\frac{\lambda s^2}{|\lambda+\zeta^2|^2}
      +\operatorname{Var}\left(\frac{\zeta^2}{\lambda+\zeta^2}\right).
$$
Bound the variance by the mean squared distance to 1, and use $|\lambda+\zeta^2|\ge(\lambda+s^2)\cos\theta$. The result follows since $C(s)=\mathbb E[\lambda/(\lambda+s^2)]$. The first column term is controlled as well since $0<C(s)\le1$. This proves (2).

**Numerical consequences.** Write $Q(x,\delta)$ for the retained log sum at shift $\delta$, including its weights. For the infinite grid the Fourier coefficients at nonzero harmonics $k$ in the shift variable, with frequency $\omega=2\pi/a$, have bounds
$$
       36\, e^{-1.4\omega |k|}\int f(s)\,\frac{2\,ds}{\pi}.
$$
This holds for the price and for its first mass derivative. To see this integrate the periodized function over one period and move the log contour by $1.4$ toward exponential decrease, using (2). The elementary decay at both ends justifies the move. At the trial the resulting error for the price, and the bounds on its first two shift derivatives and the mixed mass-shift derivative, are each at most $10^{-12}$ times the integral, by summing the bound with $1$, $\omega |k|$ or $\omega^2 k^2$. The unshifted integral is constant in the shift. For the perturbed value alone use the first inequality of (2) at the perturbed masses.


Here are explicit bounds for truncating the sums. At a test at $i$ (left endpoint for an edge) put $p=p_i$. At both trial and perturbed values
$$
             f(s)\le100\min(1/p,p/s^2).
$$
For an edge use $1/w_i$ and $(p_i+p_{i+1})/s^2$, for a singleton the resistance bound and $p_i/s^2$, and for a column use $1/p_i$ and $L_{ii}/s^2$. The bounds on the arm include the factors from collapsing. Thus each integral is below 130. At the trial it is below 8, since the sum for a tested price after the tip corrections is checked below 1.8 and the errors below are less than $.001$ even with the crude bound of 130.

The contributions of the missing grid terms together are below $2\cdot10^{-14}$, using the geometric sum factor 4 beyond each retained endpoint. Here $p\le 8$, $s_{174}>7\cdot10^{16}$ and $p^*_{m+N}$ is no larger than any tested trial column mass by the same comparison as for the right cut. Allow $e^{.151}$ once each for the mass and grid perturbations. For derivatives at the trial apply Cauchy's estimate on the circle of radius $1/4$ in the complex log shift. There the modulus of a summand for either function in (2) is bounded by twice the unperturbed positive summand, by (2) and the spectral expansion. Thus even a factor 64 for the differentiated tails suffices. The sum of the Fourier bounds without differentiation costs less than $10^{-15}$ times the integral. In particular
$$
 |Q(x,\delta)-\text{integral at }x|<10^{-12},\qquad
 |Q_\delta|,\ |Q_{\delta\delta}|,\ |Q_{x\delta}[\Delta x]|< 2\cdot10^{-11}  \tag{3}
$$
for $|\delta|\le.151$ in the first estimate and at the unshifted trial in the others. In the mixed estimate the direction may also be restricted as below.

**Three evaluations of the same sum.** Use the value and linear term of $Q(x,0)$. For the remainder bound use the Taylor expansion of $Q(x,\delta)$ in the given direction with the linear shift
$\delta=\Delta\log p_i$. This makes the frequency shunt at the test site constant in its own mass units. For certain outputs we keep a quadratic term explicitly, restricting to a subset of directions by zeroing coordinates twice, before and after a linear change of variables. All restricted directions still satisfy (1), since the bounds are sums of absolute values. In the kept quadratic term use the shift $\delta'=\Delta\log p_{m+L}$ of the restricted direction instead. A simultaneous change of units for all masses and grid frequencies cancels **exactly** with the change in quadrature weights. Hence for this term we can use an unshifted grid and subtract $\delta'$ from the log displacement of every column and edge mass. No changes then remain beyond the retained sites.

The linear term omitted in this procedure is $(\partial_\delta Q)\delta$ (derivative times shift). The difference of quadratic terms on the restricted direction $v$ is
$$
 Q_{x\delta}[v](\delta_v-\delta')+
                  \tfrac12 Q_{\delta\delta}(\delta_v^2-(\delta')^2),
$$
where $\delta_v$ is the test shift on that direction. The exterior, quadrature and change-of-shift errors combined are below $3\cdot10^{-11}$ per price. This argument requires no smallness estimate on a third derivative of the true infinite-path integrals.

## Finite verification of infinitely many rows

Write $c=h+3(K-D)$. Use zero-based array offsets, so the fixed columns are $[0,c)$, including the first $K-D$ triples. The two matrices $T,W$ in Theorem 1 are made by the procedure <code>repeat</code>. They begin with dense arrays on the initial segment and $K+H$ triples. Use the rows up to and including triple $K-1$, extended by zeros to the right. For each $r>0$ repeat that last triple, keeping the fixed columns and moving the remaining columns right by $r$ triples. This rule preserves the two block forms of Theorem 1, including the identity on the optional shunts. The price row of $T$ has zero entries outside the fixed columns.

The matrices are generated by the construction after Theorem 1. In the extra triangular change use the set $I=[a,h)$ of specified shunts in the last nine **sites** of the word. In these columns $T_{s,I}$ is the block of identity columns with a response added outside $I$. All maps have uniformly bounded absolute row sums. The code tests bounds of 12 for $T$, 5000 for $W$ and 60 for the stored price derivative $J$, including the $-1$ column.

### Injectivity

In the spine, deleting optional coordinates, denote $W_{ss}$ by $V$. Define $X=T_{s,I}$. Form $A$ by adding $XV_{I,:}$ to $V$, then dividing rows $I$ by 2. Thus $A_{I,:}=V_{I,:}$ and $\ker V\subseteq\ker A$. We show $\|jA-1\|_{\infty\to\infty}<1$ for a certain bounded operator $j$. Here we can use the **stored** derivative as dyadic data, with no accuracy requirement.

Use the spine submatrix of $J$ for $j$, with the extension described for the second finite model. For the first $N$ triples and the initial rows the finite matrix product is complete, using $B$ triples in the intermediate dimension and $B+H$ in the final one. Also test two extra rows, namely the last spine pair with columns before triple $K$ zeroed except for the price column. Subtract the identity at the position of that last pair. The desired later defects would be obtained by moving the columns from triple $K-D$ onward, **except** that the following contribution to those columns stays fixed:
$$
   (j_{\rm extra,\ne 0} X_{\ne 0,:}) A_{I,\rm late}
                          - A_{0,\rm late}.
$$
Here late denotes columns from triple $K-D$ on, the index 0 is the price, and its coefficient is exactly $-1$. Indeed the extra rows sample only repeated rows of $V$ apart from row zero. In those rows the added $X$ coefficients are constant. Thus adding twice the maximum absolute row sum of this displayed matrix to the largest tested defect suffices, by paying separately for its original and displaced positions. The checker requires the total below $.5$. This proves injectivity, with room for arithmetic error.

### Linear terms in the box test

Here $J$ denotes the unshifted derivative of the finite model. The constant term is $W$ applied to the trial residuals, with the last triple of residuals repeated. To form $WJT$ through $N+D$ triples we need $N+D+H$ triples of $JT$. Compute $JT$ through the first $N$ triples, then use the last output triple of $J$ with inputs before triple $K$ zeroed except for the price. Multiply this by $T$ and shift the result as in <code>repeat</code>. This time the price row of $T$ contributes **only** in fixed columns. We need $B+D+H$ triples of rows of $T$, hence $B+D+2H$ triples of input columns. In the optional output rows add $\beta_i$ times row zero of $T$, as in (2) of Theorem 1, together with the constant $\beta_i(t^*-t_0)$.

At triple $N+D-1$ of $W$ the moving part first starts at triple $N$. From this row on the moving part therefore samples only the second model for $JT$. Its contribution in fixed columns is constant and the others translate. The fixed part of $W$ always samples the first $c$ rows of $JT$. Its contribution beyond the fixed columns is the matrix <code>tail</code>. Subtract this matrix before translating and pay for it separately by absolute values, at its **actual** locations. This also bounds any contribution of the fixed rows to a moving diagonal.

Subtract the identity on spine rows. For an optional row take minus its own coefficient as $k_i$ and remove that diagonal, requiring $.15<k_i<.4$ in the calculation. Write $u^*$ for the trial coupled coordinates of Proposition 2. Use the radii
$$
      r_i=R_i\quad(i\in s),\qquad
      r_i=\max(u_i^*, E_i-u_i^*)+10^{-14}\quad(i\in o).
$$
The extra term covers rounding of $u^*$. Thus $r_i+\alpha_i r_{i+1}$ bounds the original optional displacement. On the upper face the diagonal in original coordinates is exchanged for $-k_i E_i+k_i u_i^*$, adding $k_i\alpha_i\cdots\alpha_{j-1}$ to each later optional coefficient $j$. For a resulting coefficient $b$ use $b_+ E_j-b e_j^*$. Use absolute values on all other displacements, and on the entire spine residual after it is formed. On the last triple and all its copies one may instead use $b_+ E_j+(-b)_+ e_j^*$ and take the two suffix maxima separately. Use suffix maxima also for all moving radii. These maxima suffice for the infinite tail, since the caps repeat starting at triple $K-1$, the shunt trials vanish after that triple, and the couplings have already ended. The same bounds apply to the preconditioned remainders, using the bound for a translated output on every copy of that output.

### The retained quadratic terms

Put $m_0=h+3L$. Before applying $W$ keep the first $m_0$ outputs. Keep the first $m_0$ components after applying $T$, setting all other displacements to zero. Before applying $T$ use $u-u^*$ in the optional columns, substituting
$\Delta e_i=\Delta u_i-\alpha_i\Delta u_{i+1}$. Retain as independent directions

* the last ten spine pairs in the word and all specified shunts,
* all entries of the first ten triples,
* the optional coordinate only in triples $10,\ldots,L+2$.

These selections are the arrays <code>sub</code> (physical test order) and <code>sel</code> (input direction order). All omissions will be covered by the remainder computation. In forming the quadratic term use the common shift $\delta'$ in (3). Thus no derivative from masses after $m+L$ is needed, even though the price uses the entire finite path.

Use (4)–(6) and the quadratic rules of [the ordered tests lemma](fork-continuation.md#second-derivatives-using-three-ordered-tests). The routine <code>chain</code> uses two sweeps returning admittances from the left and right. If $F_i$ is the admittance on site $i$ including the right input and both local shunts but excluding the left input, put $\tau_i=w_{i-1}/(w_{i-1}+F_i)$. Beyond the support of a test the potentials propagate to the right by factors $\tau_i$. Pairing at an edge uses the difference, hence $1-\tau_i=F_i/(w_{i-1}+F_i)$ multiplying the left endpoint potential. For injection across that same edge use the two-by-two inverse in Lemma 3. The absolute potential on its right endpoint is
$$
 \frac{y}{F_i+w_{i-1}y},\qquad y=\frac{F_{\rm left}}{w_{i-1}+F_{\rm left}},
$$
where $F_{\rm left}$ is the analogous left load on the other endpoint. This gives the three sequences <code>v0,v1,v2</code> for calculating squared pairings with all later tests.

Before division by the output mass the first coefficient matrix is symmetric. Save its negative **at each frequency** on the retained upper triangle, with the special column diagonal instead storing the pure column quadratic coefficient times its mass. Multiply this array transposed by the middle factors
$$
             -U_iG_{ii},\qquad p_i G_{ii},\qquad w_i B_{aa}-1
$$
in column, singleton and edge order. For the last factor use the negative ratio at the end of Lemma 3. This supplies all ordered triples. The routine <code>unfold</code> restores the endpoint edge correction, uses the separate pure column sum and applies the chain rules. For example the $\ell_i\Delta e_i$ contribution is implemented by adding half the singleton linear coefficient in each of two symmetric locations before the change of inputs, then correcting the pure log-column term by $-e_i/2$ times that same linear coefficient. This yields $e_i\ell_i^2/2+\ell_i\Delta e_i$ after substitution. The routine <code>tensor</code> forms both input products, including the subtraction of the common shift, and adds the arm terms of (4).

Apply $W$ before taking absolute values, then multiply each resulting coefficient by the two input radii. Rows through $\max(K,L+D)$ triples suffice. In the last triple the moving columns of $W$ have passed the retained outputs so the same bound applies to all later triples.

## Nonlinear error bounds

### Local units

We describe [the remainder program](fork-major.cpp). For each test let $k$ be its site, taking the left endpoint of a test edge. Use $s\exp(\Delta\log p_k)$ as physical frequency. In a step from $j$ into a neighbor $i$ put
$$
 b=\Delta\log(p_j/p_i),\quad
 \theta_i=2(\Delta\log p_k-\Delta\log p_i),\quad
 D_{ji}=p_j^*/p_i^*.
$$
If $Y_j$ is the incoming admittance in units of the local column mass at $j$, the load and connecting edge in units at $i$ are
$$
 F=D_{ji}e^b(Y_j+e_j^*+\Delta e_j)+
       \frac{s^2}{p_i^*p_j^*}e^{\theta_i-b},
 \qquad W=\frac{w_{\min(i,j)}^*}{p_i^*}
                    \exp\big(\Delta\log(w_{\min(i,j)}/p_i)\big).
$$
The new incoming admittance is $P(W,F)=WF/(W+F)$. Start with zero on the two ends. At $i=k$ write $Z$ for the input from the left plus $e_k^*+\Delta e_k+\xi$, $\xi=s^2/(p_k^*)^2$, and use $F,W$ from the right. Compute
$$
            g=1/(Z+P(W,F)),\qquad a=1/(W+P(Z,F)).
$$
The three price summands are $(1-\xi g,g,a)$ times $\mu/p_k^*$. All these formulas apply also at the extra endpoint after collapse. The test edge immediately after the last tested column is computed and discarded.

For each input to this recursion the linear form is split into retained and lost parts by the two restrictions above. In particular losing a raw coordinate after $T$ loses all its contributions. The computation tracks fourteen retained directions with their signs, namely the first eleven coupled shunts and the last three initial coordinates. All linear forms include their input radii. The absolute sum of other retained directions goes into a scalar bound <code>u</code>, and the sum for the lost ones into <code>r</code>. Adding or subtracting forms adds both bounds. The computed total uses the sum of absolute values in the fourteen directions plus these bounds.

### Remainder rules

For a scalar expression $x=x_0+x_1+x_2+\cdots$ track its constant, the linear form just described and three nonnegative bounds
$$
 C_x\ge |x_2|,\qquad H_x\ge |x-x_0-x_1-x_2|,\qquad
 L_x\ge |x_2-(x_2)_{\rm retained}|.
$$
Subscripts denote homogeneous degrees. For $L$ retain both input factors or neither, discarding any product with at least one lost factor. We also bound the fully retained linear and quadratic terms by the same bounds as for the full terms. These rules follow by taking absolute sums, with cancellation allowed in the fourteen retained linear channels. Write $B_x$ for the total linear bound and $R_x$ for its lost part.

For addition add bounds. For $a e^y$, $y$ linear and $a\ge0$, use $t=B_y$ and
$$
        C=at^2/2,\qquad H=Ct/(3-t),\qquad L=at R_y.
$$
For $x e^y$ use $m=t/(1-t/2)$ and
$$
\begin{aligned}
 C&=C_x+B_x t+x_0t^2/2,\\
 H&=H_x+(H_x+C_x)m+B_x mt/2+x_0t^3/(6-2t),\\
 L&=L_x+R_x t+(B_x+x_0 t)R_y .
\end{aligned}
$$
These bounds use the exponential series, with the tail after each displayed order dominated by a geometric series. All exponential arguments in these estimates have bounds below 1 by (1), also with the cumulative shift bounds below. Scaling by positive constants acts on all terms.

For series put $a=x_0+y_0$, $u=x_0/a$, $v=y_0/a$. With $X=x-x_0$, $Y=y-y_0$,
$$
 P(x,y)=P(x_0,y_0)+v^2 X+u^2Y-
                  \frac{(vX-uY)^2}{a+X+Y}.                            \tag{4}
$$
Keep the linear terms with signs. Beyond the terms propagated with $v^2,u^2$, take
$$
\begin{aligned}
 b&=B_{vx-uy},\qquad z=v(C_x+H_x)+u(C_y+H_y),\\
 k&=B_{x+y}+C_x+H_x+C_y+H_y,\\
 C_{\rm add}&=b^2/a,\qquad
 H_{\rm add}=\frac{(2b+z)z+k C_{\rm add}}{a-k_{\max}},\qquad
 L_{\rm add}=2b R_{vx-uy}/a .
\end{aligned}
$$
Here $k_{\max}$ bounds $k$ and the program checks $k_{\max}/a<.65$ up to rounding. Subtract the homogeneous quadratic term in (4), changing the numerator and then the denominator, to obtain the $H$ estimate. The $L$ estimate uses the difference of squares. For $1/x$ use
$1/x=1/x_0-X/x_0^2+X^2/(x_0^2 x)$ with the same three additions for $b=B_x$, $z=C_x+H_x$, $k=b+z$, $a=x_0$, lost part $R_x$, and divide all three final bounds by $x_0^2$.

### Sharing the sweeps

A sweep with $\theta_i$ left as an additional linear variable serves all the central sites beyond it. The extra linear term is $g\theta_i$. Carry $C,H$ as polynomials with nonnegative coefficients in $r$, an upper bound on the size of $\theta_i$. Carry $L$ as
$L_0(r)+r_{\rm lost}L_1(r)$ where $r_{\rm lost}$ bounds its lost part. Thus the magnitude polynomial for the first variation is $B+|g|r$, and its lost magnitude is $R+|g|r_{\rm lost}$. Substitution in the displayed rules gives the routines <code>e0,mul0,ser0</code>. Products above degree three are bounded using $r^j\le r^3\rho^{j-3}$ for $j>3$ on $[0,\rho]$. In particular use $k(\rho)$ in the denominator of (4).

In passing from $j$ to $i$ substitute $\theta_j=\theta_i-2b$. Add the signed form $-2gb$ in the first variation. Translate all bound polynomials by $2B_b$ and add $2R_b$ times the translated $L_1$ to $L_0$. An upper radius $\rho$ at each step is twice the sum of bounds on the log ratios on the way to the furthest possible test site, leftwards for the right input and rightwards for the left input. Thus translation stays within the preceding radius. At a central site evaluate at zero. For the right input to the **neighbor** of the central site, first translate once more, by the intervening ratio. This explains the extra <code>step</code> when saving <code>R[j]</code>.

For the second finite model, <code>remote</code> uses only absolute scalar input bounds, with suffix maxima after freezing the early coordinates. At a final tested site $t$, the edge price uses site $t-1$ as its center. On the left of this edge sum the frequency displacements from the more distant center $t$, and on the right from $t-1$. In particular the shifts on the right include twice the bound on the ratio across the tested edge. This single pair of sweeps suffices for both centers.

Finally include $H+L$ in the error for a retained price, $H+C$ for any other. In (4) of the arm calculation also allow the entire quadratic and higher terms of each antisymmetric exponential, by multiplying its constant by $t^2$, where $t$ bounds half the change of log edge-to-column ratio on the tip. This covers the omitted terms even though part of its quadratic has already been used. Sum these errors over the quadrature, then apply $|W|$.

## Arithmetic

Here are error details for the checker. Use IEEE round-to-nearest binary64, with $u=2^{-53}$, conventional dot products (any order, with or without fused multiply-add) and extended precision of at least 64 significand bits for the one cumulative product. No fast-math assumptions are needed. The program uses double square roots for the arm ratios raised to the power $.5$ (error at most $4u$ including the division suffices). In the trial generator arbitrary errors are harmless subject to the final tests. In the verification only the **last** <code>one</code> call with <code>coarse=False</code> and the preconditions in <code>conditions</code> matter. The choice of $R$ is dyadic input, as are the nonzero entries of the two initial matrices. The fixed-coordinate zeros and the two triangular forms are exact by construction.

All counts below are per coefficient path, with errors of signed sums charged to the corresponding **sum of absolute contributions**. We use $n u/(1-nu)$ for $n$ roundings, by expansion of a product of factors in $[1-u,1+u]$. Thus up to 1650 terms in a dot product cost less than $2\cdot10^{-13}$ times the sum of magnitudes, since each product is formed once and has at most 1649 subsequent additions. There are fewer than 410 mass positions, 810 frequencies and 340 tests in the quadratic tensor. Where a large array is flattened, count its actual reduction length. In particular the last quadratic reduction is nonnegative and costs less than $2\cdot10^{-11}$ relatively even at $340^2$ terms.

### Positive sweeps and transmission factors

The column masses have relative errors below $2u$ by the extended product and conversion, and the edge and ground masses below $4u$. The squared frequencies and weights have relative errors below $2u$. The 55-digit calculation uses powers of $5/4$ with integer exponents up to 630 in modulus, its logarithm, and a value of $\pi$ correct to 52 decimal places. Even $10^4$ roundings at relative error $10^{-52}$ suffice before conversion. The endpoint test on the squared frequencies has the slack used above.

In the physical computation of <code>chain</code>, the relative error of each positive input or effective conductance in a sweep is below $7\cdot10^{-13}$. For details, write $F_i=z_i+U_i+P(w_i,F_{i+1})$ as above and let $d_i=|\log(\widehat F_i/F_i)|$ for the computed value. At each step, given $\widehat F_{i+1}$, allow $14u$ log error including all input errors **except** that of $\widehat F_{i+1}$. Indeed $U_i$ uses a division, the two shunts a sum, the series term a sum, reciprocal and two products, and there is a final addition. Positive sums and series propagate the larger of the two input log errors by monotonicity and homogeneity. This already gives $d_i\le 410\cdot14u$. The same works in the other direction and at zero frequency for the geometry tests, with exact zero branches until the first shunt.

For a product of transmission factors we need a more precise argument. Put $a_i$ equal to the mean log derivative of $P(w_{i-1},F_i)$ in $F_i$ along the log interval joining $F_i$ to $\widehat F_i$, keeping $w_{i-1}$ exact. Thus $0\le a_i\le1$ and
$$
 d_i\le14u+a_{i+1}d_{i+1},\qquad
 \left|\log\frac{\tau_i(\widehat F_i)}{\tau_i(F_i)}\right|
       =(1-a_i)d_i .
$$
The equality uses $P(w,F)=F\tau(F)$. Summing gives $\sum_{i\ge1}(1-a_i)d_i\le410\cdot14u$. Including the edge input and the operations computing $\tau_i$ costs another $8u$ per site. Hence **any** product along a path has log error below $1.1\cdot10^{-12}$, before squaring and accumulation of the products.

The endpoint factors $G_{ii},1-\tau_i$, the effective resistance across one edge and the left counterparts have relative error below $8\cdot10^{-13}$. For the absolute potential with numerator $y$, the product $(1-U_iG_{ii})$ computed by positive terms and the three middle factors, $2\cdot10^{-12}$ suffices. For example the quotient with numerator $y$ propagates at most the sum of the log errors of $y$, the opposite load and the edge. Thus a moment path including the middle factor costs below $1.1\cdot10^{-11}$ relatively. It has at most one squared starting response, one squared transmission product, one squared terminal factor, one middle factor and the scalar mass and weight factors. The starting response may require the larger endpoint error above, but the terminal factor only the smaller one. This count includes at most 410 squarings and multiplications of the transmission factors along the path, a reduction over frequencies and fewer than 50 other rounded operations. For the special pure column factor involving $1-2U_iG_{ii}$ count its two summands separately.

A cutoff of propagation in <code>chain</code> loses less than $10^{-40}$ per first coefficient or ordered moment after division by a tested mass. Indeed the propagated numbers are below $10^{-82}$ before a discarded step. In that step $U_j\tau_j^2\le w_{j-1}/4$, and the other multipliers $p_j,w_j(1-\tau_{j+1})^2$ are below 7. Further transmissions are at most one. Allow 810 terms, a middle factor below 22, and tested masses above $5\cdot10^{-36}$ by the terminal and early mass checks. This also covers reflection, since the comparison holds before division. These losses remain below $10^{-26}$ on a full row after the changes of coordinates.

### Roundoff before taking absolute values

We first control the price coefficients and their evaluation on directions in the box. Use the exact substitution $T$ on the coupled coordinates. For each physical test let $v_b,D_b,m_b,B_{ab}$ have the meanings in Lemma 3. Bound the absolute changes in log masses and in $\Delta z_i/p_i$ to first order by $\nu_b$. These are obtained by taking absolute values after substituting the coupled coordinates in $T$, then summing the contributions of the raw input coordinates without exploiting any cancellation between those coordinates. In the quadratic calculation use log changes after subtracting the common column displacement. A difference of two cumulative log-column sums uses only the intervening ratios. In particular
$$
 \nu_{p_i},\nu_{w_i}\le\ell,\qquad
 \nu_{z_i}=e_i^*\nu_{p_i}+Z_i
$$
can be used. This convention also bounds sums before cancellation in the two dense input products in <code>tensor</code>, since the coefficient matrix prior to multiplying by the restricted $T$ is formed with exact $0,\pm 1,\pm1/2$ entries for the logs.

At a single frequency set $d_b=|D_b|\nu_b$ and $A=L+s^2P^{-1}$. Then
$$
                  \sum_b d_b v_b v_b^T\le\gamma A.
$$
If output $a$ is a column, exclude its own log input $a$ on the left and remove the corresponding frequency shunt from $A$ on the right. This still holds. Thus for the first coefficients
$$
        \sum_b |J_{ab}|\nu_b\le 2\gamma f_a .
$$
Indeed for inverse prices the factor $\gamma$ suffices, by testing on $Gv_a$. For column prices use $U_i(G_{ii}-U_iG_{ii}^2)\le 1-U_iG_{ii}$ and allow $\ell f_a$ for the diagonal.

For the primary triple term, with the same exclusion from both input indices at a column output, take
$$
 M_{bc}=\sqrt{d_bd_c}\,B_{bc},\qquad
       h_b=\sqrt{d_b}\,|B_{ab}|.
$$
Now $0\le M\le\gamma I$ since its nonzero spectrum is that of the corresponding congruence by $A^{-1/2}$. Thus the matrix of absolute values has operator norm at most the Frobenius norm $\sqrt{340}\,\gamma$. Consequently the absolute sum of primary terms weighted by $\nu_b\nu_c$ is bounded by
$$
      \frac{|D_a|}{m_a}h^T |M| h
                     \le \sqrt{340}\,\gamma^2 f_a .
$$
In this display $|M|$ is entrywise. The estimate uses the value with the correct middle factor of Lemma 3, which has constant sign at each frequency. In particular an intervening edge does not require subtracting two large numbers to evaluate its factor.

Here are explicit additional allowances before cancellation. Measure the first four in units of $\ell\sum_b |J_{ab}|\nu_b$.
* A repeated output column in a mixed primary term costs at most 2, using $U_iG_{ii}\le1$.
* Replacing an endpoint edge factor by the corrected middle factor and restoring it costs at most 6 extra, bounding the cases $a=b$, $a=c$ and $b=c$ separately and paying twice.
* The repeated-column subtractions and half-diagonal input corrections cost at most 4 in total, excluding the pure column diagonal.
* The two mixed terms from $z=pe$ and the pure log correction cost at most 2 since $e_i^*\nu_{p_i}\le\nu_{z_i}$.

For the pure column diagonal count $3\ell^2 f_a$, including the two parts of its special factor and the two half corrections. Thus $40\gamma^2 f_a$ suffices for all quadratic coefficient paths, by $\ell\le.151,\ \gamma\le.281$ **with the upper bounds** $.151,.281$ substituted on both sides of this numerical comparison. The tip coefficient $1/4$ scales these bounds as well. The checked price after the tip corrections is below $1.801$. The explicit antisymmetric term has weighted first and second coefficients bounded by its constant times $\ell$ and $\ell^2/2$. In particular the integrated pre-cancellation sums per output are below $1.1$ for first coefficients and $6$ for quadratic ones.

For the physical coefficients, the ratio-coordinate sums, moment matrix, endpoint corrections, the two dense input products and their permutations, allow $2\cdot10^{-11}$ times those pre-cancellation bounds. Besides the positive sweep estimates this allows more than 20 dot products or reductions of length 1650 along any path. For the coupled substitution the difference $T_{ij}-\alpha_{j-1}T_{i,j-1}$ is formed with error at most $3u(|T_{ij}|+\alpha_{j-1}|T_{i,j-1}|)$. Its total effect on a single raw direction radius is below $10^{-15}$ using $\|T\|_\infty<13$ and radii below $.013$. The optional block of this substitution is exact. Thus only the log variables need this extra allowance when evaluating the retained quadratic. To bound the resulting difference, put $\epsilon=2\cdot10^{-12}$ and enlarge each raw log radius by $10^{-15}/\epsilon$. This increases $\ell$ by less than $.21$ and does not change $Z$. The absolute pre-cancellation sum on the enlarged radii is below $52(.50)^2(1.801)$, by the preceding computation using $\ell\le\gamma$. Multiplying it by $\epsilon$ bounds the change in the quadratic term on the original radii, by expanding in powers of the errors and noting that each changed product contains at least one. This is less than $5\cdot10^{-11}$ per output.

### Matrix products and final tests

For injectivity $j$ is fixed data and $\|A\|_\infty<7\cdot10^4$, so the absolute row error of the test on $jA$ including the spill correction is below $.001$. Indeed the two products and a row sum, also in the correction with its extra factor two, cost less than $10^{-11}\cdot61\cdot7\cdot10^4$ in total. The checks of 12, 5000 and 60 on the dyadic data allow bounds 13, 5001 and 61 respectively, throughout.

Write $P_i=\sum_j |W_{ij}|$, so $P_i\ge1$ in the optional rows. There are three kinds of costs after computing the physical coefficients.

1. For the multiplication of $J$ by $T$ and $W$ allow $2\cdot10^{-11} P_i$. Indeed the two products and the two corresponding products for the fixed part, including separate use of the latter in the last three rows, cost at most $6\cdot2\cdot10^{-13}\cdot61\cdot13\cdot .016 P_i$, evaluating their errors on the actual displacement ($.013$ before the optional substitution, $.016$ after it, using $R,E,u^*<.012$). In the fixed part the first product can be shared. The $\beta$ term, subtraction of the fixed part, subtraction of identity and rounding to stored coefficients together require less than $10^{-12}(1+P_i)$ since $\beta\le85$. The removed diagonal $-k_i$ can now be taken as the stored dyadic coefficient. Use the absolute errors of the price derivatives estimated above on the actual displacement **before** any of these multiplications. This avoids requiring any cancellation between distinct box faces.
2. For the quadratic, after including the product with $W$ and the final reduction, allow a further $2.5\cdot10^{-11}P_i$. The number of independent directions retained is at most $20+59+30+35=144$ since the first eleven bits are zero. Thus even the final reduction costs less than $3\cdot10^{-12}$ times the absolute sum, which is below $6.1P_i$. For the value at the trial including the price column and the constant discount term allow $2.3\cdot10^{-11}P_i+10^{-13}$, by the positive sweep bound, the row product and $|t^*-t_0|<.00011$.
3. In evaluating the stored linear bounds, allow $3\cdot10^{-11}P_i+10^{-11}$. Here is a count including the last moving row. With diagonal removed, the sum of magnitudes of the coefficients including the separately estimated fixed part is bounded by
$$
      1+\left(3\cdot61\cdot13+85\cdot13+2\right)P_i .
$$
The extra unit terms cover the diagonal corrections and rounding. For any one coefficient use $.026$ for the sum of radii or of cap and trial displacement charged in signed products. Thus the reductions at $2\cdot10^{-13}$ cost less than $1.9\cdot10^{-11}(1+P_i)$, with the term independent of $P_i$ in fact less than $10^{-14}$. The coupled trial and the upper-face corrections require at most 16 successive steps with $\alpha<.266$. Even $10^{-12}$ relative error in the small integer powers costs less than $10^{-13}$ on a row by summing the geometric series. The other additions, multiplications, extrema and one division by $k_i$ use fewer than 100 scalar operations per path, for an additional cost below $4\cdot10^{-12}(1+P_i)$ **in residual units**, including addition of the positive error bounds. For this last assertion the remainder bound after applying $|W|$ can be taken below $120(1+P_i)$ on a successful test. Indeed all its terms are positive and the sum of magnitudes of possible negative offsets in the test is bounded by the preceding coefficient estimate times $.026$, plus the trial, discount and diagonal terms. Use this bound first on the stored positive sum, then the relative summation error to transfer it to exact arithmetic.

Combining the allowances, in units of $10^{-11}P_i$, gives at most
$$
   3+2.2+12+5+2+2.5+2.3+3+.5<40.
$$
The first term covers both exteriors and all quadrature errors. The second and third cover the two derivative orders, and the fourth the coupling in the quadratic calculation. The last $.5$ includes rounding in positive reductions outside the remainder program and the extra $10^{-12}P_i$ in item 1. The errors independent of $P_i$ are below $10^{-10}$. Thus the program uses
$$
       \sum_j |W_{ij}|(r^{\rm rem}_j+4\cdot10^{-10})+10^{-9}
$$
for the nonlinear errors and the combined allowances. Here $r^{\rm rem}$ includes the inflations below. Requiring the returned bounds plus $2\cdot10^{-10}$ below all caps gives strict inequalities, including in the case of a nonpositive optional bound clipped to zero after division.

### Arithmetic in the remainder sweeps

The input radii here include the coupling substitution. The two bounds on the untracked linear inputs each receive $10^{-12}$ in addition to relative padding. This covers the rounding of all tracked coefficients in that input, the absolute sum over the rest, subtraction in the retained untracked bound and conversion to local units. Indeed the raw bounds use dot products on nonnegative data of row sum below 16 and radii below $.013$. Even six such dot product errors and 100 further scalar roundings at this scale cost less than $4\cdot10^{-13}$ altogether. The same argument justifies adding $10^{-12}$ to the raw bounds for the geometry checks. The reverse computation of $u^*$ costs less than $10^{-15}$ since $\alpha<.266$, each value is below $.013$ and there are at most sixteen steps. The other geometry and band checks allow more than $10^{-10}$ slack on the comparisons used here, by the indicated outward relaxations and the extra $10^{-12}$ in the inputs to the sums. For positivity of a specified mark use its separate $10^{-9}$ test.

In the normalized sweeps the constant terms are positive sums and series operations, using only the ratios of neighboring masses and the two-site frequency factors. A local step adds less than $40u$ to their log error. Indeed each such factor introduces at most $10u$, the additions and products of the load at most $5u$ beyond the input errors, and the series at most $5u$ more. Thus the local constants and their reciprocals and complementary fractions have relative error below $2.5\cdot10^{-12}$. The extra shift derivative $g$ is nonnegative. It propagates by a positive sum, a mass ratio and the square of the series fraction $u$ at each step, starting anew also at each frequency term. Its relative error is below $3\cdot10^{-9}$ by multiplying at most 410 such factors, including any additions. In the differenced derivative the edge has shift derivative zero, so this comparison also applies to the magnitude of the shift coefficient there.

Use the following induction in <code>fork-major.cpp</code>.

* The tracked linear coefficients have a combined absolute error covered by the scalar retained radius, which also includes any untracked retained terms. The lost radius bounds all lost terms. The procedure <code>protect</code> charges $10^{-8}$ times the sum of the weighted operand magnitudes and then rounds the two scalar bounds up by a factor $1+2\cdot10^{-7}$ and an absolute addition. This covers the local scalar and coefficient errors, since every such combination uses at most one shift derivative, four constant factors, and 100 roundings per path. A local reduction of 16 coordinates uses the factor $1+10^{-9}$. The initial change of the edge multiplier from left to right mass units also uses the charge on both inputs. The cumulative shift ranges use $2.000001$ instead of 2 when accumulating, and in the remote computation the initial radii and the shifts use additional factors of $1+10^{-6}$ and $1+10^{-8}$ respectively.
* The nonnegative bounds can be verified at **every** radius in the indicated range. Given already valid inputs, treat the stored positive bounds as exact upper inputs. Each new sum, product with an exponential, translation, connection or reciprocal pads the result by $1+2\cdot10^{-7}$ and adds $10^{-240}$. Within one such operation no positive path uses more than four occurrences of a shift derivative, twenty other constant factors or 300 elementary operations. For instance the cubic in the connection uses $k$ times a square, or $z$ times $2b+z$, with the common positive denominator. By the preceding linear estimate it suffices to cover the local errors in aggregating the magnitudes, the shift coefficients, and the constants. For the denominator, $k_{\max}$ uses at most one shift coefficient per path so its local relative allowance is below $5\cdot10^{-9}$. The ratio check at $.65$ leaves $a-k_{\max}>.349a$, giving relative error below $2\cdot10^{-8}$ for the reciprocal computed from the bound. The geometric tail denominators for the small exponentials have still more room. Thus $10^{-7}$ suffices for each of these operations before padding. The induction compares against the same stored upper inputs, so there is no accumulation of downward errors in the bounds.
* The final quadrature sums and their combinations with the antisymmetric estimate use a further factor $1+10^{-6}$. They use positive contributions only, with fewer than 2000 terms per sum and constant errors covered above. The row reductions with $|W|$ preserve the upper estimates with this padding.

For clarity, tiny products in these estimates can also be treated with absolute error. Use $10^{-306}$ in addition to relative error for a basic arithmetic operation. The squared frequencies are between $10^{-106}$ and $10^{34}$ by the bracket on the first node and the last mass test. Site and edge masses are between $10^{-55}$ and 7, and positive ground ratios exceed $10^{-10}$ (the trial optional ones are at least $10^{-6}$ until the imposed zeros). In the physical sweeps each shunt from frequency lies between $10^{-108}$ and $10^{89}$, so even the sums and products forming the two-site load and the squared propagation factors stay within normal range. In particular every squared transmission is above $10^{-292}$. The exterior-pair accumulation can underflow in a long path. A propagated absolute error is multiplied by at most $10^{90}$ on the terminal pairing, then by at most $10^{36}$ on division by the output mass, with the middle factor at most 22. Even allowing $10^{25}$ further for counts and matrix factors leaves less than $10^{-140}$. In the tensor products the division by an output mass is done once from a mass-weighted moment, and the row bounds above apply thereafter.

In local units the two-site frequency term is between $10^{-109}$ and $10^{144}$, edge and adjacent mass ratios between $.01$ and 30. Every sweep fraction is computed with its own numerator. The derivative $g$ has a direct positive contribution at any nonempty series step, namely the two-site frequency term times the square of the edge fraction. This exceeds $10^{-155}$ by splitting the term at 1000, since the other load from that neighbor before connection is at most $30(30+1)$. Thus summing any propagated subnormal errors in $g$ is harmless. The local reciprocal or series denominator at zero displacement exceeds $.01$ by the incident edge or the resistance estimate ($Z+F\ge Z+P(W,F)$). Underflow in the remaining bounds is local to one padding operation. In (4), at the radius under consideration $k/a<.651$, and $b/a<10^5$ suffices. Indeed at a branch the edge linear bound is at most the edge constant and the other linear bound is at most this bound plus $k$ by the triangle inequality. The outgoing linear bound is then below three times the edge constant. At the central edge connection the first load has this last bound plus the local shunt radius, and one can again use the sum bound $k$ for the other load. These arguments apply also to the separate absolute channels of the computed bounds. In particular, errors in $b,z$ when forming the numerator in (4) are multiplied by less than $10^6$ after division, and an error in $b^2/a$ has multiplier at most $k/(a-k_{\max})<2$. This argument on evaluated polynomials applies to folded products as well, with the bound at the upper radius for the terms folded to degree three. The remaining factors in a local operation are at most 100, or are explicit constant terms multiplying input data directly. Thus a local underflow contribution below $10^{-260}$ is covered by the absolute padding. For the final unpadded positive summations, including the column factor $\xi$, even the crude multiplier $10^{144}\cdot10^{56}\cdot10^{18}$ on an elementary underflow error leaves less than $10^{-80}$. Infinite or indeterminate results are excluded by the pole, finiteness and final inclusion tests.

## From the geometry checks to translated rigidity

The fixed point will have $t_*<t\le M$ by the [fork bounds](fork-boxes.md#effect-on-the-rank-question), and $|t-t^*|<.0000021$ by the price radius. In the equation $T(\sqrt{q_t})=t$ use the decreasing branch of [the Lambert price](lambert.tex). At $x=.763,.765,.766,.7681$ respectively,
$$
 T(\sqrt x)=1.27516656,\quad 1.27512970,\quad
             1.27511144,\quad 1.27507345
$$
within $10^{-8}$. These short bounds follow by using
$T(\sqrt x)^2=2(1+x)/(1-x)^2/\sum_{j\ge0}\sigma_1(2j+1)x^j$ through $j=220$ and bounding the remaining summands by $(2j+1)^2x^j$ with successive majorant ratio below $.78$. Thus if $t^*<1.27512$ one may use $q_t\in[.765,.7681]$ and otherwise $q_t\in[.763,.766]$.

For each band test both endpoints $x$ for
$$
   .995<q_i/x<1.005,\qquad
   .99805<\frac{d_i^2(1+x)^2}{4x q_i}<1.00195
$$
from edge $m+K$ on. Both expressions decrease in $x$ in these bands. The second has log variation twice the variation in the first log variable of the pair. More precisely the first interval tested in the program is $(.9951,1.0049)$, so the absolute log is below $.005$ even at its lower end. Half the absolute log of the second expression is below $.001$. Check also that the final optional cap is below $.00079$. This gives all three hypotheses in (3) of the [rank application](fork-continuation.md#from-a-box-to-a-conclusion-about-rank).

## Replay status

The manifest supplies **34,343 leaves on 366 cylinders**. The maximum record length is 61. The SHA-256 of the uncompressed list is `ea69f2f080510af1d415f4995508c13e9a2673b99204919185b3187e13d58add`. The [sharp stopping rule](fork-horizon.tex#L36-L47) gives strict slack from column 155 throughout. Run the following from this folder.
~~~sh
export OPENBLAS_NUM_THREADS=1
leancap-run python3 -B fork-cover.py
~~~
The switch <code>--coverage-only</code> checks only the finite partition, without any real-variable assertions.

A subsequent [full numerical replay](fork-horizon.tex#L654-L697)
with [the fixed-cut extension](fork-tight.py) passed on the
entire list. It calls the same continuation test on each record
and additionally checks the input and ratio bounds used in
the stopping rule. For a joint replay use the three commands
with `fork-tight.py` in that paper. There is no need to repeat the
plain numerical pass. The minimum reported inclusion margins
on the three runs were above the following values.

| Cylinder indices, end excluded | Leaves | Margin greater than |
| ---: | ---: | ---: |
| 0 to 16 | 16,523 | $3.04\cdot10^{-10}$ |
| 16 to 28 | 10,077 | $2.10\cdot10^{-10}$ |
| 28 to 366 | 7,743 | $2.21\cdot10^{-10}$ |

Run `python3 -B fork-partition.py` for an [independent integer
check](fork-partition.py) of both levels of the partition and the
manifest digest. It needs only the Python standard library.
Represent a word $w$ by the half-open interval
$[k2^{70-|w|},(k+1)2^{70-|w|})$, with $k$ its value in binary.
The sorted intervals abut exactly inside each lower root. Combining
them with the original upper tests gives the three full first-mark
intervals, with the following counts.

| First mark | Lower continuation records | Upper tests |
| ---: | ---: | ---: |
| 12 | 5,020 | 7 |
| 13 | 26,546 | 145 |
| 14 | 2,777 | 92 |

For the closing verification the numerical tests ran on all 11,468
records of indices 12, 13 and 17 through 27. Each previously published
record in this set matched, including the length parameter. The other
22,875 records agree with the prior checked list. To replay just
the closing calculation use the same command with `--start 12 --stop 14`
and then `--start 17 --stop 28`. The smallest reported inclusion
margin on those runs exceeded $2.10\cdot 10^{-10}$, against the
checker threshold $2\cdot 10^{-10}$. This diagnostic is distinct
from the proof of the rounding allowances above.

The complete forward generation also passed separately on those
13 indices and produced exactly the same sets of word and length
pairs as the corresponding manifest entries. The electrical trials
use the same checker in both traversal orders. For the threshold
labels, `python3 -B fork-prices.py` passed all 610 cylinders in
the rational replay. Its outward rounded upper and lower test limits
were $1.275074125585776425770873$ and $1.275074125585776425995616$,
respectively. See [the threshold proof](fork-prices.tex) for the
distinction between those bounds and the crossing enclosure.
