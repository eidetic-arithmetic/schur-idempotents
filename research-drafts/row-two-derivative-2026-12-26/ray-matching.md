# An all-vertex dual in edge demands

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

We begin with a finite forest. The reduction gives a second Hessian which is dual to the mass Hessian and a local formula for testing resistance weights. It does not assert positivity of the transported Hessian. All the finite statements allow arbitrary positive masses, including at vertices of degree one or three. Remove isolated vertices first. The last two sections treat inverse problems on the whole line. See also [the mixed formula](ray-secant.md) for a direct comparison of two profiles.

## Matching coordinates

Let $B$ be the unsigned vertex-edge incidence matrix of a bipartite forest. Give each edge $e=ij$ a conductance parameter $c_e>0$, set $\alpha_e=\log c_e$, and let $A$ be the symmetric weighted adjacency matrix with entries $c_e$. Write
$$
 E(c)=\operatorname{Tr}|A|,\qquad d\mu=2\,ds/\pi .
$$
This $c_e$ is a half-bond amplitude in a subdivided path. The vertex masses $x_i$ of the primal problem give $c_e=\sqrt{x_i x_j}$. Conversely on a forest all positive $c_e$ occur in this way, by propagation.

At every $s>0$ take the probability on matchings proportional to the product of activities $c_e^2/s^2$ of occupied edges. Write $P_e(s)$ for occupation probabilities, $M_i(s)=1-(BP(s))_i$ for vacancy probabilities, and $C(s)$ for the covariance matrix of the edge indicators. Put
$$
 m_e=\int P_e\,d\mu,\qquad n_i=(Bm)_i.
$$
Then
$$
 E=\int \log\det(I-\mathrm i A/s)\,d\mu,\qquad
 \partial_{\alpha_e} E=2m_e,\qquad
 \frac{\partial m}{\partial\alpha}=2\int C\,d\mu,\qquad
 n_i=|A|_{ii}.                                                     \tag{1}
$$
Indeed in the determinant expansion only fixed points and disjoint transpositions contribute. This gives the partition function of the matching. Pair positive and negative eigenvalues of $A$ and integrate to get the first identity. Derivatives follow by differentiating the finite partition function. At infinity all probabilities of nonempty matchings are $O(s^{-2})$ and at zero the integrands of the derivatives are bounded. For the last identity one can use
$$
 M_i(s)=(I-\mathrm i A/s)^{-1}_{ii}=s^2(s^2 I+A^2)^{-1}_{ii}.
$$
The minor omitting $i$ gives the first equality. The odd powers have zero diagonal by bipartiteness, giving the second.

The following two identities hold pointwise,
$$
 P_e(1-P_e)=\frac{c_e^2}{s^2} M_i M_j,\qquad
 K:=C^{-1}=\operatorname{diag}\left(\frac1{P_e}-\frac1{1-P_e}\right)
              + B^*\operatorname{diag}(1/M_i)B.                      \tag{2}
$$
Indeed conditionally on $e$ being absent, the two endpoints lie in independent components. Matching them by $e$ instead of leaving both vacant gives the first equality. Differentiate its logarithm with respect to the vector of log activities to get $KC=I$. Covariance is strictly positive since the empty matching and every individual edge are in the support. In particular the potential negative entries in the first diagonal of (2) cause no ambiguity.

## Duality in the integrated edge demands

Every vector $m_e>0$ is realized by unique positive amplitudes, smoothly in $m$. Moreover,
$$
                         m_e\le c_e\le\sqrt{n_i n_j}.                 \tag{3}
$$
For existence, maximize $2m^*\alpha-E(\exp\alpha)$ over $\alpha$. The function is strictly concave by (1), and tends to minus infinity at infinity. Indeed $E\ge2\max_e c_e$ by a single edge test, and once the positive parts of the $\alpha_e$ are bounded, any unbounded negative part forces the linear term to minus infinity. Equation (1) gives the desired optimizer and invertible Jacobian. The lower bound follows from $m_e=c_e\operatorname{sign}(A)_{ij}$ by differentiating the trace. For this differentiation the rank is constant locally, since the degree of the partition polynomial is the matching number. The upper bound is Cauchy–Schwarz on $A=|A|^{1/2}\operatorname{sign}(A)|A|^{1/2}$.

For $t>0$ define
$$
 \mathcal D_t(m)=\sup_\alpha\{2m^*\alpha-E(\exp\alpha)\}
             -\sum_i n_i(\log(n_i/t)-1).
$$
It is homogeneous of degree one, with gradient and Hessian
$$
 (\mathcal D_t')_e=\log\frac{t^2 c_e^2}{n_i n_j},
 \qquad
 \mathcal D_t''=\left(\int C\,d\mu\right)^{-1}
                          - B^*\operatorname{diag}(1/n_i) B .        \tag{4}
$$
The gradient vanishes precisely at a primal profile of price $t$, taking $x_i=n_i/t$. For the Hessian, strict positivity of the inverse term is automatic, and the whole expression is positive semidefinite. In fact the concavity of $E$ in the vertex masses, applied at any realization $x$ of the amplitudes $c$, gives
$$
 \operatorname{diag}(n)- B\left(\int C\,d\mu\right)B^*
                \ \succeq\ 0.
$$
This follows by taking vertex log rates $v_i=\dot x_i/x_i$ in the ordinary mass Hessian, since the vertex prices are $n_i/x_i$ by (1). One can prove the concavity directly from the infimum over positive bipartite Gram factorizations of the sum of the squared row norms weighted by $x$. The infimum is the doubled trace norm of the weighted bipartite matrix by singular value decomposition, hence $E$. The two matrix inequalities are equivalent by Schur complementation.

## An integral lift with local variables

For a tangent $Y_e=m_e u_e$ put $v_i=(BY)_i/n_i$. At each frequency use
$$
 q_e=-sP_e',\qquad \lambda_i=(Bq)_i/M_i,\qquad a_{ie}=y_e-q_e v_i.
$$
Thus $Kq=2\boldsymbol 1$, $\int q=m$, $0\le\lambda_i\le2$, by (1), (2), integration by parts and the spectral formula for $M_i$. For $Kq$ use the derivative of the log activities under common scaling.

The dual Hessian has the formula
$$
 Y^*\mathcal D_t''Y =
 \min_{\int y=Y}
 \int\sum_i\left\{
     \frac{(\sum_{e\ni i}a_{ie})^2}{M_i}
              +(1-\lambda_i)\sum_{e\ni i} \frac{a_{ie}^2}{q_e}
        \right\}d\mu .                                               \tag{5}
$$
The terms are always combined before integration, using the cancellation
$$
 \frac{2-\lambda_i-\lambda_j}{q_e}
      =\frac{1}{P_e}-\frac{1}{1-P_e}
$$
at $e=ij$ even if $q_e=0$. Only the combined expression is intended. Its unambiguous form is
$$
 y^* K y-2v^*B y+\sum_i (Bq)_i v_i^2.
$$
Indeed this follows just by expanding. The minimum is over integrable $y$ with $\int y^*K y<\infty$ and the specified integrals. It is attained at $y=C(\int C)^{-1}Y$, by completing a square. This proves (5). Likewise the *primal* negative Hessian at fixed $v$ is the minimum of the same expression without prescribing $\int y$, attained at $y=CB^*v$. Thus the lift interpolates the two Hessians exactly.

### Localizing a weighted pairing

Write the minimizing $y$ in (5) as $q_e u_e+\eta_e$, $\int\eta_e=0$. At the site $i$ let $r_{ie}=u_e-v_i$, so $\sum_{e\ni i} m_e r_{ie}=0$. For a second tangent $\widetilde Y_e=m_e\widetilde u_e$ write $\widetilde v,\widetilde r$ accordingly. **Any** lift $\widetilde y$ with prescribed integral $\widetilde Y$ and finite energy gives the exact bilinear form when paired with the minimizing $y$, since $K y$ is constant in frequency. In particular use
$$
 \widetilde y_e=q_e\widetilde u_e+R_e\eta_e
$$
with arbitrary positive edge multipliers $R_e$. On finite forests the entries of the minimizer and $q$ are $O(P_e(1-P_e))$ and need not separately vanish on saturating vertex constraints after multiplication by unequal $R_e$. When finite energy for this lift is in doubt, the identity still holds directly as $\int\widetilde y^* K y=\widetilde Y^*(\int C)^{-1}Y$ for merely integrable $\widetilde y$. This does not give a finite norm for that lift.

On each site put $Q=(q_e)_{e\ni i}$ and $R=\operatorname{diag}(R_e)_{e\ni i}$. Define
$$
 L_i=(1-\lambda_i) I+\boldsymbol 1 Q^*/M_i,\qquad
 N_i=(1-\lambda_i)\operatorname{diag}(Q)+Q Q^*/M_i.
$$
A direct expansion of (5) gives
$$
 \widetilde Y^*\mathcal D_t''Y=
 \int\left\{
 \eta^* R_{\rm all} K\eta+
 \sum_i\left(\eta_i^* R L_i r_i+\eta_i^* L_i\widetilde r_i
                +\widetilde r_i^* N_i r_i\right)\right\}d\mu,         \tag{6}
$$
where $\eta_i$ denotes restriction to the incident edges and $R_{\rm all}$ the full diagonal. Again the formula uses the combined integrand. The first quadratic term is also local by (2). Its diagonal portion $R_e(1/P_e-1/(1-P_e))$ can be split freely between the endpoints at each frequency. One can add any constant vector to the coefficient of $\eta_e$ in the linear terms without changing the integral.

In particular a site with just two edges has a single scalar increment $u_{e_1}-u_{e_2}$, and a leaf has no such increment. For the resistance-weighted transport on the **edge demands**, the two-edge sites give $\widetilde r_i=\Omega_i r_i$ with $\Omega_i$ the weight on that cut. This leads to local tests using two- or three-dimensional matrix inequalities in $\eta_i$ at each frequency, then one scalar or a two-dimensional integrated test. Formula (6) alone neither proves the sign nor requires a specific split.

## Local equations which need no global inversion

Here is an alternative way to apply (2) on the stationary line. Normalize every edge separately by $c_e=\sqrt{x_i x_j}$. Define
$$
 f_e(u)=P_e(c_e u),\qquad a_{ie}=c_e/x_i,\qquad
 \mathfrak m_i(v)=1-\sum_{e\ni i} f_e(v/a_{ie}).
$$
Then $f_e$ is shared by the endpoints, and every positive-mass vertex of a solution satisfies
$$
 \sum_{e\ni i} a_{ie}\int f_e(u)\,\frac{2\,du}{\pi}=t .
$$
On each edge, both $\log a_{ie}$ and the function
$$
 d_{ie}(u)=\tfrac12\log(f_e(u)(1-f_e(u)))+\log u
                       -\log\mathfrak m_i(a_{ie}u)
$$
change sign when one exchanges the two endpoints. This follows from (2) and the vacancy formula. All of these equations pass directly to translated limits by taking edge and site resolvents at positive frequencies. In particular $P_e$ is the product of $c_e$ and the appropriate imaginary resolvent entry. It is bounded by $1$ and by $c_e^2/s^2$, the latter by conditioning on the edge being absent. Thus the integrals pass to the limit by domination. No inverse demand map on the infinite line is being asserted here.

## The matching covariance has positive resistance weighting

There is a whole-line result for the change of coordinates $\alpha\mapsto m$ itself. This part is independent of the local tests for (6). Use a [translated profile](ray-rigidity.md#two-sided-profiles) with $p_i$ the column masses, $w_i$ forward row masses, and $z_i$ singleton masses. No price equations are needed. We assume
$$
 p_i\asymp w_i\asymp p_{i+1},\quad 0\le z_i\lesssim w_i,\quad
 p_{i+n}\le C\rho^n p_i\quad(n\ge0),\qquad 0<\rho<1.
$$
The bonds incident to column $i$ are $e_i^-$ to the preceding row, $e_i^+$ to the forward row and, only when $z_i>0$, $h_i$ to the singleton. Write $i(e)$ for this column. Set
$$
 b_i=\sqrt{p_i w_i},\qquad
 R_i=\sum_{k<i}\frac1{w_k},\qquad
 \pi_{e_i^\pm}=1,\quad \pi_{h_i}=z_i/w_i .
$$
Here $b_i$ denotes the amplitude scale. In particular $R_i\asymp 1/b_i$. The edge amplitudes are $c_{e_i^+}=b_i$, $c_{e_i^-}=\sqrt{p_iw_{i-1}}$, $c_{h_i}=\sqrt{p_iz_i}$.

**Theorem.** Use arbitrary finitely supported bond fields $v$ and the matching covariance and integrated demands from (1). For some $c_*>0$,
$$
 \operatorname{Re}\sum_{e,f} \overline{v_e} R_{i(e)}
        \left(\int C_{ef}\,d\mu\right)v_f
 \ \ge\ c_* \sum_e R_{i(e)}m_e |v_e|^2.                             \tag{7}
$$
In fact the left side has nonnegative integrand at every frequency. There is a local change of coordinates on $\ell^\infty$ between the logarithms of the bond amplitudes and logarithms of the demands, both relative to their values on the profile. Its derivative
$$
 J_{ef}=\frac2{m_e}\int C_{ef}\,d\mu
$$
and inverse derivative are bounded, and for some $A<\infty$, $0<\sigma<1$ satisfy
$$
              |J_{ef}|+|(J^{-1})_{ef}|\le
             A\pi_f\sigma^{|i(e)-i(f)|}\qquad(e\ne f).                \tag{8}
$$
All constants and neighborhood sizes can be taken uniformly with the displayed profile bounds fixed. The mark set of positive singletons can be arbitrary and their masses need no relative lower bound. We vary logarithms only on existing bonds. In particular (7) concerns the first term of the dual Hessian in (4), via inversion. It does not control the subtraction in that formula.

### Conditional probabilities and propagation

First work on finite windows of columns. Retain their two exterior edges as bonds to leaves, with amplitudes corresponding to the original incident bonds. We will use a slightly more general setting for passage to derivatives. It suffices here that both $p$ and $w$ have bounded ratios and uniform forward geometric decay, with $z_i/w_i$ bounded. We do not require $p_i/w_i$ bounded in this part.

At frequency $s>0$ let $J_i^{\rm in}(s)$ be the incoming admittance from the left before adding the shunt or frequency term at $i$. Elimination gives
$$
 J_i^{\rm in}(s)\ge 1/R_i.
$$
Indeed at zero frequency the unshunted resistance from the grounded left endpoint is a partial sum in $R_i$. Removing the bond $e_{k+1}^-$ leaves the row $w_k$ attached only at $k$. Conditioning on this bond being absent therefore gives
$$
 \frac{P_{e_k^+}}{1-P_{e_{k+1}^-}}=
 \frac{w_k}{w_k+J_k^{\rm in}(s)+z_k+s^2/p_k}
 \ \le\ \frac{R_k}{R_{k+1}}.                                        \tag{9}
$$
For the singleton at $i$, conditioning on absence of $e_i^+$ similarly gives
$$
 \frac{P_{h_i}}{1-P_{e_i^+}}\le z_i R_i.
$$
These are identities for probabilities of bonds to leaves. For example the unconditional singleton probability is $z_i G_{ii}$ with $G=(L+s^2P^{-1})^{-1}$ in the electrical notation, by a one-bond determinant derivative. In particular, for $e$ at $i$,
$$
 P_e(s)\lesssim \pi_e\min(1,b_i^2/s^2),\qquad m_e\asymp b_i\pi_e .      \tag{10}
$$
For the upper bound on the ordinary bonds use $P_e\le\min(1,c_e^2/s^2)$, and for the singleton use $G_{ii}\le\min(R_i,p_i/s^2)$. For the lower bound integrate over $Tb_i\le s\le 2Tb_i$ for a large fixed $T$. Every incident or neighboring bond then has probability less than $1/10$ by the local amplitude bounds. By (2), $P_e$ is bounded below by a fixed positive multiple of $\pi_e$ there.

Two consecutive bonds $e,f$ in the path between any two bonds have
$$
 \frac{C_{ef}}{C_{ee}}=-\frac{P_f}{1-P_e}.
$$
For nonconsecutive bonds the ratio equals the product of the successive ratios on the path. Indeed at each intermediate bond the past and future are independent conditional on its indicator, and a function of a binary variable has affine conditional regression. Every individual ratio has modulus at most one. Thus for $i=i(f)\le j=i(e)$ and $e\ne f$,
$$
 |C_{ef}|\lesssim P_e\,\pi_f R_i/R_j .                              \tag{11}
$$
For $i<j$ multiply the factors (9), one at each intervening row, and use the final singleton factor when needed. For $i=j$ use $|C_{ef}|=P_eP_f$ for incident distinct bonds and (10).

All these formulas pass to the line. In local units the exterior uncertainty from the left at distance $n$ is exponentially small in resistance, since the maps of incoming resistances are $1$-Lipschitz by adding one shunt in parallel and one edge in series. The analogous uncertainty from the right is exponentially small in conductance by the same series and parallel rules. At positive frequency every fixed collection of interior probabilities therefore converges by elimination. Equivalently one can condition on that collection by the finite matching recursions. Formulas using covariance then follow from the product rule. Bound (10) gives domination in the integrals.

### The positivity proof

Keep only the ordinary spine bonds first. Their covariance normalized by the square roots of the diagonal entries is a Markov correlation matrix. Its adjacent coefficients are
$$
 \rho_{ef}=-\sqrt{\frac{P_eP_f}{(1-P_e)(1-P_f)}} .
$$
The product rule proves the assertion on every consecutive restriction. Denote by $R$ the diagonal with entry $R_{i(e)}$. The symmetric part of $R^{1/2} C R^{-1/2}$ on this spine, after diagonal normalization, is the average of two Markov correlation matrices. Their coefficients are $\rho_{ef}$ multiplied by $\sqrt{R_{i(e)}/R_{i(f)}}$ and by the reciprocal, respectively, in path order. Across a column the factors are one. Across the row $k$, (9) gives $|\rho_{ef}|^2\le R_k/R_{k+1}$, so both modified coefficients have modulus at most one. This proves positive semidefiniteness.

At fixed frequency call a column $i$ good when $s\in[Tb_i,2Tb_i]$, taking $T$ larger if necessary. For an ordinary bond at a good column, both adjacent coefficients of either modified Markov matrix have absolute value at most $1/2$ by the local bounds. Each Markov matrix therefore dominates a fixed positive multiple of the diagonal indicator of these bonds. To verify this on a finite restriction first take parameters of modulus strictly below one. The inverse quadratic form is
$$
 y_1^2+\sum_{k}\frac{(y_{k+1}-r_k y_k)^2}{1-r_k^2}
$$
for real vectors and adjacent coefficients $r_k$. On vectors supported at the specified bonds this is bounded by a constant times the squared norm. The claim follows by duality, testing the inverse form only on such vectors, and by a limit if some coefficients have modulus one. Thus the original weighted spine covariance controls the sum of $R_i P_e(1-P_e)|v_e|^2$ on good columns up to a fixed factor.

Add back the singletons. Conditional on all ordinary bonds, the singleton indicators are independent. At column $i$ the conditional mean is
$$
 \theta_i(1-X_{e_i^-}-X_{e_i^+}),\qquad
 \theta_i=\frac{p_i z_i}{s^2+p_i z_i}
$$
where $X_e$ is the occupation indicator. In the weighted form, the spine calculation therefore uses $v_{e_i^\pm}-\theta_i v_{h_i}$ in place of $v_{e_i^\pm}$. There is an additional diagonal term $R_i P_{h_i}(1-\theta_i)|v_{h_i}|^2$ from conditional variance. This works for the weighted form because all three bonds use the same $R_i$. On a good column the two ordinary variances are bounded below, $\theta_i\lesssim\pi_{h_i}$ and $P_{h_i}(1-\theta_i)\gtrsim\pi_{h_i}$. The inequality $|v_e|^2\le2|v_e-\theta_i v_{h_i}|^2+2\theta_i^2|v_{h_i}|^2$ gives a lower bound by a fixed multiple of the sum of $R_i\pi_e |v_e|^2$ there. Integrating and using (10) proves (7).

### Exponential bounds and inversion

For $i=i(f)\le j=i(e)$ and $e\ne f$, (10) and (11) give
$$
 |J_{ef}|\lesssim\pi_f R_i/R_j,\qquad
 |J_{fe}|\lesssim \pi_e(b_j/b_i)(R_i/R_j)
$$
by symmetry before dividing by the demands. Both estimates are exponentially decreasing under the more general bounds of the propagation argument. Also $J_{ee}\le2$.

Now use the original profile comparison $p_i\asymp w_i$. Then $\nu_e=R_{i(e)}m_e\asymp\pi_e$. On $\ell^2(\nu)$ the derivative $J$ is bounded by the estimates above, and (7) gives strict accretivity with a uniform lower bound. Thus $J$ has a bounded inverse, using the same lower bound for the adjoint to obtain density of its range. Also $J_{ee}$ is bounded away from zero.

For clarity, conjugate by the bounded diagonal with entries
$\exp(\epsilon\min(N,|i(e)-i_0|))$. In $\ell^2(\nu)$ the operator norm of the change to $J$ tends to zero with $\epsilon$, uniformly in $N$ and $i_0$. Indeed after multiplying the entries by $\sqrt{\nu_e/\nu_f}$ the changes are dominated off the diagonal by
$$
 C\sqrt{\pi_e\pi_f}\,\sigma_0^{|i(e)-i(f)|}
   (\exp(\epsilon|i(e)-i(f)|)-1)
$$
for some $\sigma_0<1$. Use row and column sums. Hence the conjugated inverse remains uniformly bounded for small fixed $\epsilon$. Test at $i_0=i(f)$ and let $N$ increase to obtain
$$
 |(J^{-1})_{ef}|\lesssim \sqrt{\pi_f/\pi_e}
         \exp(-\epsilon |i(e)-i(f)|).
$$
To remove the possibly small denominator write $J=D+A$ with $D$ its diagonal. Use
$$
 J^{-1}=D^{-1}-D^{-1}A D^{-1}+D^{-1}A J^{-1} A D^{-1}.
$$
Two convolutions with the off-diagonal bounds for $A$ give (8), including uniform boundedness of the diagonal. Absolute summability now gives both inverse identities on $\ell^\infty$.

### Differentiability on bounded logarithmic perturbations

Perturb $c_e$ to $c_e e^{h_e}$ for bounded $h$ of small norm. The column and row masses can be recovered by fixing $p_0$ and using
$$
 \frac{p'_{i+1}}{p'_i}
 =\frac{p_{i+1}}{p_i}
       \exp(2h_{e_{i+1}^-}-2h_{e_i^+}),\qquad
 w'_i=(c_{e_i^+}e^{h_{e_i^+}})^2/p'_i ,
$$
and similarly for $z'_i$. Thus $p',w'$ still have uniform forward geometric decay and bounded adjacent ratios, and the singleton proportions change by bounded factors. Although $p'_i/w'_i$ need not be uniformly bounded, all hypotheses of the propagation and derivative estimates are preserved.

The derivative matrices on these perturbed profiles vary continuously in $\ell^\infty$ operator norm, uniformly in the initial profile. To see this, first discard distant entries by the uniform off-diagonal bounds. Normalize the amplitude scale $b_i$ to one at the row being tested, and scale the two vertex classes reciprocally so the local $p_i=w_i=1$. Frequencies near zero and infinity are discarded with uniformly small error by (10) and $|C_{ef}|\le P_e$, dividing the integrals in row $e$ by $\pi_e$ before using (10). On a fixed compact subinterval of positive frequencies the resistance and conductance bounds above give uniform convergence from finite windows. For a singleton that can be arbitrarily small, divide $P_{h_i}$ by $\pi_{h_i}$ using $P_{h_i}/\pi_{h_i}=w_i G_{ii}$ before taking limits. Use the same division in the initial factor $C_{ee}$ of the propagation formula. The denominators $1-P_f$ on a fixed interior window are uniformly bounded away from zero on this frequency interval, for example by the bound $P_f/(1-P_f)\le c_f^2/s^2$. The resulting finite formulas are uniformly continuous. This proves the assertion using also the uniform lower bound on $m_e/(b_i\pi_e)$.

Finally the finite-window derivative of the log demand map is the displayed $J$ on that window, including the two exterior bonds. The same uniform propagation bounds apply. Integrate the derivative along a segment of small perturbations and pass to the limit for each row by the summable estimates. Operator-norm continuity then gives the Fréchet derivative on $\ell^\infty$. The inverse function theorem, with the uniform bound on $J^{-1}$ and uniform continuity just proved, gives the local change of coordinates. This completes the proof of (7)–(8).

## Global inversion when the demand ratios have summable logarithms

Prescribe demands on the whole line. Suppose both ordinary demands incident to column $i$ are comparable with a positive scale $d_i$, the singleton demand (possibly zero) is at most a constant times $d_i$, and
$$
 d_i\asymp d_{i+1},\qquad
 d_{i+n}\le C\rho^n d_i\quad(n\ge0),\qquad
 \sum_{i\in\mathbb Z}\left|\log\frac{m_{e_i^+}}{m_{e_{i+1}^-}}\right|
           \le C.                                                     \tag{12}
$$
The two demands in a ratio use the same row. Omit all zero singletons.

**Theorem.** There is a unique whole-line amplitude profile realizing the prescribed demands among those with the bounds of (7). Its vertex masses are unique up to multiplying every column by a common factor and dividing every row and singleton by that factor. Solve the finite demand problems on grounded intervals, keeping the original demands on the exterior bonds. The relative errors in the amplitudes are exponentially small with distance from the ends, uniformly with the bounds in (12) fixed. In particular this holds when the two demands on every row are equal.

### Uniform physical bounds in finite volume

On a finite window apply the finite inverse (1)–(3). Choose any realization by vertex masses and write $Y=\int G\,d\mu$ and $a_i=Y_{ii}$. Then at an internal row $w_i$ with $j=i+1$,
$$
 m_{e_i^+}=w_i(a_i-Y_{ij}),\qquad
 m_{e_j^-}=w_i(a_j-Y_{ij}),\qquad
 m_{h_i}=z_i a_i.                                                    \tag{13}
$$
For instance vary just the amplitude $c_{e_i^+}$ in the determinant while keeping all other amplitudes fixed. In the column representation of the squared adjacency, only the squared entry at $i$ and the mixed entries at $i,j$ arising from this row change. The logarithmic derivative of the determinant is $2w_i(G_{ii}-G_{ij})$, using opposite signs on the two bonds of a subdivided edge. Switching to these signs is a diagonal conjugation on a forest. This proves the first identity by (1), and the others follow in the same way.

Since $0\le Y_{ij}<\min(a_i,a_j)$ by the Green formula and the positive demands,
$$
 \left|\log\frac{a_i}{a_j}\right|
      \le \left|\log\frac{m_{e_i^+}}{m_{e_j^-}}\right|.
$$
By (12) we can normalize by reciprocal scaling so that $a_i\asymp 1$ everywhere, uniformly over the windows. In fact multiplying columns by $\lambda$ and dividing rows by $\lambda$ multiplies $Y$ by $\lambda$.

By (3), every ordinary incident amplitude is comparable with $d_i$, including the exterior bonds, and every singleton amplitude is at most a constant times $d_i$. For $R_i^I$ the unshunted resistance to the left exterior ground,
$$
 \frac{p_i}{\sqrt{\sum_{e\ni i} c_e^2}}\ \le\ a_i
                   \ \le\ \sqrt{p_i R_i^I}.
$$
For the lower bound use $G_{ii}\ge (L_{ii}+s^2/p_i)^{-1}$ and $p_i L_{ii}=\sum_{e\ni i}c_e^2$. For the upper use $G_{ii}\le(1/R_i^I+s^2/p_i)^{-1}$. Thus $p_i\lesssim d_i$ and $w_i\gtrsim d_i$ by the ordinary amplitudes, with the analogous bound on both grounded edges. Summing the reciprocal bounds towards the left gives $R_i^I\lesssim 1/d_i$. The upper estimate on $a_i$ now yields $p_i\gtrsim d_i$ and hence $w_i\lesssim d_i$. Also $z_i\lesssim d_i$ by (13). This proves the required comparison and decay bounds.

Thus the finite-window analogues of (7)–(8) hold with uniform constants. Use $R_i^I$ as weight. Both exterior bonds are ordinary spine bonds for the covariance calculation, and the good-frequency bounds and the operator inversion proof apply without change. A diagonal subsequence on increasing intervals gives a whole-line realization by continuity from the propagation proof.

### Uniqueness and error

Conversely truncate any realizing whole-line profile with the bounds of (7) to a finite window $I$. Keep the two boundary amplitudes and compute its new finite demands $\widehat m_e$. If $r_i$ is the distance of column $i$ from the nearer endpoint, then
$$
 \left|\log(\widehat m_e/m_e)\right|\lesssim \tau^{r_i},
 \qquad i=i(e),\qquad 0<\tau<1.                                    \tag{14}
$$
To see this use units $d_i=1$. At all positive frequencies the discrepancies in incoming resistance and outgoing conductance are $O(\rho_1^{r_i})$ for some $\rho_1<1$ by the series and parallel rules. The same holds for the Green diagonal, which has derivative at most one in the incoming resistance and bounded derivative in the outgoing conductance. For adjacent entries multiply a diagonal by the corresponding one-step transfer ratio, also uniformly Lipschitz in the exterior quantities in local units. Integrate using the additional upper bound $O(s^{-2})$ at high frequencies. This gives an error $O(\rho_1^{r_i/2})$ in the entries of $Y$. Use (13), the ordinary demand bounds and the direct relative bound for a positive singleton from $m_{h_i}=z_i a_i$. At the endpoints themselves the ratios in (14) are uniformly bounded above and away from zero by (10).

Interpolate linearly in log demands between $\widehat m$ and the prescribed finite list. All the interpolation data have uniform bounds in (12). Indeed the extra total absolute logarithmic imbalance is bounded by twice a geometric sum by (14). The finite inverse derivative estimate (8) is therefore uniform along this interpolation. Integrating it against (14) gives an exponentially small difference of log amplitudes with distance from the ends, by convolution of exponentials. This proves the convergence assertion for the constructed realization, and gives uniqueness by applying the same argument to any other realizing profile. Reciprocal scaling is the only ambiguity for fixed amplitudes by connectedness. Finally (13) passes to the line, so equal ordinary demands on each row are equivalent to constant $Y_{ii}$.
