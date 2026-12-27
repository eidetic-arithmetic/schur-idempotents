# A simultaneous test for arbitrary continuation of a fork

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

## Discounting the unknown marks

Take the [two short arms and one ray](fork-boxes.md#a-sharp-finite-cutoff) with no marked tips. Specify a nonempty finite set of marks through ray column $m$, and let $S$ be **any** subset of the later ray columns. Write $t_0$ for a certified lower bound on the norm of the fork with just the specified marks. The same $t_0$ works on every descendant of the prefix tree. For example one may use $1.275074125585776$ throughout the [366 lower cylinders](fork-prices.tex#L40-L75), by the strict rational lower tests there.

Let $p$ denote the column masses, $w$ the edge masses and $z$ the singleton masses. Set $p_0=1$ at the root, $z=0$ on unspecified sites through $m$ and on the short arms. Use the symmetric choice of masses on the two arms. The variables $x$ consist of

* a price $t$, the logarithms of the column and edge masses on one arm, and the pairs
$$
  \log d_i-\tfrac12\log q_i,\quad \log q_i,\qquad
  d_i=w_i/p_i,\quad q_i=p_{i+1}/p_i,\quad i\ge0.
$$
* the $e_j=z_j/p_j$ on the specified marks and at **all** $j>m$.

Call the coordinates $j>m$ of $e$ the optional coordinates $o$, and write $s$ for the remaining coordinates, including the specified marks. Write $\Phi_s$ for the column and edge prices and the specified singleton prices, each minus $t$. Each of the equal tip prices is used just once. In $\Phi_o$ use every remaining singleton price $b_j$ minus $t$, including prices on unavailable sites. All prices use the [electrical integrals](fork-boxes.md#testing-an-infinite-word-by-prices).

**Theorem 1.** Take any bounded reference $x^*$ and finite-row bounded operators on bounded sequences
$$
 T=\begin{pmatrix}T_s&G\\0&I\end{pmatrix},\qquad
 W=\begin{pmatrix}V&0\\Q&I\end{pmatrix},
$$
with $V$ injective. Here finite-row means each output uses finitely many input coordinates. Set $x=x^*+Ty$ and $f=W\Phi(x)$. On the closed product
$$
    |y_{s,i}|\le R_i,\qquad 0\le e_j=e_j^*+y_{o,j}\le E_j
$$
suppose both sequences of caps $R,E$ are nonnegative and uniformly bounded, the specified masses stay positive and on the late ray $q_i\le\rho<1$ uniformly. Assume also that for nonnegative numbers $\beta_j$,
$$
\begin{aligned}
 |y_{s,i}-f_{s,i}|&< R_i &&\text{on the whole box},\\
 f_{o,j}-\beta_j(t_0-t)_+ &<0 &&\text{on the face }e_j=E_j .
\end{aligned}                                                       \tag{1}
$$
Then **every** $S$ has an optimizer in the box with the price coordinate equal to its norm. It suffices in the second line to use the stronger test
$$
                    f_{o,j}+\beta_j(t-t_0)<0.                         \tag{2}
$$
The $\beta_j$ can be arbitrarily large. In (2) the linear **change of price**, inclusive of the entire first row of $T$, may be combined with the other linear terms before taking any absolute bounds.

**Proof.** Keep $e_j=0$ off $S$ on the optional sites. Map $y_s$ to $y_s-f_s$ and at $j\in S$ map $e_j$ to
$$
       \operatorname{proj}_{[0,E_j]}
               \big(e_j+f_{o,j}-\beta_j(t_0-t)_+\big).
$$
Each coordinate is continuous in the product topology. At a fixed site this follows by cutting the right end, whose returned conductance at any frequency is bounded by the mass of the cut edge. This bound tends uniformly to zero since $d_i$ is uniformly bounded by the log-coordinate bounds and $p_i$ decreases at least geometrically on the tail. A series step has derivative at most one in the transmitted load. For domination in the integrals use the path to a fixed positive shunt at low frequency and the frequency shunts at high frequency. These estimates are uniform at the fixed site since every bounded initial segment depends continuously on finitely many coordinates in compact intervals. Thus one can apply Brouwer on finite boxes with the other coordinates held fixed in their intervals, and then take a coordinatewise converging subsequence.

At a fixed point $\Phi_s=0$ by injectivity. Write $P=\operatorname{diag}p$ and $L$ for the Laplacian plus the true shunts. The [Gram identity](lambert.tex#L114-L151) gives positive bounded inverse matrices $X,Y$ with $XPX=L$. Indeed the ground, bounded local ratios and geometric forward bound give the two form comparisons by the path estimate there. The column vectors with Gram $X$ have squared lengths $t$. Use their biorthogonal vectors with Gram $Y$ for specified singletons, and differences of these vectors for edges, working in the incidence sign convention. All have squared lengths $t$. This alone factors the fork with just the specified marks, regardless of the optional prices. Therefore $t\ge t_0$.

The discount is now zero. At a positive upper face the inequality in (1) precludes a fixed point. At a zero cap it already forces strict slack. Since $f_o=\Phi_o$, the fixed point satisfies
$$
        e_j\ge0,\quad b_j\le t,\quad e_j(b_j-t)=0\qquad(j\in S).
$$
The same Gram factors the whole mask with squared lengths at most $t$. The masses are summable. Taking the trace of $PX$ and $LY$ gives $t$ times the two total masses, which must therefore agree. The trace norm of the incidence matrix weighted on both sides by the square roots of the masses is
$$
        \operatorname{Tr}(P^{1/2}LP^{1/2})^{1/2}=\operatorname{Tr}(PX).
$$
Normalizing gives the matching lower bound and the claimed optimizer. Finally $-(t_0-t)_+\le t-t_0$ proves the sufficiency of (2). $\square$

**How to choose the rows.** The trial itself need not optimize for any set $S$. A useful choice puts small positive $e^*$ on some optional sites. For a finite derivative $J$ of the price residuals at that trial, take $V_0$ approximating $J_{ss}^{-1}$, $G=-V_0 J_{so}$ and, initially, $Q=-J_{os}V_0$. The singleton block after this elimination is $J_{oo}-J_{os}V_0J_{so}$. In estimating its upper face, a negative off-diagonal times $e_j$ is nonpositive, even when $e_j^*>0$. The constant term from $-e_j^*$ must still be included. One can also subtract $\beta_j$ times the price row of $V_0$ from row $j$ of $Q$. This removes much of the effect of the old prices on the new singleton equation. The term in (2) restores the linear price dependence using the **known lower bound** instead of accumulating the errors of the old prices again.

For a group of specified marks one can make a further triangular change $T_s$ adding their response to all other variables, and replace $V_0$ by $T_s^{-1}V_0$ in the spine tests. All choices here are suggestions for constructing the matrices. The theorem needs only the stated hypotheses. In particular neither an exact finite inverse nor a claim of convergence of numerical iteration is required.

## From a box to a conclusion about rank

Suppose the prefix extends any of the 366 lower words. At a fixed point the true price exceeds $t_*$ and is at most $M$ by [the threshold and shape bounds](fork-boxes.md#effect-on-the-rank-question). In the notation of [the translated theorem](ray-tube.md#the-translated-problem), suppose the box guarantees eventually
$$
 |\log(q_i/q_t)|\le .005,\qquad
 |\log(d_i/d_t)-\tfrac12\log(q_i/q_t)|\le .001,\qquad
 e_i\le .0008                                                       \tag{3}
$$
whenever $t$ is in this range. The theorem gives convergence to the bare ratios and strict slack at all sufficiently late sites of the actual optimizer. In particular it excludes both persistent oscillation and persistent singleton mass on every continuation in the box. No inference of ratio convergence from the geometric upper bound was used.

If the boxes cover all lower cylinders, the grounded alternative of [Corollary 1.2](sided-middle.tex#L74-L97) disappears and the [rank reduction](rank.tex#L92-L113) applies, with its lower-side hypothesis supplied by [the lower-side theorem](sided-rays.tex). Coverage is a separate requirement. The criterion alone gives no estimate on how many boxes are needed.

## Coupling consecutive upper bounds

**Proposition 2.** In Theorem 1 one may use a product with the optional intervals replaced by
$$
   e_i\ge0,\qquad u_i=e_i+\alpha_i u_{i+1}\le E_i,
       \qquad i>m,
$$
where $\alpha_i$ are nonnegative with finite support and $E_i\ge\alpha_i E_{i+1}$. Now use $u_i=E_i$ for the upper face in (1) or (2), and retain $e_i=0$ for unavailable rows. All other hypotheses including the spine bounds apply on this set.

**Proof.** Work in the closed convex set described in $u$ coordinates, recovering $e_i=u_i-\alpha_i u_{i+1}$, and leave the spine step unchanged. Put $g_i=f_{o,i}-\beta_i(t_0-t)_+$. Update in reverse order,
$$
 u'_i=
 \begin{cases}
 \operatorname{proj}_{[\alpha_i u'_{i+1},E_i]}(u_i+g_i),&i\in S,\\
 \alpha_i u'_{i+1},&i\notin S.
 \end{cases}
$$
Only finitely many updates depend on another update, and no intervals are empty. At a fixed point, $e_i>0$ means $u_i$ is strictly above the lower endpoint. At an upper endpoint the strict inequality still applies, including when the two endpoints agree.
Use finite sections ending beyond the support of the $\alpha_i$. They are nonempty compact convex sets since they include the choice of all $e_i=0$ with $y_s=0$. This gives the same existence and complementarity argument as before. $\square$

The two coordinate systems serve different purposes. For a linear singleton residual containing $-\sum_j K_{ij}e_j$, let $A$ be the triangular matrix sending $e$ to $u$. On $u_i=E_i$, for every real $k$,
$$
 -\sum_j K_{ij}e_j
  =-k E_i+\sum_j(k A_{ij}-K_{ij}) e_j
  \le -kE_i+\sum_j(k A_{ij}-K_{ij})_+ E_j .
$$
This exploits nonnegativity of the **original** shunts. In a quadratic expression it is often advantageous to substitute $e_i=u_i-\alpha_i u_{i+1}$ first and only then bound the coefficients, using
$$
  |u_i-u_i^*|\le\max(|u_i^*|,|E_i-u_i^*|),\qquad u^*=A e^*.
$$
In particular a coordinate with positive mass in the trial is still allowed to be absent in the optimizer.

## Second derivatives using three ordered tests

Here is a useful finite calculation for (1). It applies to any grounded path with positive $p_i,w_i$ and nonnegative $z_i$. For a fork with identical tip columns of mass $p$ and identical arms of mass $w$, collapse the two tips to one extra endpoint with column parameter $p/2$ and edge parameter $2w$. At this endpoint the original prices are
$$
    c_{\rm tip}=\tfrac14 c_{\rm end}+\tfrac12\sqrt{w/p},\qquad
    a_{\rm tip}=a_{\rm end}+\tfrac12\sqrt{p/w}.                       \tag{4}
$$
In the symmetric subspace the two frequency shunts add, as do the two arms. A unit charge at one tip has a symmetric part giving half a unit at each, and the antisymmetric part contributes $1/(2(w+s^2/p))$ to its inverse diagonal and edge response. In the column integrand this leaves the term $w/(2p(w+s^2/p))$. Integration gives (4). All other prices are unchanged.

In what follows $s>0$ denotes frequency. Put $U_i=s^2/p_i$ and $G=(L+s^2P^{-1})^{-1}$. A test $a$ has vector $v_a$, multiplier $D_a$ and divisor $m_a$ as follows.

| test | $v_a$ | $D_a$ | $m_a$ |
| --- | --- | --- | --- |
| column at $i$ | $\delta_i$ | $-U_i$ | $p_i$ |
| singleton at $i$ | $\delta_i$ | $p_i$ | $p_i$ |
| edge from $i$ to $i+1$ | $\delta_i-\delta_{i+1}$ | $w_i$ | $w_i$ |

Order the tests in this order within each site, with sites in increasing order. Put $B_{ab}=v_a^TGv_b$.

**Lemma 3.** For $a\le b\le c$,
$$
 B_{ab}B_{bc}B_{ac}
   =B_{ac}^2\left(B_{bb}-
   \frac{\mathbf 1_{\{a<b<c,\ b\ {\rm edge}\}}}{w_b}\right),        \tag{5}
$$
where the fraction is zero unless the indicated condition holds.

**Proof.** Coincident tests give the identity directly. At a middle site the Green matrix across the site factors through it,
$G_{ij}=G_{ik}G_{kj}/G_{kk}$ for $i\le k\le j$, by eliminating the two open sides independently. Apply this to the two outside tests. For a middle edge with endpoints $k,k+1$, eliminate the two outside paths into loads $F,H$ respectively, excluding the edge. Charges from the left and right reduce to multiples of the two corresponding unit charges. Their coefficients are the same for all pairings with the opposite side or with the middle edge, by the Schur complement formula. On the two endpoints the inverse is
$$
 \frac1{\Delta}\begin{pmatrix}H+w&w\\w&F+w\end{pmatrix},
 \qquad \Delta=FH+w(F+H).
$$
The cross entry is $w/\Delta$, and the pairings with the difference vector are $H/\Delta,-F/\Delta$. Their product equals
$(w/\Delta)((F+H)/\Delta-1/w)$, as required. $\square$

Use independent perturbations $p_i\exp(\ell_i)$, $w_i\exp(h_i)$, $z_i+p_i r_i$ for the moment. Write $y_a=\ell_i,r_i,h_i$ respectively. The linear price coefficient at one frequency, before the quadrature weight, is
$$
 J_{ab}=-D_aD_b B_{ab}^2/m_a ,
 \qquad J_{aa}=-(1-U_iG_{ii})^2/p_i\quad(a\text{ a column}),          \tag{6}
$$
using the second expression instead of the first for this diagonal.

For the quadratic price coefficient $\sum_{b,c}H_{abc}y_by_c$, start with
$$
       H_{abc}=\frac{D_aD_bD_c}{m_a} B_{ab}B_{bc}B_{ca}.
$$
Apply the following rules.

1. For a column output $a$ subtract $J_{ac}$ if $a=b$ and $J_{ab}$ if $a=c$.
2. If $b=c$ is an edge add $\tfrac12 J_{ab}$. If $b=c$ is a column subtract $\tfrac12 J_{ab}$.
3. For $a=b=c$ a column, **replace** the answer by
$$
              H_{aaa}=\frac{(1-2U_iG_{ii})(1-U_iG_{ii})^2}{2p_i}.
$$

Indeed the linear matrix perturbation before inversion is $\sum D_b y_b v_bv_b^T$. The second Neumann term yields the product above. The factor $-U_i/p_i$ for a column output has log derivative $-2$ in $\ell_i$, explaining rule 1 in the mixed terms. The second-order input perturbations have half the linear multiplier on an edge and its negative half on a column. For the pure column term one differentiates $C_i/(p_i C_i+s^2)$ twice in $\log p_i$, with $C_i=G_{ii}^{-1}-U_i$ independent of $p_i$ when $z_i$ is fixed. This also gives the exception in (6).

To use the $e$ variables, make the substitution to order two
$$
      r_i=e_i\ell_i+\Delta e_i+\tfrac12 e_i\ell_i^2+\ell_i\Delta e_i .
$$
All other input changes from the log ratios are linear in the log variables. Thus (5) allows the full quadratic calculation by integrating the outer-pair coefficients against the vector of possible middle factors, and then doing matrix products with the chosen input and output changes. The products with $T$ and $W$ precede the sum of absolute values. In the rule for the middle edge one may use
$$
 w(B_{bb}-1/w)=-\frac{FH/(F+H)}{w+FH/(F+H)}
$$
to avoid subtracting two near-equal quantities. When the edge is an endpoint of the ordered triple, add back the outer-pair term.
