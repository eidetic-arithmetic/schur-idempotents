# Transporting the cuts from one side

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Here is a second way of transporting an error between [the Grams in the cut inequalities](ray-cuts.md). It weights the smaller of two indices. In particular its entries do not acquire a large factor from the distance to the second index.

Use the bare reference at the same price, with $a=-\log q$, $M_0=Y_0\nabla$, $\nabla\delta_k=\delta_k-\delta_{k+1}$. Write $E=X-X_0$. More generally let $E$ be symmetric with zero diagonal and uniformly exponentially decreasing entries. Put
$$
 F_{ij}=E_{ij}/\sinh(a(j-i))\quad(i\ne j),\qquad F_{ii}=0,
 \qquad c_k=\sum_{i\le k<j} F_{ij}.
$$
The partial fractions in the cut proof give
$$
 e_k=(M_0^* E M_0)_{kk},\qquad
 e=-\tfrac12 t\sinh(a)X_0 c,\qquad
 c=-\frac{2}{t\sinh(a)}Y_0 e.                                       \tag{1}
$$
For the actual $E$, $e_k=\|X^{1/2}(Y-Y_0)v_k\|^2$.

## The operation

Let $R_i$ be increasing and positive, $d_i=R_i-R_{i-1}$. For $i<j$ put
$$
 E'_{ij}=R_i E_{ij}+
        d_i\sum_{k<i}\frac{\sinh(a(j-i))}{\sinh(a(j-k))} E_{kj},       \tag{2}
$$
and take $E'$ symmetric with zero diagonal. The fraction is at most $q^{i-k}$, so $|E'_{ij}|/R_i$ decreases exponentially with $j-i$. Then $c'_m=R_m c_m$ exactly. Indeed in the cut sum the coefficient of $F_{kj}$ is $R_k+\sum_{k<i\le m}d_i=R_m$. The same computation applies to the smaller sum over $i\le m$ and $j>n$ for fixed $m<n$. If $R_{i+k}/R_i\lesssim e^{bk}$ for some $b<2a$ and all $k\ge0$, the direct formula for $e'$ still converges absolutely and gives
$$
                              e'=X_0 R Y_0 e .                      \tag{3}
$$
For example in the partial fractions one sums $X_0$ against cut sums dominated by a constant times $R_i$.

## The zero-cut subspace

Suppose $c=0$. Then $\sum_j F_{ij}=c_i-c_{i-1}=0$ and
$$
 B_{kl}=-\sum_{i\le k,\ j>l} F_{ij}\quad (k<l),\qquad B^*=-B
$$
gives $F=\nabla B\nabla^*$. This follows by differencing, also at neighboring sites since the formula on the diagonal gives $-c_k=0$. The operation (2) is just
$$
                              B'_{kl}=R_{\min(k,l)} B_{kl}.          \tag{4}
$$
There is a simple formula for the entire matrix of edge entries as well,
$$
       (M_0^* E M_0)_{kl}
         =\cosh^2(a/2)\sinh(a(l-k))(X_0 B X_0)_{kl}.                \tag{5}
$$

To prove this let $D_i=e^{ai}$, $D^e_k=e^{a(k+1/2)}$. Then
$$
             E=\tfrac12(D^{-1} F D-D F D^{-1}).
$$
By the bare formula $(M_0)_{ik}=t\sinh(a/2)/(2\sinh(a(k+1/2-i)))$ we have
$$
 \nabla^*D^{-1} M_0 D^e=\nabla^*D M_0(D^e)^{-1}
                           =\cosh(a/2) X_0.
$$
Indeed before left differencing the two kernels are proportional to $(1-q^{2(k-i)+1})^{-1}$ and that same expression minus one. Substitution gives (5). These manipulations can be made entrywise. In particular $|B_{kl}|$ decreases faster than $q^{|k-l|}$ by the exponential decay of $E$, and $D^{\pm1} F D^{\mp1}$ have exponential decay too. For a general $E$, removing just the entries $\sinh(a)c_i$ at $i,i+1$ and their transposes gives an error in this zero-cut subspace.

## A sign for the upper triangular part

Assume $.763<q<.769$. Write $A,A'$ for the strict upper parts of $E,E'$. On a stationary line with column masses $p_i$ as in the [whole-line assumptions](ray-rigidity.md#two-sided-profiles), take
$$
 d_i=1/p_i,\qquad R_i=\sum_{k\le i}d_k.
$$
Here $R$ is defined from the column masses, in contrast to the resistance defined from the forward edges. With $\tau$ denoting the expectation of the central diagonal, we have
$$
                   \tau P A'Y_0 A^* \ge
             \tau (P R-I/2) A Y_0 A^*.                              \tag{6}
$$
We assume real entries and stationarity of $E$ together with the profile up to overall mass scaling. The same inequality summed over the line holds for a finitely supported $E$.

### A contraction

For each integer $i$ let $D^{(i)}$ be diagonal on the line, with entries
$$
 D^{(i)}_j=
 \begin{cases}
   \sinh(a(j-i))/\sinh(a(j-i+1)),&j>i,\\
   0,&j\le i.
 \end{cases}
$$
We claim $D^{(i)} Y_0 D^{(i)}\preceq Y_0$. By translation take $i=0$ and denote the entries by $D_j$. First use $Q_{jk}=q^{|k-j|}$. For $j,k\ge0$ the matrix $Q_{jk}(1-D_jD_k)$ after multiplication at both indices by $\sinh(a(j+1))$ is
$$
 \frac{\sinh a}{2}
        \left(q^{-2\min(j,k)-1}-q^{2\max(j,k)+1}\right).
$$
Put $f_j=q^{-2j-1}$, $g_j=q^{2j+1}$, $h_j=f_j+g_j$. The expression in parentheses is $h_{\min(j,k)}-g_j-g_k$. Evaluate on a real finitely supported vector $u$, using $s=\sum u_j$, $s_l=\sum_{j>l}u_j$ and $\Delta$ for forward differences. The resulting form is
$$
 (f_0-g_0)s^2+\sum_{l\ge0}(\Delta h_l\,s_l^2-2\Delta g_l\,s_l s).
$$
It is positive semidefinite by completing squares, since
$$
 \sum_{l\ge0}\frac{(\Delta g_l)^2}{\Delta h_l}
 =\sum_{l\ge0}\frac{(1-q^2)q^{6l+5}}{1-q^{4l+4}}
 \le\frac{(1-q^2)q^5}{(1-q^4)(1-q^6)}
 <\frac{1-q^2}q=f_0-g_0.
$$
The strict comparison uses $q^6<(1-q^4)(1-q^6)$ in the stated range. Including negative indices preserves positivity. Subtract $q^{-j}$ times the row at zero from row $j<0$, and likewise in the columns. The cross block vanishes, and the negative part is the Schur complement at zero in the original positive matrix $Q$ restricted to $j\le0$. Positivity of $Q$ follows, for example, by its geometric moving-average factorization.

Finally $Y_0$ is a positive sum of kernels $(q^{2r+1})^{|k-j|}$ for $r\ge0$, by expanding the bare entries. The claim for each such kernel follows by the Schur product of the last comparison with $(q^{2r})^{|k-j|}$.

### Proof of (6)

Write $f_i$ for row $i$ of $A$, viewed as a vector. Introduce
$$
 (g_i)_j=\sum_{k\le i}\frac{\sinh(a(j-i))}{\sinh(a(j-k))} E_{kj}
       \quad(j>i),\qquad (g_i)_j=0\quad(j\le i).
$$
Then $g_i=f_i+D^{(i)}g_{i-1}$ and row $i$ of $A'$ is $R_{i-1} f_i+d_i g_i$. Using the $Y_0$ inner product,
$$
 2\langle f_i,g_i\rangle_{Y_0}
   =\|f_i\|_{Y_0}^2+\|g_i\|_{Y_0}^2-\|D^{(i)}g_{i-1}\|_{Y_0}^2
   \ge \|f_i\|_{Y_0}^2+\|g_i\|_{Y_0}^2-\|g_{i-1}\|_{Y_0}^2 .
$$
Take expectations, or sum over $i$, and use $p_i d_i=1$. This proves (6).

## The full identity

On a stationary line at price $t$ with $t_*\le t\le1.2751590669$ take $E=X-X_0$. Use any stationary choice of increasing weights $R_i\asymp1/p_i$ in the sense that $p_i R_i$ is stationary. Then
$$
 \begin{split}
 2\tau P E'Y_0 E+\tau P E Y_0 E' Y_0 E
   &=\mathbb E[(Y_0 R X_0 w)_i e_i]\\
   &\quad+\mathbb E[z_i(Y_0 E' Y_0)_{ii}] .                          \tag{7}
 \end{split}
$$
Here $w$ inside the matrix product denotes the vector of forward row masses. In particular the entry on the right is the transported weight of the nonnegative row error $e_i$ of (1).

Indeed with $S=Y_0 L Y_0-P$ one has
$$
                S=Y_0 E P+P E Y_0+Y_0 E P E Y_0 .
$$
The left side of (7) is $\tau E' S$, by symmetry and moving the factors. Since $E'$ has zero diagonal, the right side follows from $L=\nabla W\nabla^*+\operatorname{diag}(z_i)$ and (3).

For convergence use the [pointwise ratio bound](ray-ratio.md). Since the resistance from $w$ is comparable to $1/p_i$, we have $R_{i+n}/R_i\lesssim (5/3)^n$ for $n\ge0$, and $q^2(5/3)<1$. In particular the kernels obtained from $Y_0,X_0$ by conjugating by $R^{1/2}$ or $R^{-1/2}$ still decrease exponentially. The same holds for $X$ by the electrical resolvent estimate $|X_{ij}|\lesssim (p_j/p_i)^2$ for $j\ge i+2$. Indeed the electrical Green entry is bounded by $C/p_i$ times $\min(1,p_j^2/s^2)^2$ using the last two transmissions, so multiply by $s^2/(p_i p_j)$ and integrate. Also $R^{-1/2} E' R^{-1/2}$ has exponential decay by (2). These estimates justify all rearrangements by absolute summability in the relative indices. For moving the factors in (3) use directly $\sum_j|(X_0)_{ij}|w_j\lesssim w_i$ and the absolute summability of $Y_0$.

For the choice of weights in (6), the [full quadratic estimate](ray-half.md) handles the lower and mixed terms as well. This leaves the cubic term and the two terms on the right of (7).

## Positivity of the transported Gram

There is a further sign that works with arbitrary increasing weights, including the weights in (6). Given the Gram $X$ of a translated profile in the same price range, let $X'$ have diagonal entries $tR_i$ and use (2) off the diagonal with $X$ in place of $E$. Then
$$
                      X'\succeq .084\,\operatorname{diag}(d_i).       \tag{8}
$$
The same holds for $X_0$. In fact this assertion needs just $4/\pi<t\le1.27516$, $.763<q<.769$, the column and edge equalities, nonpositive off-diagonals in $X$ and nonpositive products $v_i^*Yv_j$ for distinct edges. These sign assumptions hold by electrical elimination as in [the cut proof](ray-cuts.md#controlling-the-scalar-terms). We assume $X$ bounded and strictly positive with bounded inverse, and interpret (8) on finitely supported vectors. No stationarity is required.

Write $X'$ as a positive sum of the original $X$ times $\lim_{i\to-\infty}R_i$, and of matrices $d_m Q_m$ supported on $[m,\infty)$. The matrix $Q_m$ agrees with $X$ there except in the off-diagonal entries of its first row and column. Its first row at $j>m$ is
$$
 (Q_m)_{mj}=X_{mj}+\sum_{k<m}\frac{\sinh(a(j-m))}{\sinh(a(j-k))} X_{kj}.
$$
This follows by summing the increments in (2). We prove $Q_m\succeq .084\,\delta_m\delta_m^*$.

### Compression at a single site

Split into the two intervals $I=(-\infty,m]$ and $J=(m,\infty)$. Write $s=.769$ and take $g_k=s^{m-k}$ on $I$. Since the transmission factors above are at most $q^{m-k}$, the vector $h=-(Q_m)_{Jm}$ satisfies $0\le h\le-X_{JI}g$. Also $(X_{JJ})^{-1}$ has nonnegative entries by expanding in a geometric series around a sufficiently large diagonal matrix. Hence by Schur complementation,
$$
 h^*(X_{JJ})^{-1}h
 \le g^* X_{IJ}(X_{JJ})^{-1}X_{JI}g
 =g^*X_{II}g-g^*(Y_{II})^{-1}g.                                      \tag{9}
$$
We give bounds $1.347$ and $.158$ for these last two terms from above and below, respectively. Since $t>1.273$ this proves (8).

For the second bound use $f=\sum_{k<m}s^{m-1-k}v_k$, supported on $I$. Then $|g^* f|=1/(1+s)$, and
$$
 f^*Yf\le t(1-.458s)/(1-s^2).
$$
Indeed $-v_k^*Yv_{k+1}/t\ge 2/t^2-1>.229$ by testing $v_k-v_{k+1}$ against the shared column, and all more distant terms are nonpositive. Cauchy gives $g^*(Y_{II})^{-1}g\ge(1-s)/((1+s)t(1-.458s))>.158$.

### Signed trial for the first bound

Restrict to the $29$ columns with center $m$. Let $b$ be the restriction of $g$, extended by zero to the right, and $V$ the incidence matrix with these $29$ rows and the $28$ internal edges as columns. For trial masses $p,w$ on the columns and edges use
$$
 D=\operatorname{diag}(p)-bb^*,\qquad W=\operatorname{diag}(w).
$$
If $D$ is positive definite and $w>0$, the [trace trial](ray-cuts.md#prices-between-known-equality-sites) applied to $D$ and $V W V^*$ gives
$$
 g^*X_{II}g
 \le t\left(\sum p+\sum w+\frac{s^{30}}{1-s^2}\right)
             -2\operatorname{Tr}\sqrt{W^{1/2}V^*D V W^{1/2}}.
$$
The geometric tail uses the off-diagonal signs, discarding all cross terms involving at least one omitted coordinate.

The [rational checker](ray-compress.py) uses trial masses and lower bounds on the $28$ square roots in units of $10^{-4}$. Run with standard Python 3.

~~~sh
python3 -B ray-compress.py
~~~

It checks $D>0$ by $\sum b_i^2/p_i<1$. To count the eigenvalues of the matrix under the square root below $x^2$, use the number of negative eigenvalues of
$$
 \begin{pmatrix}
  V^*\operatorname{diag}(p)V-x^2W^{-1}& V^* b\\
  b^*V &1
 \end{pmatrix}.
$$
Indeed taking the Schur complement at the last coordinate and applying diagonal congruence by $W^{1/2}$ gives the desired shift. The checker instead eliminates the tridiagonal block first, counting negative pivots and updating the last column and final pivot in the same elimination. Every pivot used is checked nonzero. This verifies all $28$ lower bounds, and the resulting upper bound is strictly below $1.347$.

In (7), this gives a lower bound on the cubic term,
$$
 \tau P E Y_0 E' Y_0 E
 \ge \tau P E Y_0\big(.084\operatorname{diag}(d_i)-X_0'\big) Y_0 E.
$$
Both sides here are finite by the same conjugated kernel bounds as in (7).
