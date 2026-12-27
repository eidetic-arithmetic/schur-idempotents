# A linear transport preserving the singleton tests

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use a stationary law as in [the left transport](ray-half.md), with its notation $R_i=\sum_{j\le i}1/p_j$, $d_i=1/p_i$, $B=Y^\circ$, $a=-\log q$, $t_*\le t\le1.2751590669$. The statement here concerns the **linear** constraints of [the singleton lift](ray-shunt-lift.md).

Let $E$ be any stationary real symmetric matrix with zero diagonal, uniformly exponentially decreasing entries and zero cut sums
$$
                \sum_{i\le m<j}\frac{E_{ij}}{\sinh(a(j-i))}=0
               \qquad\text{for every }m .                            \tag{1}
$$
Take its left transport $E'$,
$$
 E'_{ij}=R_i E_{ij}+d_i\sum_{k<i}
          \frac{\sinh(a(j-i))}{\sinh(a(j-k))}E_{kj}\qquad(i<j).
$$
Use $h(F)=\operatorname{diag}(B F B)$ and the symmetric matrix
$$
 (D\eta)_{i,i+1}=s_1(\eta_i+\eta_{i+1}),\qquad
 (D\eta)_{i,i+2}=-s_2\eta_{i+1},\qquad s_k=\sinh(ka),
$$
with all other upper and diagonal entries zero. Let $J=hD$, invertible by [the convolution lemma](ray-shunt-lift.md#an-invertible-scalar-convolution), and put
$$
 \lambda_i=R_{i-1}-.30d_{i-1},\qquad
        \widehat E=E'+D J^{-1}\left(\lambda h(E)-h(E')\right).
$$

**Theorem.** Assume $5/8\le p_{i+1}/p_i\le 1$ throughout. Then $\widehat E$ satisfies (1) and $h(\widehat E)=\lambda h(E)$, and with $u_i(n)=E_{i,i+n}$, $n\ge1$,
$$
       \tau P\widehat E B E\ \ge\ .10\,\mathbb E\|u_i\|_B^2.         \tag{2}
$$
The two constraints are immediate from the definitions and the cut identity. The lower bound is a test on the zero-cut subspace. For a nonlinear error $E=X-X^\circ$, the cut sums and the change from $h(E)$ to $\operatorname{diag}(B-Y)$ still contribute quadratic errors before the pairing.

## Two lower bounds

First, under the given ratio hypothesis,
$$
                 \tau P E' B E\ge1.84\,\mathbb E\|u_i\|_B^2.          \tag{3}
$$
Indeed $p_i R_i\ge 8/3$ and $R_i/R_{i-1}\le8/5$. In [the proof for the left transport](ray-half.md#the-two-halves-of-a-row) use the improved contraction from [the variable-weight criterion](ray-flex.md#verification), $1+2\beta=1.68$, and take $s=.30$, $C=.69$, $L=1.265>\sqrt{8/5}$. For (8) there take $\epsilon=0$ and only the endpoints $x=0,3/8$. The [checker](ray-lift.cpp) below verifies those inequalities using the same tail estimates. This gives (3).

Write $G=J^{-1}$. To bound the new term, split $E'$ as $\sum_k d_k Q_k(E)$, where $Q_k(E)$ is the transport for the step function $R_i=\mathbf1_{i\ge k}$. In particular $Q_0(E)$ agrees with $E$ on the strict positive indices, has zero entries with either index negative and at $0,j$ has
$$
 Q_0(E)_{0j}=E_{0j}+\sum_{i<0}\frac{s_j}{s_{j-i}}E_{ij}\qquad(j>0).
$$
For the step at zero put
$$
 \xi_\ell=\left(\mathbf1_{\ell>0}-.30\mathbf1_{\ell=1}\right)h(E)_\ell
                       - h(Q_0(E))_\ell,\qquad \eta=G\xi .
$$
Let $y_m=(\eta_{m-1},\eta_m,\eta_{m+1})$ and take $Z_m$ the three pairings of row $m$ of $E$ in the $B$ metric against the translates to $m$ of
$$
 s_1\delta_{-1}-s_2\delta_{-2},\qquad
 s_1(\delta_{-1}+\delta_1),\qquad s_1\delta_1-s_2\delta_2 .
$$
Then by stationarity
$$
 \tau P(\widehat E-E')B E =
       \sum_m\mathbb E\left[\frac{p_m}{p_0}\langle y_m,Z_m\rangle\right].
                                                                        \tag{4}
$$
For example in a term from $d_k$ evaluated at row zero, translate by $-k$ and set $m=-k$. We give absolute summability bounds below. The [cut formula](ray-minimum.md#the-operation) applies to each step separately.

For each $m$, $p_m/p_0$ is between $(5/8)^m$ and $1$. Denote the midpoint of this interval by $a_m$, its half-width by $b'_m$. Fix any positive definite real three by three matrices $H_m$ and $T$. We may first restrict (4) to $-7\le m\le15$, and replace the linear maps $y_m,Z_m$ by finite approximations below. With these replacements, a lower bound follows by paying
$$
 \frac12\sum_m b'_m\,\mathbb E
        \left[y_m^* H_m y_m+ Z_m^* H_m^{-1} Z_m\right]
$$
for replacing each ratio by $a_m$. This removes all dependence on the mass profile in this part of the estimate.

## Fourier variables

Test the shift at frequency $\theta$, writing $w=e^{\mathrm i\theta}$. Thus $u_i=w^i u$ for a complex vector $u=(u_n)_{n\ge1}$. Constraint (1) is
$$
             c u=0,\qquad c_n=\frac{s_1}{s_n}\sum_{j=1-n}^{0}w^j.
$$
For the symbols of $y_m,Z_m$ use $w^{-m}y_m,w^{-m}Z_m$, denoted by $Y_m u,Z u$, respectively. In particular $Z$ is independent of $m$ and the rows of $Y_m$ are the corresponding three symbols of $\eta$ multiplied by $w^{-m}$. The mean contribution in (4) now uses $Y=\sum_m a_m Y_m$. We bound $-\operatorname{Re}\langle Yu,Zu\rangle$ by
$$
                 \frac14\|T^{1/2}Yu-T^{-1/2}Zu\|^2.
$$
Stack the symbols of $\eta_j$ for $-8\le j\le16$ in order, followed by $Z$ and $Y$, as the rows of a matrix $F$. Let $K$ be the positive semidefinite matrix in this row space for which
$$
 \begin{aligned}
 (F u)^*K(F u)={}&\tfrac14\|T^{1/2}Yu-T^{-1/2}Zu\|^2\\
 &+\tfrac12\sum_m b'_m
       \left[(Y_m u)^*H_m(Y_m u)+(Zu)^*H_m^{-1}Zu\right].
 \end{aligned}                                                         \tag{5}
$$
The phases in $Y_m$ cancel from these individual squares, so $K$ is independent of $\theta$.

It suffices to prove the corresponding bound on each frequency. Indeed translation of the stationary random variables acts by a unitary on $L^2$. The spectral theorem applies to these series in the shift with values in the half-line Hilbert space, and (1) imposes $cu=0$ in every spectral fiber up to a null set. The relevant coefficients are absolutely summable. In particular bounds on the omitted operators valid in this norm give bounds on the corresponding $L^2$ norms even before removing the mass ratios.

### Symbols of the correction

Write $B_{ij}=b_{|i-j|}$, $b_d=t q^d/2+z_d$, where $z_d$ is the [bare residual series](ray-half.md#verification-of-8). Use
$$
 B_0=t/2,\qquad B_1=\tfrac t2(1-q)q/(1-q^3),\qquad
 \Delta_{ij}=b_i b_j-B_0^2 q^{i+j}-B_0B_1 q^{i+j}(q^{2i}+q^{2j}).
$$
In the next formulas we may add an arbitrary Laurent multiple of $c$ to each row since $cu=0$. For $\ell=-d\le0$ use the row with entries
$$
 f_{-d,n}=-2\sum_{i\ge0}w^i \Delta_{d+i,d+i+n}
       -2\sum_{k=1}^{n-1} w^{-k}\frac{s_{n-k}}{s_n}\Delta_{d,d+n-k}.
                                                                        \tag{6}
$$
Indeed direct expansion gives this expression with $b_i b_j$ in place of $\Delta_{ij}$. The two subtracted parts vanish on $cu=0$. For the first, at $i\ge0$ use $q^{2i+n}=\frac{s_1}{s_n}\sum_{j=0}^{n-1}q^{2(i+j)+1}$. For the second use
$$
 q^{4i+n}(1+q^{2n})=
          \frac{s_1}{s_n}\sum_{j=0}^{n-1}q^{4(i+j)+1}(1+q^2).
$$
For $i=-k$ in the crossing terms use the same identities at $i=0$, gap $n-k$, and multiply by $s_{n-k}/s_n$. This proves that each subtracted part is its entry at $n=1$ times $c_n$.

For $\ell>0$, direct expansion gives
$$
 \begin{aligned}
 f_{\ell,n}={}&2\sum_{i\ge0}w^{-n-i} b_{\ell+n+i} b_{\ell+i}\\
   &+2\sum_{k=1}^{n-1}w^{-k} b_{|\ell-n+k|}
      (b_{\ell+k}-\tfrac{s_{n-k}}{s_n}b_\ell)\\
   &-.60\mathbf1_{\ell=1}\sum_{i\in\mathbb Z}w^{i+1} b_{|i|}b_{|i+n|}.
 \end{aligned}                                                         \tag{7}
$$
For every $\ell$ take $\xi_{\ell,n}=f_{\ell,n}-f_{\ell,1}c_n$. These rows represent the step source $\xi$ in (4). They give the symbols of $\eta$ by convolution with $G$ in the $\ell$ index.

## Truncating the symbols

To cover all $q$ in $[.763,.769]$, normalize $B$ for this calculation by using $t'=1.27517$ in the series for $B$ in place of $t$. This multiplies both sides of (2) by the same factor and leaves $G\xi$ unchanged. The bare price at $.763$ is less than $1.27517$ by the [series for its inverse square](lambert.tex#L303-L376), taking just the terms through $j=100$. It decreases with $q$. Thus the normalized $B_+^{-1}\preceq 2.6 I$ by the argument in [the earlier estimate](ray-half.md#verification-of-8). In particular a bound in ordinary row norm acquires a factor at most $1.62$ in the dual $B_+$ norm.

In bounds on series use $q\le Q=.769$, $s=8/5$, $W_m=s^{\max(0,-m)}$. For a row of symbols use the norm
$$
     \|f\|_a=\left(\sum_n\left(\sum_k |f_{nk}|\right)^2\right)^{1/2}
        \qquad\text{when } f_n=\sum_k f_{nk} w^k.
$$
For sequences of rows use the sum of these norms with weights $W_m$. This weighted absolute norm bounds convolutions in $m$ by submultiplicativity of the weights.

### Error in the source and in the convolution

Use $b_j\le1.3q^j$, $z_j\le .7q^{3j}$, $p_j'=z_j-B_1 q^{3j}\le.7q^{5j}$ from the mixture formula for $B$. For $i\le j$,
$$
 0\le\Delta_{ij}=z_i z_j+B_0(q^i p'_j+q^j p'_i)\le 1.4q^{5i+j}.
$$
The sums of absolute Laurent coefficients for $\xi_{\ell,n}$ are bounded by
$$
 8(n+1) q^{6d+n}\quad(\ell=-d\le0),\qquad
 26(n+1)q^{2\ell+n}\quad(\ell>0).
$$
These bounds hold for the full or truncated rows below. In (6), after removing $q^{6d+n}$, the two sums cost at most $2.8/(1-Q^6)$ and $2.8(n-1)$. In (7), after removing $q^{2\ell+n}$, the first sum costs at most $8.3$. Each crossing term costs at most $5.2$, using, for $j=n-k$,
$$
 \left|b_{\ell+k}-\tfrac{s_j}{s_n}b_\ell\right|
 \le q^k z_\ell+b_\ell q^{2j+k}.
$$
The last sum costs at most $1.8(n+4)$ since $\sum_i q^{|i|+|i+n|}=q^n(n+1+2q^2/(1-q^2))$. In subtracting $f_{\ell,1}c_n$ use $|c_n|\le n q^{n-1}/(1+q^2)$ for $n\ge2$. The first entry cancels exactly.

Take $1\le n\le72$, $|\ell|\le40$ and $i\le42$ in the first sums of (6) and (7). In the last sum of (7) use $-n-42\le i\le42$. Put $U(k)=\sum_{n\ge k}(n+1)Q^n$. The weighted norm of the full or truncated source is at most $50 U(1)<890$. The error from these omissions is at most
$$
 50 U(73)+
 \left(\frac{8(s Q^6)^{41}}{1-s Q^6}
       +\frac{26 Q^{82}}{1-Q^2}+\frac{500 Q^{86}}{1-Q^2}\right)U(1)
   <.000085.
$$
Here the last term covers the $i$ truncations, including the first-entry subtraction. Indeed every first sum has tail bounded by its geometric majorant times $Q^{86}$, and in the last sum both outer tails begin at distance $43$ from the central interval $[-n,0]$.

Put $C=I-J/J_0$ in the convolution algebra. We use $J_0>.37$, $-J_1<.07 J_0$ checked below, and $0<-J_j\le(-J_1)q^{6(j-1)}$ for $j>0$ by the [sign argument](ray-shunt-lift.md#proof-of-the-signs). Thus $C$ has absolute norm with weights $W_m\gamma^{|m|}$ at most
$$
 \beta(\gamma)=.07\left(\frac{\gamma s}{1-\gamma s Q^6}
                               +\frac{\gamma}{1-\gamma Q^6}\right)
       \qquad(\gamma=1,\ 1.9).
$$
For $G=\sum_{j\ge0}C^j/J_0$ we therefore have $\|G\|_W<3.64$. Approximate by powers $0$ through $25$, omitting steps of length greater than $20$ and projecting to $[-36,36]$ after each step from zero. The error in $W$ norm is at most
$$
 \frac1{.37}\left[
 \frac{\beta(1)^{26}}{1-\beta(1)}
 +\frac{.07}{(1-\beta(1))^2}\left(
 \frac{s(s Q^6)^{20}}{1-s Q^6}+\frac{Q^{120}}{1-Q^6}\right)
 +\frac{1.9^{-37}}{(1-\beta(1.9))(1-\beta(1))}
 \right]<1.1\cdot10^{-9}.
$$
The middle term sums over one distinguished long step. The last bounds paths exiting the projection by counting the prefix ending outside with weights $W_m 1.9^{|m|}$ and the suffix with weights $W_m$.

Consequently the full and approximate $\eta$ have weighted norm below $3300$ and their difference below $.00032$. This gives absolute convergence in (4), also directly for the expansion of $h(E')$ in steps since $s q^2<1$. More explicitly $p_i R_i$ is uniformly bounded, $R_j/R_i\le s^{(j-i)_+}$, and the terms at $j,k$ of $p_i h(E')_i$ are bounded in absolute value by a constant times $q^{|i-j|+|i-k|}s^{(\min(j,k)-i)_+}$. This bound works also with absolute values in the step decomposition since $d_j\ge0$. The convolution with $G$ then converges absolutely by the $W$ bound and symmetry.

### The pairing error

The three-vector $y_m$ costs a factor $2+s=3.6$ after summing with weights $W_m$. The operator $Z$ has norm at most $3$ on the $B_+$ space. Indeed the whole row with two halves $u_n,w^{-n}u_n$ has $B$ norm at most $2\|u\|_B$ by the triangle inequality. The squared $B$ norms of the three test vectors sum to less than $2.25$ by $s_1<.275$, $s_2<.57$, $b_0<1.3$ and positivity of the entries of $B$. Omitting terms $n>72$ in $Z$ costs at most $3\sqrt{3} Q^{71}/\sqrt{1-Q^2}<7\cdot10^{-8}$ in ordinary norm by the same series estimates.

In units of $\mathbb E\|u_i\|_B^2$ the total error in (4) for these replacements is thus at most
$$
   3\cdot3.6\cdot1.62\cdot.00032
       +7\cdot10^{-8}\cdot3.6\cdot2.6\cdot3300<.008 .
$$
Use Cauchy–Schwarz in $L^2$ with the bound $p_m/p_0\le W_m$. For the remaining restriction to $-7\le m\le15$, let $G',\xi'$ denote the finite approximations prescribed above, and put
$$
 v_k=\sum_\ell |G'_{k-\ell}|\|\xi'_\ell\|_a,\qquad
 D_0=\sum_{m\notin[-7,15]}W_m
                   \left(\sum_{j=-1}^1 v_{m+j}^2\right)^{1/2}.
$$
The additional error is at most $3\cdot1.62 D_0$ by applying the full $Z$ bound to the truncated input.

## Verification of the finite quadratic estimate

All symbols $c,F$ in this section denote the finite approximations on the first $72$ inputs, extended by zero elsewhere. In particular $c$ now denotes the truncated row. We describe a positive semidefinite upper bound that accounts for projection to a cut constraint.

For an anchor $q_0$, put $A'$ equal to the bare Gram with its coefficient scale set to $t'$ instead of the bare price at $q_0$. Then $A'\succeq B(q_0)^{-1}$ by the normalization above. Use the finite $72$ by $72$ principal section of
$$
     T_0=A'_{++}-A'_{+,U}(A'_{U,U})^{-1}A'_{U,+},\qquad
                       U=\{0,-1,-2,-3\}.
$$
This bounds the same section of $B_+(q_0)^{-1}$ from above, by minimizing the $A'$ form over the omitted indices in $U$ alone. Define the functions of $\theta$
$$
 z=cT_0 c^*,\qquad
 f=\operatorname{tr}(K F T_0 F^*),\qquad
 b=c T_0 F^* K F T_0 c^* .
$$
The finite checks at the anchors give
$$
        (f-1.68)z-b<0,\qquad b<.70.                                \tag{8}
$$
Put $d=F T_0 c^*/z$. Since $z\ge1/b_0\ge1/1.3$ by $c_1=1$ and Cauchy–Schwarz, $\|d\|_K\le1.1$. For any complex $u$,
$$
 \|(F-d c)u\|_K^2
 \le \operatorname{tr}\big(K(F-d c)T_0(F-d c)^*\big)
                          \|u\|_{B(q_0)}^2
       = (f-b/z)\|u\|_{B(q_0)}^2.
$$
The first inequality bounds the squared operator norm by the squared Hilbert–Schmidt norm. No truncation of the input $u$ is required.

### Between anchors

Use $16$ equal subintervals of $[.763,.769]$ with anchors at both endpoints, so the spacing is $\delta=.006/16$. On each subinterval the checker gives
$$
      \|F''\|_{B(q)\to K}<8000,\qquad
      \|c'\|_{B(q)\to\mathbb C}<17,\qquad D_0<.001,                    \tag{9}
$$
where derivatives are with respect to $q$. In fact these first two bounds use only the conversion $B(q)_+^{-1}\preceq 2.6 I$ so also apply to a derivative evaluated at a different parameter in the same subinterval.

For either neighboring anchor $q_0$, the norm at that anchor is at most the norm at $q$ divided by $1-25\delta$. To see this consider the spectral density of $B$,
$$
     \frac{t'}2\sum_{j\ge0}\beta_j
          \frac{1-r_j^2}{1-2r_j\cos\theta+r_j^2},\qquad
    \beta_j=\frac{(1-q)q^j}{1-q^{2j+1}},\quad r_j=q^{2j+1}.
$$
Since $\beta_j^{-1}=\sum_{l=-j}^j q^l$, the absolute logarithmic derivative of a summand is at most
$$
 \frac j q +\frac{2(2j+1)q^{2j}}{1-q^{4j+2}}
       \le \frac j q +5.1
$$
by $\sinh x\ge x$ and $q\log(1/q)>1/5.1$. The density is at least $1/2.6$, whereas its series with the extra factor $j$ is at most
$$
      .64\cdot .237\frac{1+Q^3}{(1-Q^3)^2}\frac{Q}{(1-Q)^2}<11.
$$
Thus its logarithmic derivative in absolute value is below $50$, giving the stated factor by integration and $e^x\le1/(1-x)$.

For an input satisfying the full cut constraint at $q$, the error in the truncated $c(q)u$ has modulus at most $.00003\|u\|_{B(q)}$ by $1.62\sum_{n>72}n Q^{n-1}<.00003$. Interpolate $F$ linearly between the neighboring anchors. For the anchor terms use (8) and the residual of $c$ bounded by the truncation error plus the distance to that anchor times the derivative bound. The weighted mean distance is at most $\delta/2$. The interpolation remainder uses (9) times $\delta^2/8$ by the scalar interpolation bound applied to all pairings. Combining gives
$$
 \frac{\|F u\|_K}{\|u\|_{B(q)}}\le
    \frac{\sqrt{1.68}}{1-25\delta}
       +1.1\left(.00003+17\delta/2\right)+8000\delta^2/8.
$$
The square of this bound plus $.008+3\cdot1.62\cdot.001$ is below $1.74$. Therefore (4) is at least $-1.74\,\mathbb E\|u_i\|_B^2$ by (5) and the pairing error bounds. Together with (3) this proves (2).

### Reproducing the finite checks

Run [the checker](ray-lift.cpp) in this directory with [the test matrices](ray-lift.dat) and [the left transport code](ray-half.cpp) present,
~~~sh
leancap-run bash -c 'g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off ray-lift.cpp -o /tmp/ray-lift && /tmp/ray-lift'
~~~

The interval conventions are those of [the previous checker](ray-half.md#verification-of-the-scalar-inequalities). The first line of the data gives $T$, the remaining lines give $H_m$ for $-18\le m\le18$, with only the needed indices used. Each line is the lower triangle in row order. The stored binary64 constants may be arbitrary, since positivity of the leading minors is checked before inversion. Square root upper bounds are checked by squaring.

The routine for (3) checks also $J_0>.37$ and $-J_1<.07J_0$ on $100$ equal subintervals. For the finite convolutions $J_j$ the code uses the two sequences $A_n,B_n$ from [the sign computation](ray-shunt-lift.md#proof-of-the-signs). To evaluate $-J_j=A_j B_{j-1}-B_j A_{j-1}$, expand after removing the leading terms $A_j^0,B_j^0$ indexed by $r=0$ in those series. Their product cancels. For $A_n-A_n^0$ use $q^n(z_n-q z_{n+1})$ and for $B_n-B_n^0$ use $q^{-n}(p'_n-p'_{n+1}/q)$. The bare remainder series used here are
$$
  z_n=\frac{t'}2 (1-q)\sum_{j\ge n}\frac{q^{3j+1}}{1-q^{2j+1}},
   \qquad
  p'_n=\frac{t'}2 (1-q)\sum_{j\ge n}\frac{q^{5j+2}}{1-q^{2j+1}} .
$$
The omitted tails for $j\ge182$ are bounded by $10^{-55}$, and their first and second derivatives by $10^{-48}$. Indeed each summand and either derivative there are bounded by $100(j+1)^2 Q^{3j}$ by the product rule. All other operations on derivatives use the product and quotient rules in interval arithmetic.

The inequalities (8) use products of finite Laurent polynomials. Bound $b$ by the sum of absolute coefficients. The first left side has real symmetric coefficients $a_j$, hence equals $a_0+2\sum_{j\ge1} a_j T_j(x)$ with $x=\cos\theta$ and Chebyshev polynomials $T_j$. Use the recurrence with values intersected with $[-1,1]$ on a grid of $1024$ equal parts in $x$. Add $2\sum_{j\ge1} j^2|a_j|/1024$ for the derivative error since $|T_j'|\le j^2$. For (9) use the norm $\|\cdot\|_a$ on every row of each derivative, bounding the squared $K$ form by taking absolute values termwise.
