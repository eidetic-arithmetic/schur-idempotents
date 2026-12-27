# Prescribing the singleton terms after cut transport

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use [the one-sided transport notation](ray-minimum.md), at $t_*\le t\le1.2751590669$. In particular $.763<q<.769$, $a=-\log q$ and $Y_0=X_0^{-1}$ denotes the bare inverse at the same price $t$. In this note a small correction supported only on the first two off-diagonals controls all singleton tests while leaving every edge test unchanged.

## An invertible scalar convolution

For a real vector $\eta$, define the symmetric matrix $D\eta$ by
$$
 (D\eta)_{i,i+1}=\sinh(a)(\eta_i+\eta_{i+1}),\qquad
 (D\eta)_{i,i+2}=-\sinh(2a)\eta_{i+1},
$$
with zero diagonal and zero entries at greater distances. All its cut sums vanish, since at any cut the nearest entry cancels the next two entries after dividing by the hyperbolic sines. Thus
$$
                 \operatorname{diag}(M_0^* D\eta\, M_0)=0,
                 \qquad M_0=Y_0\nabla .                              \tag{1}
$$
Here and below $\operatorname{diag}$ of a matrix denotes its vector of diagonal entries. The identity holds whenever $\eta$ is bounded, or grows at most like $(5/3)^{|i|}$, since $(5/3)q^2<1$.

Define $J\eta=\operatorname{diag}(Y_0 D\eta\, Y_0)$. This is convolution by a symmetric sequence $J_n$. We claim that $J_0>0$, $J_n<0$ for $n\ne0$, and the convolution inverse $G$ satisfies
$$
                         G_n>0,\qquad \sum_n2^{|n|}G_n<\infty.       \tag{2}
$$
Consequently (1) and the singleton prescriptions
$\operatorname{diag}(Y_0 D\eta\,Y_0)=f$ can be imposed simultaneously by $\eta=G f$ whenever $|f_i|\lesssim(5/3)^{|i|}$. In particular if $|f_i|\lesssim R_i$ where $R_i\asymp 1/p_i$ on the stationary line, then $|\eta_i|\lesssim R_i$ by the ratio bound in [the proof of (7)](ray-minimum.md#the-full-identity).

### Proof of the signs

Write $y_n=(Y_0)_{0n}$. Direct calculation gives
$$
 J_n=2\sinh(a)y_n(y_{n-1}+y_{n+1})-2\sinh(2a)y_{n-1}y_{n+1}.
$$
Set
$$
 A_n=q^n(y_n-q y_{n+1}),\qquad B_n=q^{-n}(y_n-q^{-1}y_{n+1})
 \quad(n\ge0).
$$
Then $J_0=A_0^2-B_0^2$ and
$$
                    J_n=B_n A_{n-1}-A_n B_{n-1}\quad(n\ge1).
$$
Use the bare series
$$
 y_n=\frac t2 \sum_{r\ge0}b_r q^{(2r+1)n},\qquad
 b_r=\frac{(1-q)q^r}{1-q^{2r+1}},\quad n\ge0.
$$
With $s_r=q^{2r+2}$, $u_r=(t/2)b_r(1-s_r)$ and $\gamma_r=b_{r+1}/b_r$, this says
$$
               A_n=\sum_r u_r s_r^n,\qquad B_n=\sum_r\gamma_r u_r s_r^n.
$$
All $u_r$ are positive. The $\gamma_r$ strictly increase to $q<1$ by their formula, whereas the $s_r$ strictly decrease. Thus
$$
 0<-J_n=
 \sum_{r<l}u_r u_l(\gamma_l-\gamma_r)(s_r-s_l)(s_r s_l)^{n-1}
 \le (-J_1)q^{6(n-1)} \qquad(n\ge1).
$$

For the size comparison let $c=y_1/t=y_0/t-1/2$, $u=q/(2(1+q+q^2))$. We have $.48<c<.51$ by the series for $y_0$ using $0\le r<50$ and the geometric remainder at most $q^{50}/(2(1-q))$ after dividing by $t$. It suffices to substitute the two endpoints since $b_r^{-1}=\sum_{j=-r}^r q^j$ is decreasing. Also $.162<u<.164$. These give
$$
 \begin{aligned}
 A_0/t &=1/2+(1-q)c>.610,&
 B_0/t &=1/2-(1-q)c/q<.356,\\
 A_1/t &=q((1-q)c+qu)<.191,&
 B_1/t &=(u-(1-q)c)/q^2>.068.
 \end{aligned}
$$
Hence $-J_1<.11J_0$, and
$$
 \sum_{n\ne0}2^{|n|}|J_n|
        \le \frac{4(-J_1)}{1-2q^6}<.76J_0 .
$$
The geometric series for the convolution inverse therefore converges in the indicated weighted absolute norm, using submultiplicativity. Its terms are nonnegative, with a strictly positive term at each entry. This proves (2).

## Exact identities without a positive singleton contribution

Let $E=X-X_0$, $U=Y-Y_0$, $b_i=Y_{ii}$, $b^\circ=(Y_0)_{00}$. As in [the transport identity](ray-minimum.md#the-full-identity), take a stationary line with $R_i\asymp 1/p_i$ increasing. Let $E'$ be the transport by (2) in that note, and choose arbitrary stationary multipliers $\lambda_i/R_i$ with $0\le\lambda_i\lesssim R_i$. Use
$$
 h(H)=\operatorname{diag}(Y_0 H Y_0),\qquad
 \widehat E=E'+D G\big(\lambda(b^\circ-b)-h(E')\big),
$$
where $\lambda$ acts by entrywise multiplication and $b^\circ-b$ is the vector with entries $b^\circ-b_i$. Then $\widehat E$ has zero diagonal and
$$
 h(\widehat E)_i=\lambda_i (b^\circ-b_i),\qquad
 \operatorname{diag}(M_0^*\widehat E M_0)=X_0 R Y_0 e,\qquad
                         e_i=\|X^{1/2}U v_i\|^2.
$$
Consequently
$$
 2\tau P\widehat E Y_0 E+\tau P E Y_0\widehat E Y_0 E
 +(t-b^\circ)\mathbb E[\lambda_i z_i]
     =\mathbb E[(Y_0 R X_0 w)_i e_i].                                 \tag{3}
$$
Indeed the sum of the first two terms is $\tau\widehat E(Y_0 L Y_0-P)$ by $XPX=L$. Apply the two displayed prescriptions to its edge and singleton terms, using $z_i(b_i-t)=0$. The third term is nonnegative by the geometric crossing. All traces converge as in the proof of the original identity, since the new summand is supported at distances one and two with entries $O(R_i)$.

The additional term $D G(\lambda(b^\circ-b)-h(E'))$ has an exact decomposition into a linear correction and a quadratic error,
$$
       D G(\lambda h(E)-h(E'))-D G\big(\lambda\operatorname{diag}(U X U)\big).
$$
This follows from $Y_0 E Y_0=-U+U X U$.

To remove the right side of (3) as well, one can replace $E'$ **throughout the definition of $\widehat E$** by the transport of the zero-cut part of $E$. More explicitly put
$$
 H_{i,i+1}=H_{i+1,i}=-\frac{2}{t}(Y_0 e)_i,\qquad
 H_{ij}=0\quad(|i-j|\ne1).
$$
Then $E-H$ has zero cut sums and the same is true of its transport. Thus this version of $\widehat E$ gives (3) with zero right side. The change from the first version is another correction linear in the nonnegative quadratic errors $e_i$. These identities leave open the sign of the sum of their first two terms.

## A cancellation in the cubic term

For the last version, with zero right side of (3), write $B$ for the skew matrix associated to $E-H$ by [the zero-cut representation](ray-minimum.md#the-zero-cut-subspace). Write $\eta$ for the coefficient vector in the correction $D\eta$ in this version. Then the skew matrix for $\widehat E$ is
$$
 \widehat B_{kl}=R_{\min(k,l)}B_{kl}
       +\mathbf1_{\{l=k+1\}}\eta_l-\mathbf1_{\{k=l+1\}}\eta_k .
$$
Let $Z_{kl}=q^{k-l}\widehat B_{kl}$ and
$$
 C_+\delta_k=q^{1/2}\delta_k-q^{-1/2}\delta_{k+1},\qquad
 C_-\delta_k=q^{-1/2}\delta_k-q^{1/2}\delta_{k+1}.
$$
Then
$$
                  \widehat E=\operatorname{sym}(C_- Z C_+^*).
$$
Indeed the first unsymmetrized entry at $i,j$ is $q^{i-j}(\nabla\widehat B\nabla^*)_{ij}$. Its symmetric part is $\sinh(a(j-i))(\nabla\widehat B\nabla^*)_{ij}$ as required.

On the stationary line put $D_p=P R$ and
$$
 A_1=D_p^{1/2} E Y_0 C_-,\qquad
 A_2=Z R^{-1},\qquad
 A_3=D_p^{-1/2}P E Y_0 C_+ R .
$$
We obtain
$$
 \tau P E Y_0\widehat E Y_0 E=\tau A_1 A_2 A_3^*,\qquad
 \left|\tau A_1 A_2 A_3^*\right|
 \le\|A_1\|_{\tau,2}\|A_2\|_{\tau,2}\|A_3\|_\infty ,                 \tag{4}
$$
where $\|A\|_{\tau,2}^2=\tau A A^*$ and $\|\cdot\|_\infty$ denotes the essential supremum of the operator norm. This is the preceding factorization followed by trace Cauchy–Schwarz. Symmetry of the total pairing permits retaining just the first unsymmetrized matrix.

The bound uses a full ratio in the last factor. Its key feature is
$$
                    |(Y_0 C_+)_{ij}|\lesssim q^{3(j-i)}
                                      \quad(j\ge i).
$$
Indeed the leading $q^{j-i}$ term of the bare series cancels exactly. In the opposite direction $O(q^{i-j})$ suffices. Thus $P Y_0 C_+ R$ has exponentially decreasing entries by the ratio bound. The same holds for $P E P^{-1}$ by the [resolvent estimates](ray-minimum.md#the-full-identity). This proves boundedness and exponential decay for $A_3$. For $A_2$ use $R_{\min(k,l)}\le R_l$, the faster decay of $B_{kl}$ than $q^{|k-l|}$ and $\eta_i=O(R_i)$. The first factor needs no exponential conjugation. These bounds justify all traces in (4).

There is an equivalent scalar cancellation at each compression in [the transported Gram inequality](ray-minimum.md#positivity-of-the-transported-gram). For any original symmetric zero-diagonal error $E$ with cut sums $c_l$, take the same compression $Q_m(E)$ as there, acting on $[m,\infty)$, and put $f_j=q^{j-m}$ there. Then
$$
             f^*Q_m(E)f=(1-q^2)\sum_{l\ge m} q^{2(l-m)} c_l .
$$
Indeed for $m\le i<j$ the coefficient of $E_{ij}$ on both sides is $2q^{i+j-2m}$. For $i<m<j$ it is $2q^{j-m}\sinh(a(j-m))/\sinh(a(j-i))$. All other coefficients vanish. In particular $E-H$ has exactly zero contribution on this geometric vector for every compression.
