# Escape amplitudes and an exact chord decomposition

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use the [two-sided profile bounds and operators](ray-rigidity.md#two-sided-profiles). The results through (8) require no price equations. Let $h$ be the increasing left-ground harmonic function for $L$ used there. Let $k$ be the nonincreasing harmonic function from the other end, normalized by
$$
 w_i(h_{i+1}k_i-h_i k_{i+1})=1 .
$$
Thus $R_i=(L^{-1})_{ii}=h_i k_i\asymp1/p_i$ and $(L^{-1})_{ij}=h_i k_j$ for $i\le j$. These are the [two static transmissions](ray-static.md#keeping-the-actual-static-diagonal). Indeed one may define $k_i=R_i/h_i$ using the static diagonal. Elimination gives the two ratios and the equation for a Green column at its source gives the displayed normalization. Constancy of the Wronskian implies $Lk=0$. Put
$$
 s_i=\log(h_{i+1}/h_i),\qquad d_i=\log(k_i/k_{i+1}).
$$
In particular $s_i$ is bounded above and away from zero and $d_i$ is nonnegative and bounded.

## Two positive solutions for the column Gram

Define the escape amplitude by
$$
 \delta_i=h_i\lim_{m\to-\infty}Y_{mi}/h_m,\qquad
 u_i=\delta_i/h_i .
$$
The limit exists and $\delta_i\asymp 1$. With $b_i=Y_{ii}$ we have
$$
 0<\delta_i<b_i,\qquad
 u=P X k,\qquad X u=X h=0 .                                        \tag{1}
$$
Here $u$ is strictly decreasing. The two solutions give the following positive decomposition. Write $M_{ij}=h_i u_j$ for $i\le j$ and extend by symmetry. Then $D=Y-M$ is positive semidefinite and, for $i\le j$,
$$
 \begin{aligned}
 D_{ij}&=p_j\sum_{\ell<i}|X_{\ell j}|(h_i k_\ell-k_i h_\ell)
       \asymp (p_j/p_i)^2 h_i/h_j ,\\
 Y_{ij}&=p_i\sum_{\ell>j}|X_{i\ell}|(h_\ell k_j-k_\ell h_j).
 \end{aligned}                                                       \tag{2}
$$
In contrast $Y_{ij}\asymp h_i/h_j$. The leading term $M_{ij}$ is separable on each triangle, including the diagonal.

To prove this, use [the entry estimates](ray-rigidity.md#entries-seen-from-the-far-right)
$$
 h_i/h_j\lesssim p_j/p_i,\qquad
 Y_{ij}\asymp h_i/h_j,\qquad |X_{ij}|\asymp(p_j/p_i)h_i/h_j
 \quad(i<j).
$$
For fixed $j$ set $G_m=Y_{mj}$. The Wronskian $W_m=w_m(h_m G_{m+1}-h_{m+1}G_m)$ satisfies $W_m-W_{m-1}=-p_j h_m X_{mj}$ by $LY=XP$. Its left limit vanishes since $w_m h_m h_{m+1}=O(1/p_m)$ as $m\to-\infty$. Thus
$$
 W_m=p_j\sum_{\ell\le m}h_\ell |X_{\ell j}|>0\qquad(m<j).
$$
Consequently $G_m/h_m$ increases up to $m=j$, with a positive left limit comparable with $1/h_j$. This proves existence and the bounds for $\delta$. Summing $W_m/(w_m h_m h_{m+1})$ over $m<i$, using $1/(w_m h_m h_{m+1})=k_m/h_m-k_{m+1}/h_{m+1}$, proves the first identity of (2). The upper bound follows from $\sum_{\ell<i}p_\ell^{-2}\lesssim p_i^{-2}$, and the term $\ell=i-1$ alone gives the lower bound. Interchanging the roles of $h,k$ and summing from the right gives the second identity, since $Y_{mi}/k_m=O_i(p_m)$ at the right end and the new Wronskian tends to zero there. The limit defining $u$ is nonincreasing by the Green integral. More explicitly, for $m\le i$ the integrand for $Y_{m,i+1}$ equals that for $Y_{mi}$ times the voltage transmission to the right, at most $w_i/(w_i+s^2/p_{i+1})$ at frequency $s$. Frequencies in $[p_i/2,p_i]$ give a fixed positive fraction of $Y_{mi}$ by the same entry estimates. Thus $u_{i+1}/u_i$ is bounded away from one.

The equality $Xh=0$ follows from [the far-right limit](ray-rigidity.md#a-scalar-equation-for-invisible-variations) with $f=1$. Multiply it by $p_i k_i$ at site $i$ and subtract the first formula in (2) from the second on the diagonal. This gives $\delta_i=p_i h_i(Xk)_i$. In particular $\sum_\ell |X_{j\ell}|k_\ell\le 2 X_{jj}k_j$ by the signs. Since $\sum_j |X_{ij}|p_j k_j\lesssim1/h_i$ by the entry estimates, $X(P X k)=Lk=0$ follows by absolute convergence. The positivity assertion for $D$ follows below.

## Unit flow across every cut

Set
$$
 r_i=\tfrac12\log\frac{h_{i+1}u_i}{h_i u_{i+1}}
     =s_i-\tfrac12\log(\delta_{i+1}/\delta_i),\qquad
 r_{ij}=\sum_{i\le m<j}r_m\quad(i<j).
$$
The $r_i$ are bounded above and away from zero. Define
$$
 F_{ij}=|X_{ij}|(u_i h_j-h_i u_j)
       =2|X_{ij}|\sqrt{\delta_i\delta_j}\sinh r_{ij}
       \quad (i<j).
$$
Then $F_{ij}\asymp p_j/p_i$ and
$$
                    \sum_{i\le m<j}F_{ij}=1                         \tag{3}
$$
at every cut. Indeed with $\Pi$ the left projection through $m$ we have
$$
 1=k^*[L,\Pi]h
  =k^*X P[X,\Pi]h+k^*[X,\Pi]P Xh
  =u^*[X,\Pi]h.
$$
Both triple sums are absolutely convergent. Use $\sum_\ell |X_{j\ell}| k_\ell\lesssim k_j$, the corresponding bound with $h$ and $p_j k_j\asymp 1/h_j$ to dominate them by a constant times $\sum_{i\le m<j}p_j/p_i$.

For $x>0$ write
$$
 Q(x)=\tfrac12
 \begin{pmatrix}\coth x&-\operatorname{csch}x\\
 -\operatorname{csch}x&\coth x\end{pmatrix},
$$
and use the subscript $ij$ for placement on coordinates $i,j$. Let $\Delta=\operatorname{diag}\delta$. Then
$$
 \Delta^{1/2} X\Delta^{1/2}
    =\sum_{i<j}F_{ij}Q_{ij}(r_{ij})
    \ \preceq\ \sum_i Q_{i,i+1}(r_i)
    =\Delta^{1/2}M^{-1}\Delta^{1/2}.                                \tag{4}
$$
Off the diagonal the first identity is by definition. The diagonal follows by adding $u_i(X h)_i$ to $h_i(X u)_i$. For the inequality, successively eliminate interior coordinates on $[i,j]$ in the adjacent sum. Eliminating a shared coordinate between $Q(x)$ and $Q(y)$ gives $Q(x+y)$ by the hyperbolic addition formula. Thus each chord costs at most the sum along its interval and (3) gives the inequality. All comparisons hold first on finitely supported vectors by positive summation. The adjacent operator is bounded and boundedly invertible, since its inverse has entries $\exp(-r_{ij})$ for $i<j$, and diagonal one, by multiplication. This gives the last equality. Inverting (4) gives $D\succeq0$.

There is also a probabilistic interpretation. With $t_i=X_{ii}$, the matrix $T_{ij}=|X_{ij}|h_j/(t_i h_i)$ off the diagonal and zero on it is stochastic and has invariant measure $t_i\delta_i$ by (1). Its Green sum has entries
$$
 \sum_{n\ge0}(T^n)_{ij}=t_j Y_{ij}h_j/h_i .
$$
Indeed after diagonal similarity the powers are those of $I-t^{-1/2}Xt^{-1/2}$ with $t=\operatorname{diag}(t_i)$. Its norm is strictly less than one by the lower bound for $X$ and entrywise nonnegativity. The probability to ever visit $i$ starting from $m$ tends to $\delta_i/b_i$ as $m\to-\infty$, by dividing the expected number of visits by its value starting at $i$. The flow (3) is its net stationary current.

## The defect under translation

Put $K_i=(s_i+d_i)/2$ and $\beta_i=2K_i-r_i=d_i+\frac12\log(\delta_{i+1}/\delta_i)$, and sum subscripts over intervals as for $r_{ij}$. For $i<j$ set
$$
 A^+_{ij}=\frac{1-e^{-2K_{ij}}}{1-e^{-2r_{ij}}},\qquad
 A^-_{ij}=\frac{e^{2K_{ij}}-1}{e^{2r_{ij}}-1}.
$$
The two diagonals of (2) become
$$
 \frac{\delta_i b_i}{p_i R_i}=\sum_{j>i}F_{ij}A^+_{ij},\qquad
 \frac{\delta_i (b_i-\delta_i)}{p_i R_i}=\sum_{j<i}F_{ji}A^-_{ji}.   \tag{5}
$$
For instance in the first one both summands equal $\delta_i |X_{ij}|(h_j/h_i-k_j/k_i)$.

Take any stationary law under translations and common mass normalization, with uniform profile bounds. All fields in (3)–(5) are stationary, since $\delta_i$ is independent of the normalization of $h$ and the masses. Writing $\mathbb E$ for expectation, (3) gives $\mathbb E\sum_{j>i}F_{ij} r_{ij}=\mathbb E r_i=\mathbb E s_i$. Subtraction in (5) gives
$$
 \boxed{\displaystyle
 \mathbb E\frac{\delta_i^2}{p_i R_i}
   +\mathbb E\sum_{j>i} F_{ij}\frac{\cosh\beta_{ij}-1}{\sinh r_{ij}}
      =\mathbb E\sum_{j>i}F_{ij}\tanh(r_{ij}/2)
      <\tfrac12\mathbb E s_i.}                                     \tag{6}
$$
Addition gives
$$
 \mathbb E\frac{\delta_i(2b_i-\delta_i)}{p_i R_i}
      =\mathbb E\sum_{j>i}F_{ij}\left(1+\frac{\sinh\beta_{ij}}{\sinh r_{ij}}\right).
                                                                        \tag{7}
$$
These sums are absolutely integrable by (3) and (5). The middle term in (6) vanishes precisely when $d_i=0$ and $\delta_i$ is constant along the line, almost surely. Indeed vanishing forces $\beta_i=0$ for each edge, and $\mathbb E\beta_i=\mathbb E d_i$ by stationarity. Nonnegativity gives $d_i=0$ and hence $z_i=0$. A quantitative version follows from the adjacent terms alone,
$$
 \mathbb E\sum_{j>i} F_{ij}\frac{\cosh\beta_{ij}-1}{\sinh r_{ij}}
                   \ \gtrsim\ \mathbb E\beta_i^2
                   \ \ge\ (\mathbb E d_i)^2 .                      \tag{8}
$$
For a [bare line](lambert.tex) at price $t$ one has $h_i=q^{-i}$, $k$ constant, $r_i=s_i=-\log q$ and $\delta_i=t/2$ by the explicit series for $Y$. Thus the middle term in (6) vanishes. For a general profile these identities give a nonnegative loss from the shunts, without an upper bound for the free diagonal prices $b_i$ beyond the profile bounds.
