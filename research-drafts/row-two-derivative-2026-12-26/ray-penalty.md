# A diagonal bound for the inverse Gram error

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Assume the hypotheses of [the scalar calibration](ray-pair.md), with $t_0=t$ in the range $t_*\le t\le 1.2751590669$. Set
$$
 B_i=b_i-b_\circ,\qquad K(b)=5.2+9.7\max(b-1.276,0),\qquad E=Y-Y_0 .
$$
Then
$$
 \boxed{\qquad
 \omega_0\tau X_0 E X E X_0\ \ge\ \mathbb E\frac{B_i^2}{K(b_i)}.
 \qquad}                                                            \tag{1}
$$
In particular one may add $B_i^2/K(b_i)$ inside the expectation in (2) of that note. This estimate uses no information about the locations with singleton price constraints. It controls deviations of all the singleton prices, at a cost quadratic for small deviations and linear for large positive ones.

## The trace estimate

Write $T_n$ for the following lower bounds on $(\delta_i-\delta_{i+n})^*Y(\delta_i-\delta_{i+n})$, justified below. Set $T_0=0$.

| $n$ | $1$ | $2$ | $3$ | $4$ | $5$ | $6$ | $7$ | $8$ | $9$ | $10$ | $11$ | $12$ | $13$ | $\ge14$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| $T_n$ | 1.275 | 1.380 | 1.550 | 1.650 | 1.730 | 1.780 | 1.820 | 1.850 | 1.870 | 1.890 | 1.915 | 1.930 | 1.940 | 1.950 |

The function $D(b)=(b-b_\circ)/K(b)$ is increasing for $b>1.233$, as is $(b-T_n/2)D(b)$ for each $n$. For the latter claim below the breakpoint use $2b-b_\circ-T_n/2>0$ since $b_\circ\le t<1.276$. Above it both factors are positive increasing. By the [singleton lower bound](ray-cuts.md#prices-between-known-equality-sites) we may use this range for every $b_i$. For $D_i=D(b_i)$ and $j=i+n$,
$$
 2D_i D_j Y_{ij}\le (b_i-T_n/2)D_i^2+(b_j-T_n/2)D_j^2.
$$
Indeed if $D_i D_j\ge0$, use $2Y_{ij}\le b_i+b_j-T_n$ and subtract to obtain the product of the differences of the two increasing functions. Otherwise use positivity of the Green entries.

Let $D=\operatorname{diag}(D_i)$, $W_n=(Y_0^2)_{0n}$ and $S=\sum_{n\in\mathbb Z}W_n$. Then
$$
 \tau D Y D Y_0^2
 \le\mathbb E D_i^2\left(S b_i-\sum_{n\ge1} W_n T_n\right)
 \le\omega_0\mathbb E D_i^2 K(b_i).                                  \tag{2}
$$
The last step uses the scalar bounds below. Apply Cauchy–Schwarz to $X^{1/2} E X_0$ and $Y^{1/2}D Y_0$ in the trace per site. We obtain
$$
 (\tau D E)^2\le (\tau X_0 E X E X_0) (\tau D Y D Y_0^2).
$$
This can also be seen by expanding the nonnegative trace of
$(E X_0-aY D Y_0)^*X(E X_0-aY D Y_0)$ for all real $a$. Since $\tau D E=\mathbb E D_i^2 K(b_i)$, (1) follows at once.

## Checking the scalars

Run the integer and rational [checker](ray-penalty.py) with
```sh
leancap-run python3 ray-penalty.py
```
It prints `checked 40 trial gaps and the reference convolution`.

### Chord costs

The bound at $n=1$ follows from $t\ge t_*>1.275$. For $2\le n\le41$ take a trial path with vertices $0,\ldots,40+n$ and a unit chord between $20$ and $20+n$. With $k$ the distance of a vertex from the nearer chord endpoint along the path, put mass
$$
 p'_i=A(3/4)^k+\tfrac12\mathbf1_{k=0},\qquad
 A=\begin{cases}2&n\le4,\\3&5\le n\le8,\\4&n\ge9.\end{cases}
$$
Round down to millionths. Give each path edge weight $w'_i=\sqrt{p'_i p'_{i+1}}$ rounded down to millionths, except that at $n=41$ the middle edge has weight zero. Thus this last trial applies to every larger separation, by moving the second path segment to the right.

Let $P'$ be the diagonal trial masses and $L'$ the trial Laplacian including the chord. By [the trace inequality](ray-cuts.md#prices-between-known-equality-sites), with $u=\delta_{20}-\delta_{20+n}$,
$$
 u^*Y u\ge 2\operatorname{Tr}\sqrt{(P')^{1/2}L'(P')^{1/2}}
                -t\left(\sum p'_i+\sum w'_i\right).
$$
We may translate the trial arbitrarily. The checker uses $1.275159067$ in place of $t$ and verifies each lower bound with margin $>.0004$.

For clarity, the symmetric matrix inside the root splits under reflection into even and odd tridiagonal blocks. For each reflected pair use the normalized sum and difference of the coordinate vectors. The chord contributes only to the odd block, adding $2p'_{20}$ to diagonal $20$. When there is a central vertex, retain it only in the even block and multiply its coupling by $\sqrt2$. Otherwise the central edge contributes $0$ in the even block and twice its original diagonal contribution in the odd block. The routine `trace_half` applies the [integer Sturm test](ray-cuts.md#prices-between-known-equality-sites) to each block scaled by $10^{18}$, bisecting in integers at square shifts. The interior off-diagonals in both blocks are nonzero. A zero eigenvalue is allowed, with lower bound zero. The count needs no strict upper bracket, since each accepted lower endpoint is certified independently.

### The reference convolution

The bare Gram has coefficients
$$
 y_n=(Y_0)_{0n}=\frac t2\sum_{j\ge |n|}\frac{q^j}{1+q+\dots+q^{2j}}.
$$
Each term increases with $q\in(0,1)$, by pairing powers with opposite exponents in the reciprocal. Use $q\le 1/1.141^2$, $t\le1.27516$ and $\omega_0>3.715$ by the [reference interval](ray-pair.md#checking-the-constants). The routine `reference` bounds the coefficients above through $j=160$ by rounding each term up to units of $10^{-14}$. The sum over all $n$ of the omitted tails is below $10^{-14}$ by the geometric series with terms $(t/2)(2j+1)q^j$. The finite rounded coefficients have sum less than $6$, so the tails add less than $10^{-12}$ in total to their convolution.

For the finite bounds the routine verifies $S<35.77$ and
$$
 1.276 S-\sum_{n\ge1}W_n T_n
 =.301 S+.975 W_0+\sum_{n=1}^{13}(1.950-T_n)W_n<19.25.
$$
All coefficients on the right are nonnegative. Including the tails, $S<35.78<9.7\omega_0$ and the second quantity is below $19.26<5.2\omega_0$. This proves (2).
