# A pointwise adjacent voltage bound

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use the prices and profiles of [the scalar calibration](ray-pair.md), with $t_*\le t\le1.2751590669$. Write $J_i$ for the static admittance from the left before adding the shunt at $i$. For $R_i=\sum_{k<i}1/w_k$ use the resistance **without** shunts. Then at every site
$$
 x_i=-X_{i,i+1}/t>.237,\qquad
 1+\frac1{w_iR_i}+\frac{z_i}{w_i}
       \le 1+\frac{J_i+z_i}{w_i}<\frac53 .                          \tag{1}
$$
Thus $w_iR_i>3/2$ and $R_i/R_{i+1}>3/5$ pointwise, independently of the profile bounds. If $b_i=Y_{ii}=t$ then the last upper bound in (1) improves to $1.618$. The same bounds for reverse transmission use the static admittance of the right branch in place of $J_i$. There is no stationarity or convergence hypothesis.

### The adjacent Gram entry

Write $v=v_i=\delta_i-\delta_{i+1}$ and $u=v_{i-1}+v_i+v_{i+1}$. These two vectors are orthogonal in the ordinary inner product. Put $a=u^*Yv$. By the [gap-two chord estimate](ray-penalty.md#the-trace-estimate),
$$
 a=\tfrac12\sum_{k=i-1,i}(\delta_k-\delta_{k+2})^*Y(\delta_k-\delta_{k+2})-t
    \ge1.380-t.
$$
Also $u^*Y u\le t+2a$ by [the nonpositive products on distinct edges](ray-cuts.md#controlling-the-scalar-terms). Cauchy–Schwarz on $X^{1/2}v,Y^{1/2}(v-\lambda u)$ with optimal $\lambda$ gives
$$
 4\le 2t(1+x_i)\left(t-\frac{a^2}{u^*Y u}\right).
$$
Use $T=1.27516$, so $a>.10484$. Since $a^2/(T+2a)$ is increasing,
$$
 x_i\ge\frac{2}{T(T-.10484^2/(T+.20968))}-1>.237 .
$$

### The spectral estimate

Let $j=i+1$, $g=(b_i-b_j+t)/(2t)$ and $U=1+(J_i+z_i)/w_i$. The bound on the resistance to the left gives the first inequality for $U$ in (1). By the [adjacent equations](ray-cuts.md#controlling-the-scalar-terms),
$$
 \frac{p_i}{w_i}\le\frac g{.237},\qquad
 \frac{p_j}{w_i}\ge\frac{1-g}{.763}.
$$
Indeed $w_i g\ge x_i p_i$ and $w_{j} g_j\ge x_j p_j$, with $p_j=w_i(1-g)+w_jg_j+z_j$. We have $0<g<1$.

By [the spectral inequality (11)](ray-cuts.md#a-one-edge-spectral-estimate), using $b_j=Y_{ij}+t(1-g)$,
$$
 1\le \left[t(1-g)-(U-1)Y_{ij}\right]
          \left(T+\frac{.763\sqrt{U g/.237}}{1-g}\right).             \tag{2}
$$
Both bracketed factors are positive. By $b_i,b_j>1.233$,
$$
 Y_{ij}\ge1.233-T\min(g,1-g)>.595.
$$
For $U\ge1.618$ the right side of (2) decreases strictly in $U$ as long as it is positive. In fact the logarithmic derivative of the second factor is at most $1/(2U)$, while the negative logarithmic derivative of the first is at least $.595/T$.

To rule out $U\ge 5/3$ it therefore suffices to test the endpoint. Take $U=5/3$ and $K=.763\sqrt{U/.237}$. For $g\le1/2$ the upper bound after substituting the lower bound for $Y_{ij}$ is
$$
 (a+b(1-g))(T+K\sqrt g/(1-g)),\quad
 a=(U-1)(T-1.233),\quad b=T(2-U).
$$
This increases since $K/(2\sqrt g)>T$. For $g\ge1/2$, write $v=1-g$ and $d=(U-1)1.233$. The upper bound is now
$$
 (TUv-d)(T+K\sqrt{1-v}/v).
$$
This increases in $v\le1/2$, since $d\sqrt{1-v}/v^2>TU/(2\sqrt{1-v})$. Thus both cases are bounded by the value at $g=1/2$, less than $.996$. This contradicts (2).

If $b_i=t$, then $Y_{ij}=t(1-g)$ and $g=1-b_j/(2t)<.517$. For this case suppose $U\ge 1.618$. Again the endpoint suffices. At $U=1.618$ the right side of (2) is bounded by
$$
 T(2-U)\big(T(1-g)+.763\sqrt{U g/.237}\big).
$$
This is increasing up to $.517$ and there it is less than $.999$. This proves the improved bound.

For the reversed statement the local argument only uses the static lower bound for the relevant incoming admittance, which can be zero. Equivalently apply the same spectral proof on grounded windows in the opposite direction and pass to the limit, then use the symmetric price inequalities above.
