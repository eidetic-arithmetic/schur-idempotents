# Comparing to a geometric ray by integrating a weighted Hessian

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use the [two-sided profiles](ray-rigidity.md#two-sided-profiles) with a stationary law up to overall scaling. Write $v_i=\delta_i-\delta_{i+1}$, $E_i=\delta_i\delta_i^*$ and let the three prices be
$$
 a_i=v_i^*Yv_i,\qquad b_i=Y_{ii},\qquad c_i=X_{ii}.
$$
At the target we assume
$$
 a_i=c_i=t,\qquad z_i(b_i-t)=0,\qquad t_*\le t\le1.2751590669.
$$
There is no inequality imposed at zero shunts. Use the bare [geometric comparison](lambert.tex#L65-L102) at the same price, with column ratio $q_t$. Its singleton price $b_\circ$ satisfies $b_\circ\le t$.

Here is a reduction to a quadratic form at a single profile. The weights in the form come from the resistance to the left without shunts. There is a free positive constant on the shunt component. The reduction itself makes no positivity claim about the weighted form.

## Coordinates and the quadratic form

Put
$$
 R_i=\sum_{k<i}\frac1{w_k},\quad B_i=w_iR_i,\quad D_i=p_iR_i,
 \qquad s_i=\frac{z_i}{w_i},\quad d_i=\frac{p_i}{w_i}.
$$
The variables $B,D$ lie in compact subintervals of $(0,\infty)$ and $s$ is bounded and nonnegative. Conversely these bounds suffice. One may choose $R_0=1$ and propagate by
$$
 R_{i+1}=R_i(1+1/B_i),\qquad
 w_i=B_i/R_i,\quad p_i=D_i/R_i,\quad z_i=s_i w_i.
$$
Indeed $R_i$ tends to zero at the left end, so the sum defining $R_i$ holds and $p_i$ has uniform geometric decay to the right. In particular
$$
 r_i=\frac{w_i}{w_{i+1}}=\frac{1+B_i}{B_{i+1}}.
$$

Consider a differentiable path in these coordinates. The tangent components we use are
$$
 e_i=\partial\log r_i,\qquad f_i=\partial s_i,\qquad g_i=\partial d_i .
$$
We use paths with uniformly bounded derivatives of $B,D,s$ and common comparison and decay constants. A dot denotes differentiation, in particular $H=\dot X$. Let
$$
 L_{>i}=\sum_{j>i}(w_j v_jv_j^*+z_j E_j),\qquad
 P_{>i}=\sum_{j>i} p_j E_j.
$$
The three coefficient matrices at site $i$ are
$$
 A_i=P_{>i}-Y L_{>i}Y,\qquad F_i=w_i Y E_i Y,\qquad C_i=-w_i E_i .
$$
They are trace class, with norms $O(w_i)$. All traces in the next definition are ordinary traces. For a fixed number $\gamma>0$ set
$$
 \mathcal H_\gamma(e,f,g)=\mathbb E\operatorname{Tr}
 H\left(R_{i+1}e_i A_i+\gamma R_i f_i F_i+R_i g_i C_i\right).          \tag{1}
$$
The expectation is independent of $i$ for a jointly stationary path. A common rescaling of the masses cancels from each of the three products.

### Relation to the Hessian

On finite intervals one has
$$
 Y H P+P H Y=Y\dot L Y-\dot P=\sum_i(e_i A_i+f_i F_i+g_i C_i).        \tag{2}
$$
The first equation is the derivative of $XPX=L$, multiplied on both sides by $Y$. For the second, write $\alpha_i=\partial\log w_i$. Then
$$
 \dot p_i=p_i\alpha_i+w_i g_i,\qquad
 \dot z_i=z_i\alpha_i+w_i f_i,\qquad
 \alpha_i-\alpha_{i+1}=e_i .
$$
A component $e_i$ rescales all masses strictly beyond $i$ at rate $-e_i$. The common scale gives zero by $Y L Y=P$. For a finite list one may include singly grounded endpoint edges in the shunts, and put any fixed positive auxiliary $w$ at the last site with zero incidence vector, to keep this notation there.

Thus omitting the weights $R_{i+1},\gamma R_i,R_i$ and summing instead of averaging in (1) gives
$$
 \operatorname{Tr} H(Y H P+P H Y)=2\operatorname{Tr} P H Y H\ge0.
$$
This is the negative Hessian of $2\operatorname{Tr}(P^{1/2} L P^{1/2})^{1/2}$ in the original masses applied to the indicated tangent, since the first derivatives are $a_i,b_i,c_i$ and $\dot Y=-Y H Y$. Thus (1) pairs two tangents in this Hessian, one with the displayed weights. Unweighted positivity alone does not determine the sign of (1).

## A path with constant price multipliers

Let $B_\circ,D_\circ$ denote the bare values. Put $m_i=B_i-B_\circ$, $n_i=D_i-D_\circ$ using the target values of $B,D$. For $0\le\lambda\le1$ take
$$
 B_i(\lambda)=B_\circ+\lambda m_i,\qquad
 D_i(\lambda)=D_\circ+\lambda n_i .
$$
The shunt path is specified by
$$
 s_i(0)=0,\qquad
 \gamma B_i(\lambda)\partial_\lambda s_i(\lambda)
             =u_i-m_i s_i(\lambda),
$$
where $u_i$ is constant in $\lambda$, chosen to give the target value at $1$. In fact
$$
 s_i(\lambda)=u_i\begin{cases}
 (1-(B_\circ/B_i(\lambda))^{1/\gamma})/m_i,&m_i\ne0,\\
 \lambda/(\gamma B_\circ),&m_i=0.
 \end{cases}
$$
This factor increases from zero and has a positive lower bound at $1$. In particular $u_i\ge0$, with equality exactly at unshunted sites. Both $u_i$ and the path derivatives are uniformly bounded. For instance at $\gamma=1/2$ one has $u_i=s_i(1)B_i(1)^2/(B_\circ+B_i(1))$.

**Proposition.** With (1) evaluated at each interpolating profile and its tangent,
$$
 \boxed{\qquad\int_0^1 \mathcal H_\gamma(e,f,g)\,d\lambda
                  =-(t-b_\circ)\,\mathbb E u_i\le0 .\qquad}          \tag{3}
$$
Consequently a strictly positive integral on every such nonconstant path would imply stationarity is supported on the bare ray. For $t>t_*$ even a nonnegative integral would exclude all stationary laws with positive probability of a shunt at the origin.

**Proof.** Put $J_{i+1}=-\operatorname{Tr} A_i H$. Then
$$
 J_{i+1}=-\sum_{j>i}(w_j\dot a_j+z_j\dot b_j+p_j\dot c_j),\qquad
 J_{i+1}-J_i=w_i\dot a_i+z_i\dot b_i+p_i\dot c_i.
$$
This uses $\dot Y=-Y H Y$. Also $\operatorname{Tr} F_i H=-w_i\dot b_i$ and $\operatorname{Tr} C_i H=-w_i\dot c_i$.

The path gives the three exact relations
$$
 R_{i+1} e_i=\frac{m_i}{w_i}-\frac{m_{i+1}}{w_{i+1}},\qquad
 \gamma R_i w_i f_i=u_i-m_i s_i,\qquad
 R_i w_i g_i=n_i-m_i d_i .
$$
For the first, differentiate $\log r_i=\log(1+B_i)-\log B_{i+1}$. By stationarity,
$$
 \mathbb E R_{i+1}e_i J_{i+1}
       =\mathbb E\frac{m_i}{w_i}(J_{i+1}-J_i).
$$
All products are bounded. Substitution into (1) now gives
$$
 -\mathcal H_\gamma=\mathbb E(m_i\dot a_i+u_i\dot b_i+n_i\dot c_i).
$$
The multipliers on the right stay fixed along the path. Integration proves (3) by the endpoint price equations. $\square$

## Analytic details

Here are justifications for the infinite derivatives and trace identities. Work in units $R_i=1$ when differentiating near $i$. The logarithmic derivatives of $w_k,p_k$ and $|\dot z_k|/w_k$ are $O(1+|k-i|)$ by the recursion for $R$. They give local differentiability of the Gram, with the following domination. Use $G(s)=(L+s^2P^{-1})^{-1}$ at frequency $s>0$. The [grounded estimates](ray-rigidity.md#entries-seen-from-the-far-right) and the maximum principle give, on finite intervals and in the limit,
$$
 0\le G_{ik}(s)\le\min(G_{ii},G_{kk})
 \lesssim\min\big(1/\max(p_i,p_k),\ \min(p_i,p_k)/s^2\big).
$$
In particular
$$
 \int_0^\infty (p_k+s^2/p_k) G_{ik}(s)^2\,ds
          \lesssim\sqrt{\min(p_i,p_k)/\max(p_i,p_k)}
          \lesssim \rho^{|i-k|/2}
$$
for some $\rho<1$, by substituting $s=\sqrt{p_i p_k}\,v$. This also bounds edge differences, with $w_k$ in place of $p_k$, by the sum of the endpoint bounds.

Differentiate the resolvent on finite grounded intervals and integrate with $2\,ds/\pi$. In the formula $\dot G=-G(\dot L-s^2P^{-1}\dot P P^{-1})G$, Cauchy–Schwarz bounds the absolute integral of the $k$th local contribution to $\dot G_{ij}$ by
$$
 O((1+|i-k|)\rho^{(|i-k|+|j-k|)/4}).
$$
These bounds are summable uniformly, giving exponential decay of $\dot Y_{ij}$ with a slightly slower rate. For each fixed $k$, convergence of interior resolvent entries and the same pointwise bounds yield the integrated limit. Passing to the limit in the fundamental theorem of calculus gives the derivative formula on the line. The limiting derivative is continuous entrywise by the summable majorants and continuity of the Green entries. The inverse difference identity gives $H=-X\dot Y X$ with exponential decay by the same bounds on $X$. In particular the three price derivatives are bounded uniformly. These facts justify the trace and expectation calculations.

Finally (2) also holds on the line in entries. The left equality follows by differentiating $Y L Y=P$ and multiplying out with $H=-X\dot Y X$, or differentiating $XPX=L$. To see the requisite weighted summability, one can first apply the differentiated identity on finite grounded intervals. In the terms $Y\dot L Y$ and $Y L Y$ use $Y_{ik}\lesssim p_i/p_k$ for $k<i$ by the [Green estimate](ray-rigidity.md#entries-seen-from-the-far-right). The product $p_kY_{ik}Y_{kj}$ then decays geometrically as $k\to-\infty$ for each fixed $i,j$, allowing also factors $1+|k|$. The right tail follows from summability of $p_k$. The other side $Y H P+P H Y$ converges by ordinary exponential decay. For the expansion in cuts, write $A_k$ using the suffix when $k\ge0$ and the negative of the complementary prefix when $k<0$. The same estimates apply to the two sums, allowing the interchange after choosing $\alpha_0=0$.
