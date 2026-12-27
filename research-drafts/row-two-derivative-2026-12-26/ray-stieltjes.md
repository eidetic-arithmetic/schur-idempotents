# An incidence Hessian with a Stieltjes block

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

This is a second description of the [weighted quadratic form](ray-transport.md). First take a finite connected interval with positive edge and column masses and a positive definite Laplacian including diagonal shunts. Put
$$
 P=\operatorname{diag}p_i,\quad L=\sum_i w_i v_i v_i^*+\operatorname{diag}z,
 \quad G=(L+C)^{-1},\quad C=u^2P^{-1},\quad d\mu=2\,du/\pi.
$$
A site or edge index $A$ stands for a vector $v_A$, equal to the corresponding coordinate vector at a site or the oriented difference at an edge. We include a diagonal variable at every site, allowing zero base weights. Recall $Y=\int_0^\infty G\,d\mu$ and $X=Y^{-1}$.

## Coordinates

For a variation write
$$
 o_i=\dot p_i/(2p_i),\qquad h_i=o_{i+1}-o_i,\qquad O=\operatorname{diag}o_i .
$$
Use a vector $m$ on sites and edges. Its edge and site entries are
$$
 m_i^{\rm edge}=\dot w_i-w_i(o_i+o_{i+1}),\qquad
 m_i^{\rm site}=\dot z_i-2o_i z_i+w_i h_i-w_{i-1}h_{i-1},
$$
with missing edge terms omitted. Thus
$$
 \dot L=O L+L O+\sum_A m_A v_Av_A^*,\qquad \dot P=2 O P.               \tag{1}
$$
The pair $(h,m)$ determines the variation up to the common scaling direction.

The negative Hessian of $2\operatorname{Tr}(P^{1/2} L P^{1/2})^{1/2}$ in the original masses, evaluated on variations expressed in $(h,m)$, has the matrix
$$
 \begin{pmatrix}W&-K^*\\-K&H\end{pmatrix}.
$$
Here
$$
 \begin{aligned}
 H_{AB}&=\int (v_A^* G v_B)^2\,d\mu,\\
 K_{Ak}&=4\int\sum_{j>k}C_{jj}(v_A^* G\delta_j)^2\,d\mu
               -2v_A^*D_{>k}Y v_A,\\
 W_{kl}&=2\mathbf1_{k=l}\, w_kY_{k,k+1}
       -16\int\sum_{i\le\min(k,l),\ j>\max(k,l)}
                      C_{ii}C_{jj}G_{ij}^2\,d\mu ,
 \end{aligned}                                                       \tag{2}
$$
where $D_{>k}$ projects onto sites strictly beyond $k$. In particular $H$ is a positive definite Green kernel, with integrand of the [site and edge form](green-pair.md#a-finite-inequality). Each column of $K$ is nonnegative on the rows strictly to the left of the cut, nonpositive on the rows strictly to the right. The matrix $W$ is a Stieltjes matrix, meaning it is positive definite and all off-diagonal entries are nonpositive.

### Proof of the block formulas

An ordinary row price is $v_A^*Yv_A$. By (1),
$$
 \dot G=-O G-G O+4G C O G-\sum_B m_B G v_Bv_B^*G.
$$
Integrating the last term gives the response $-H m$. To obtain the remaining response as $K h$, choose $O=\sum_k h_k D_{>k}$. Any scalar part of $O$ cancels by scaling, equivalently by $2\int G C G\,d\mu=Y$ from integration of $(uG)'$. This identity also gives the claimed signs of $K$ away from the crossing edge. Positivity of $H$ follows from the squared Hilbert–Schmidt norm of $G^{1/2}(\sum m_A v_Av_A^*)G^{1/2}$ and linear independence of the incidence and site matrices.

To compute $W$, set $m=0$ and use two potentials $O=\operatorname{diag}o_i$, $V=\operatorname{diag}v_i'$ for the two variations in (1). Here $v_i'$ are scalar coordinates. The trace objective is the integral of
$$
 \log\det(L+C)+\log\det P-2n\log u
$$
for an interval of $n$ columns, by integrating each eigenvalue of $P^{1/2}LP^{1/2}$. Differentiation on affine mass paths near the given masses is justified by boundedness on $[0,1]$ and $O(u^{-2})$ decay at infinity, after combining the logarithms. Put $M=L+C$ and $T_O=OM+MO-4CO$, the first variation of $M$. The negative Hessian integrand is
$$
 \operatorname{Tr} G T_O G T_V +4\operatorname{Tr} OV (I-2CG).
$$
The second term uses the second variation $8COV$ of $C$. For the expansion use
$$
 \operatorname{Tr} O M V G-\operatorname{Tr} OV
     =\sum_i w_i G_{i,i+1}(o_i-o_{i+1})(v_i'-v_{i+1}').
$$
This follows by symmetrizing the double sum, since $M G=I$ and $M$ is tridiagonal. Expanding and pairing the off-diagonal terms now gives
$$
 \begin{aligned}
 &2\sum_i w_i G_{i,i+1}(o_i-o_{i+1})(v_i'-v_{i+1}')\\
 &\quad-16\sum_{i<j} C_{ii} C_{jj} G_{ij}^2 (o_i-o_j)(v_i'-v_j')\\
 &\quad+8\sum_i o_i v_i' \left(1-3C_{ii}G_{ii}
                      +2\sum_j C_{ii}C_{jj}G_{ij}^2\right).
 \end{aligned}
$$
The last parenthesis is the derivative of $u(1-C_{ii}G_{ii})$, so its integral vanishes. Expanding the differences through their intervening edges proves (2).

The unweighted quadratic form is $2\operatorname{Tr}P\dot X Y\dot X$ by the [Hessian identity](ray-transport.md#relation-to-the-hessian). To see strict positivity on $m=0$, a zero requires $\dot X=0$. Write $A=P^{1/2} X P^{1/2}$. Differentiating $XPX=L$ with (1) then gives $2 A O A=O A^2+A^2 O$. Diagonalize $A$ to see that $O$ commutes with it, hence with $A^2=P^{1/2}L P^{1/2}$. This tridiagonal matrix has nonzero off-diagonals so the diagonal $O$ is scalar. Thus $h=0$.

## The transported tangent

In the [stationary interpolation](ray-transport.md), let $\overline R_i=(R_i+R_{i+1})/2$. The second tangent in (1) of that note has the following components in the present coordinates,
$$
 \begin{aligned}
 \widetilde h_i&=\overline R_i h_i-m_i^{\rm edge}/(2 w_i^2),\\
 \widetilde m_i^{\rm edge}&=\overline R_i m_i^{\rm edge}-h_i/2,\\
 \widetilde m_i^{\rm site}
    &=R_i\left(\gamma \sigma_i+(1-\gamma) z_i\alpha_i\right)
                   +w_i\widetilde h_i-w_{i-1}\widetilde h_{i-1},
 \end{aligned}
$$
with $\sigma_i=\dot z_i-2o_i z_i$ and $\alpha_i=\dot w_i/w_i-2o_i$. Indeed if $\beta_i=\dot w_i/w_i-2o_{i+1}$, then $\alpha_i=h_i+m_i^{\rm edge}/w_i$ and $\beta_i=-h_i+m_i^{\rm edge}/w_i$. The weights on the three original increments give $\widetilde\alpha_i=R_i\alpha_i$, $\widetilde\beta_i=R_{i+1}\beta_i$, and $\widetilde\sigma_i=R_i(\gamma\sigma_i+(1-\gamma)z_i\alpha_i)$. Use $R_{i+1}-R_i=1/w_i$.

Accordingly $\mathcal H_\gamma$ is the expectation per site of the bilinear form
$$
 \langle \widetilde h,W h-K^*m\rangle
       +\langle \widetilde m,Hm-K h\rangle .                          \tag{3}
$$
Use one forward edge per site in taking the average. To justify the passage to the line, first apply the formulas for a finite input in $(h,m)$, with the other tangent likewise finitely supported. The coefficient identifications pass to the limit by the [resolvent estimates](ray-rigidity.md#entries-seen-from-the-far-right). They extend by summation to the expectation in (3). For clarity, when $i<j$ those estimates give
$$
 G_{ij}\lesssim p_i^{-1}\min(1,p_j^4/u^4).
$$
Thus $\int G_{ij}^2\,d\mu\lesssim p_j/p_i^2$ and
$\int C_{ii}C_{jj}G_{ij}^2\,d\mu\lesssim p_j^4/p_i^3$. Also $\int C_{ii}G_{ij}^2\,d\mu\lesssim(p_j/p_i)^3$ and $\int C_{jj}G_{ij}^2\,d\mu\lesssim(p_j/p_i)^2$. The bound on $K$ in either direction uses the sum on the side of the cut opposite the test vector, by the cancellation for scalar $O$. The tangent sizes are $h_i=O(1),m_i=O(p_i)$ and $\widetilde h_i=O(1/p_i),\widetilde m_i=O(1)$. Hence all the average sums converge absolutely, including after shifting a local factor to its neighboring site.

The Stieltjes property concerns only the unweighted principal block $W$. Controlling the mixed terms and the varying resistance weights in (3) remains necessary to obtain a sign for the transported form.

## An exact edge correction

One can remove the term $-h_i/2$ in $\widetilde m_i^{\rm edge}$ while retaining the endpoint identity (3) of [the transport note](ray-transport.md). More generally let $k\le0$ be constant and put
$$
 F_k(B)=B+k\log(1+1/B),\qquad
 T_i=F_k(B_i)+k\log(D_i/D_{i+1}).
$$
Interpolate $D_i,T_i$ linearly and recover $B_i$ by this equation. If $k<0$, $F_k$ is strictly increasing onto $\mathbb R$ with derivative $1-k/(B(B+1))>1$. The interpolation has uniform bounds of the required kind by compactness. For $k=0$ this is the original interpolation. In either case use the shunt path
$$
 s_i(\lambda)=\frac{u_i}{\gamma B_i(\lambda)^{1/\gamma}}
        \int_0^\lambda B_i(x)^{1/\gamma-1}\,dx
$$
with $u_i$ fixed to give the target value at $1$. Its derivative again gives $\gamma B_i\dot s_i=u_i-\dot B_i s_i$.

The identity $T_i=B_i+k\log(p_i/p_{i+1})$ gives $\dot T_i=\dot B_i-2k h_i$. Therefore on this path,
$$
 \int_0^1\big[\mathcal H_\gamma+2k\,\mathbb E(h_i\dot a_i)\big]\,d\lambda
              =-(t-b_\circ)\mathbb E u_i .
$$
Indeed the argument at a single profile in the transport proof uses $\dot B_i,\dot D_i,u_i$ as multipliers of $\dot a_i,\dot c_i,\dot b_i$ before integrating. The extra term changes the first multiplier to the constant $\dot T_i$. Equivalently, in (3) above, replace $\widetilde m_i^{\rm edge}$ by
$$
 \overline R_i m_i^{\rm edge}-(\tfrac12+2k)h_i
$$
and leave all the other components unchanged. This is precisely a change of the second edge mass variation by $-2k h_i$ without changing its column or shunt mass variations. Taking $k=-1/4$ gives the claimed cancellation.

## A positive weighted principal block

For a pure shunt tangent $\dot w=\dot p=0$, both the original and corrected transported forms satisfy
$$
 \mathcal H_\gamma\ \ge \frac{\gamma(1-\kappa)}{2(1+\kappa)}
 \mathbb E\frac{R_i\dot z_i^2\sqrt{p_i}}{L_{ii}^{3/2}},
 \qquad \kappa=\big(1+1/\sup_i B_i\big)^{-1/2}<1,                    \tag{4}
$$
using a common upper bound on $B_i$. The same argument applies without sign restrictions on $\dot z$.

Indeed, at fixed frequency and on any finite set of consecutive sites, write
$$
 T_{ij}=G_{ij}^2/(G_{ii}G_{jj}).
$$
This is a Markov correlation matrix, meaning $T_{ij}$ for $i<j$ is the product of the intervening adjacent coefficients $\rho_k=T_{k,k+1}$. Furthermore
$$
 0\le\rho_i\le R_i/R_{i+1}.
$$
Use the product formula for the Green entries and bound the ratio coming from the left by $w_i/(w_i+1/R_i)$, the ratio from the right by one. If $R$ denotes the diagonal matrix, the symmetric part of $R^{1/2} T R^{-1/2}$ is the average of two Markov correlation matrices, with respective coefficients
$$
 \rho_i\sqrt{R_{i+1}/R_i},\qquad \rho_i\sqrt{R_i/R_{i+1}}.
$$
Both are at most $\kappa$. A Markov correlation matrix with coefficients bounded by $\kappa$ dominates $(1-\kappa)/(1+\kappa)$ times the identity. For instance, its [inverse form](green-pair.md#a-finite-inequality) has absolute row sums at most $(1+\kappa)/(1-\kappa)$.

Apply this bound to the vector with entries $\sqrt{R_i}G_{ii}\dot z_i$. Integrate, average on long intervals and pass to the stationary limit using the geometric estimates above. Since
$$
 \int G_{ii}^2\,d\mu\ge\int (L_{ii}+u^2/p_i)^{-2}\,d\mu
                =\sqrt{p_i}/(2L_{ii}^{3/2}),
$$
this proves (4). For a related finite inequality one can even weight by $R_i^2$ instead of $R_i$. The first of the two Markov matrices is then positive semidefinite by a limit from coefficients below one. The other has coefficients at most $\kappa^4$, giving a lower bound $(1-\kappa^4)/(2+2\kappa^4)$ for the average.

## Eliminating all distant edge terms

In fact the whole Hessian admits a shorter form. All coupling between distinct edges passes through a *single* Markov kernel on the sites. This works for arbitrary tangents, before choosing weights.

At frequency $u$ write
$$
 T_{ij}=G_{ij}^2,\qquad g_i=G_{ii},\qquad d_i=(G C G)_{ii},
 \qquad D_i=g_i-2d_i=\partial_u(u g_i).
$$
Here $T$ is unnormalized and $d_i,D_i$ are frequency functions local to this section. Write $m_i=m_i^{\rm edge}$, $n_i=m_i^{\rm site}$. At edge $i$ ending at $j=i+1$ use
$$
 \begin{aligned}
 \rho_i&=G_{ij}^2/(g_i g_j),&
 \kappa_i&=w_i^2(1-\rho_i)/(1+\rho_i),&
 \nu_i&=2\rho_i/(w_i^2(1+\rho_i)),\\
 a_i&=1-\frac{2G_{ij}}{g_i(1+\rho_i)},&
 b_i&=1-\frac{2G_{ij}}{g_j(1+\rho_i)} .
 \end{aligned}
$$
The letters $a_i,b_i$ in this section are regression coefficients. Define a frequency-dependent vector $Z$ by starting with $Z_i=n_i$ at each site and adding the following contributions for each edge,
$$
 \begin{array}{ll}
  Z_i\mathrel{+}= a_i m_i - 4\kappa_i d_j h_i ,&
  Z_j\mathrel{+}= b_i m_i + 4\kappa_i d_i h_i .
 \end{array}                                                         \tag{5}
$$
Finally let
$$
 \begin{aligned}
 A_i&=\int\nu_i\,d\mu,\qquad
 B_i=\int(b_i D_j-a_i D_i)\,d\mu,\qquad
 C_i=\int(2w_i G_{ij}-16\kappa_i d_i d_j)\,d\mu .
 \end{aligned}
$$
These three scalars are independent of the tangent.

**Proposition.** The bilinear form in (3) equals
$$
 \boxed{\quad
 \int \widetilde Z^* T Z\,d\mu
 +\sum_i \begin{pmatrix}\widetilde m_i&\widetilde h_i\end{pmatrix}
      \begin{pmatrix}A_i&B_i\\ B_i&C_i\end{pmatrix}
      \binom{m_i}{h_i}.
 \quad}                                                             \tag{6}
$$
The sum here is over edges. Use the same rule (5) for the tilded tangent. The formula is finite-dimensional, or in expectation per site on the stationary line. In particular it applies with the corrected weights. The local matrices in (6) need not be assumed positive.

### Proof

We perform the algebra at fixed frequency. As in [the regression proof](green-pair.md#a-finite-inequality), regress each edge tensor onto its two site tensors. The coefficients are exactly $a_i,b_i$ above. For example $a_i$ is obtained by subtracting the squared adjacent regression onto $j$ times the corresponding equation at $j$, and dividing by $1-\rho_i^2$. The squared residual is
$$
 (g_i+g_j-2G_{ij})^2-a_i(g_i-G_{ij})^2-b_i(g_j-G_{ij})^2=\nu_i.
$$
Here $G_{ij}=w_i(g_i g_j-G_{ij}^2)$ by eliminating the two exterior networks. The residual is orthogonal to all site tensors and to all other residuals by the Green product rule. Thus the frequency form for $H$ in (2) is
$$
 M^* T M+\sum_i\nu_i m_i^2,\qquad
 M_i=n_i+a_i m_i+b_{i-1}m_{i-1}.
$$

For the mixed block, let $o=(o_i)$ with increments $h_i$ and use a frequency version of the response $K h$. At a site $i$ this is
$$
 U_i=4[(T C o)_i-d_i o_i].
$$
Indeed we may add $2o_i D_i$ to the raw response at frequency $u$, since $D_i$ integrates to zero. At an edge do the same using the potential average $\bar o_i=(o_i+o_j)/2$ and the derivative of $u v_i^*G v_i$ in place of $D_i$. Thus the edge response is
$$
 4\sum_k C_{kk}(G_{ik}-G_{jk})^2(o_k-\bar o_i)
              + h_i(g_i-g_j).
$$
By the regression, $(G_{ik}-G_{jk})^2=a_i G_{ik}^2+b_i G_{jk}^2$ for every $k$. Subtracting $a_i U_i+b_i U_j$ from the last display leaves
$$
 h_i(g_i-g_j-2a_i d_i+2b_i d_j)=h_i(a_i D_i-b_i D_j),
$$
where $a_i g_i-b_i g_j=g_i-g_j$.

Now $T^{-1}$ is tridiagonal with off-diagonal $-\kappa_i$ at edge $i$ by the Markov product rule. Since $T C\boldsymbol1=d$,
$$
 (T^{-1}U)_i
 =4(\kappa_i d_{i+1}h_i-\kappa_{i-1} d_{i-1}h_{i-1}).
$$
This gives $Z=M-T^{-1}U$ in (5). To complete the square one uses
$$
 U^* T^{-1}U
 =-16\sum_{i<j}C_{ii}C_{jj} G_{ij}^2(o_i-o_j)^2
        +16\sum_i\kappa_i d_i d_{i+1} h_i^2 .
$$
To verify it, expand $U/4=T C o-\operatorname{diag}(d)o$. The row sums of $C T C$ and $\operatorname{diag}(d)T^{-1}\operatorname{diag}(d)$ both equal $C d$, so their quadratic forms after subtraction of this diagonal are sums over differences. Substituting in (2) cancels the entire nonlocal part of $W$. This proves (6) by polarization and integration.

On the stationary line use the same calculation for finite supports before averaging. For example $0\le d_i\le g_i$, $|D_i|\le g_i$, $|a_i|,|b_i|\le 1$ and $\kappa_i\le w_i^2$. In (5) the term $\kappa_i d_j$ is $O(w_i)$ uniformly, since $g_j\lesssim1/p_j$. Thus $Z_i=O(p_i)$ and $\widetilde Z_i=O(1)$. The Green estimates used after (3) justify each passage to the stationary limit.

### Two scalar variables per edge

Define $\phi>0$ and $\psi$ at the edge by
$$
 e^{-\phi}=G_{ij}/\sqrt{g_i g_j},\qquad
 \psi=\tfrac12\log(g_i/g_j).
$$
Then the coefficients have the equivalent expressions
$$
 \begin{aligned}
 w_i^2 A_i&=\int(1-\tanh\phi)\,d\mu,\\
 w_i B_i&=2\int\frac{u\psi'}{\sinh(2\phi)}\,d\mu,\\
 C_i&=\int\left(\frac{2(u\psi')^2}{\sinh(2\phi)}
                         -\frac{u^2\phi''}{2\sinh^2\phi}\right)d\mu.
 \end{aligned}
$$
For the first two use $\rho_i=e^{-2\phi}$ and $D_i/g_i-D_j/g_j=2u\psi'$. The last follows from
$$
 2w_iG_{ij}-16\kappa_i d_i d_j
 =\frac{2\rho_i}{1-\rho_i}
  -\frac{4\rho_i(1+\rho_i)}{(1-\rho_i)^3}(u\phi')^2
  +\frac{4\rho_i}{1-\rho_i^2}(u\psi')^2 .
$$
Indeed $G_{ij}=w_i g_i g_j(1-\rho_i)$ gives $g_i g_j=\rho_i/(w_i^2(1-\rho_i)^2)$, identifying the sum of the two logarithmic derivatives. Integrate the first term by parts twice using $\partial_u^2(\rho_i/(1-\rho_i))$ to obtain the formula. The boundary terms vanish by the resolvent estimates, $\rho_i\le R_i/R_j<1$ and the high-frequency decay $\rho_i=O(u^{-4})$. Derivative bounds follow by differentiating the series rules at fixed edge or using $G'=-2G C G/u$.
