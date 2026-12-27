# A unitary identity for the pivot comparison

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

Use a stationary law of whole-line profiles with the [pivot equations](ray-pivots.md), and the prices
$$
 X_{ii}=v_i^*Yv_i=t,\qquad z_i(Y_{ii}-t)=0.
$$
Take the same-price bare reference with $r=\sqrt q$, $w=2/(1+q)$, $b^0=Y^0_{00}\le t$, $g^0=t-b^0$ and $m=b^0-t/2$. For the cut immediately before $i$ let $G_i$ be the supporting function of its right half, $D=(-\infty,i)$ and $R=[i,\infty)$. The following variables absorb the right static admittance into the two entries of a bidiagonal operator:
$$
 \rho_i=1/G_i(1),\quad d_i=w_{i-1}/\rho_i,\quad
 a_i=\sqrt{d_i/p_i},\quad c_i=\rho_i\sqrt{d_i/p_{i-1}},\qquad
 \eta_i=Y_{i-1,i},\quad b_i=Y_{ii},
$$
$$
 h_i=(b_i-\rho_i\eta_i)/t,\qquad k_i=(b_{i-1}-\eta_i/\rho_i)/t .
$$
In the formulas below $W^0$ is a fixed orthogonal convolution, $W$ an orthogonal operator of the actual profile, $\tau$ the expected diagonal and $\|M\|_\tau^2=\tau M M^*$. Upper diagonals correspond to positive Laurent powers. Put
$$
 f(z)=\prod_{n\ge1}\frac{1-q^{2n-1}z/r}{1-q^{2n}z/r},\qquad
 K=\frac{1}{\sqrt w(1-q)}.
$$

**Theorem.** There is an exact identity
$$
\begin{aligned}
 0={}&\frac{t}{w(1-q)}
    \mathbb E\big[h_i(a_i-\sqrt w)^2+k_i(c_i-r\sqrt w)^2\big]
       -K\|(W-W^0)f^*\|_\tau^2\\
 &+\mathbb E\Big[
    (\rho_i^{-1}-1)\Big(\frac{1-\rho_i}{1-q}\eta_i+\frac{t}2-\eta_i\Big)
     +g^0\Big(\sum_{j\ge i} z_j/w_{i-1}-(\rho_i^{-1}-1)\Big)
     +\Delta_i+\mathcal R_i\Big] .                                      \tag{1}
\end{aligned}
$$
Here $h_i,k_i$ are strictly positive. The $g^0$ term is nonnegative, and $\Delta_i\ge0$ is the slack in the pivot support inequality, specified below. The term with $\eta_i$ is nonnegative if $b_i\le t$ everywhere, in particular if all singleton equations hold. The signed remainder $\mathcal R_i$ has the exact quadratic minimization (6) below. Neither $\mathcal R_i$ nor the displayed negative square has been absorbed. Thus (1) is a necessary test. A positive global estimate would require further control.

## Right static elimination

The number $d_i$ is the minimum energy on $R$ at unit potential at $i$, including the cut edge. Consequently
$$
 d_i=w_{i-1}+z_i+w_i(1-\rho_{i+1}),\qquad
 1\le G_i(1)\le1+\sum_{j\ge i}z_j/w_{i-1}.
$$
Use series elimination for the first identity and the constant potential for the inequality. Thus $\rho_i$ is bounded away from zero. Define a lower bidiagonal $J$ by $J_{ii}=a_i$, $J_{i,i-1}=-c_i$. Put
$$
 S=P^{1/2}X P^{-1/2},\qquad W=S J^{-1}.
$$
The ratio $c_i/a_i=\rho_i\sqrt{p_i/p_{i-1}}$ gives a bounded lower triangular inverse of $J$, by the convergent forward series. The entry bounds in the pivot test give a bounded $S$ with bounded inverse $P^{1/2}Y P^{-1/2}$, and
$$
              S^* S=P^{-1/2} L P^{-1/2}=J^*J .
$$
Hence $W$ is orthogonal. All these operators have uniformly exponentially decaying entries. Using $W^*=J S^{-1}$ gives
$$
 W_{ii}=t a_i h_i,\quad -W_{i-1,i}=t c_i k_i,\qquad
 1=a_i^2 h_i+c_{i+1}^2 k_{i+1}.                                       \tag{2}
$$
The last identity is the diagonal of $WJ=S$. The first weight $h_i$ is positive by the maximum principle for the voltage at $i-1$ from a source at $i$. For $k_i$, at every positive frequency the voltage at $i$ from a source at $i-1$ is strictly less than $\rho_i$ times the source voltage. Indeed the positive-frequency admittance at $i$ including the cut weight exceeds $d_i$ by at least its frequency shunt. Integrate both statements by the Green formula.

In the bare case $J^0$ has symbol $\sqrt w (1-r/z)$, while $S^0$ has symbol $\sqrt w f(z) f(q/z)$ by the bare product. Since $f(z)f(qz)=1-rz$,
$$
 W^0(z)=f(z)/f(1/z).
$$
Put $A_i=W_{ii}-r W_{i-1,i}$ and $A^0=t/\sqrt w$. By (2) and stationarity,
$$
\begin{aligned}
 2K(A^0-\mathbb E A_i)
  ={}&\frac{t}{w(1-q)}
        \mathbb E[h_i(a_i-\sqrt w)^2+k_i(c_i-r\sqrt w)^2]\\
    &+\mathbb E\frac{(\rho_i^{-1}-1)(q-\rho_i)\eta_i}{1-q}.             \tag{3}
\end{aligned}
$$
Indeed completing the squares leaves $1-w\mathbb E(h_i+q k_i)$. At $\rho_i=1$ in the definitions of these two weights their means both equal $1/2$ by the edge equation. The remaining change gives the last term.

## Singular node trials

Use the positive bare nodes $s_j$ in [the determinant formula](ray-nodes.md). Denote the bare endpoint coefficients by $\beta_j$ as in (5) of the pivot test. Put $x_j=s_j^2$. In particular
$$
  \sum_j\beta_j^2=b^0,\qquad
  \sum_j\beta_j^2 s_j=m.
$$
The second equality uses the bare neighboring inverse entry. Let
$$
 \Delta_i=b^0-\sum_j\beta_j^2 G_i(x_j)-(b_i-\eta_i)
                            -g^0\sum_{l\ge i} z_l/w_{i-1}.
$$
It is nonnegative by (6) of the pivot test applied to the bare half. Its expectation obeys
$$
 0=\mathbb E\Big[\Delta_i+g^0\sum_{l\ge i} z_l/w_{i-1}
                          +\sum_j\beta_j^2(G_i(x_j)-s_j)\Big].             \tag{4}
$$

Write $M_i=W_{DR}$ as a matrix with indices $l,n\ge0$, corresponding to row $i-1-l$ and column $i+n$. Write $M^0$ for the bare matrix at the same cut and $E_i=M_i-M^0$. The following quadratic trial works for all $0<x\le1$:
$$
  G_i(x)=\min_{u_0=\rho_i^{-1/2}}\big(x\|u\|^2+(1-x)\|M_i u\|^2\big).     \tag{5}
$$
Indeed in the variational definition of $G_i$ change variables to $u=(JP^{1/2})_R v/\sqrt{w_{i-1}}$ for a physical potential $v$ on $R$ with $v_i=1$. This is bijective onto the indicated affine hyperplane and turns $P_D^{1/2} X_{DR}v/\sqrt{w_{i-1}}$ into $M_i u$.

At $x=x_j$ denote the bare minimizing vector in (5) by $u_j$, with $y_j=M^0 u_j$. Its cost is $s_j$. Thus
$x_j u_j+(1-x_j)(M^0)^* y_j=s_j e_0$.
An exact expansion at these vectors is
$$
\begin{aligned}
 G_i(x_j)-s_j
     &=s_j(\rho_i^{-1}-1)+2(1-x_j)\langle y_j,E_i u_j\rangle+R_{ij},\\
 R_{ij}&=\min_{v_0=\rho_i^{-1/2}-1}
   \left[x_j\|v\|^2-s_j v_0^2+
       (1-x_j)\big(\|E_i u_j+M_i v\|^2+2\langle y_j,E_i v\rangle\big)\right],
 \\
 \mathcal R_i&=\sum_j \beta_j^2 R_{ij}.                                  \tag{6}
\end{aligned}
$$
This follows by substituting $u=u_j+v$ and writing $2v_0=\rho_i^{-1}-1-v_0^2$. There is no convergence problem at the small nodes since
$\sqrt{1-x_j}\|y_j\|\le\sqrt{s_j}$ and $\|u_j\|\le1/\sqrt{s_j}$.
The first line bounds $R_{ij}$ uniformly, using $G_i(x_j)\le G_i(1)$.

## A triangular factor for the gradient

Reflect the bare left half in the cut and write $X_+=X_R^0$, $-H=X^0_{DR}$. Put $T=H X_+^{-1}$ as in the half-line Cauchy calculation of [the node formula](ray-nodes.md#a-half-line-cauchy-matrix). Let $v_j$ be the bare minimizing physical potential at $x_j$ in units with right endpoint mass one. In the notation of the pivot test, if $e_j'$ are the orthonormal eigenvectors of the bare $S_R^2$, then $\beta_j v_j=(Y_R^0)^{1/2}e_j'$. Therefore
$$
 \sum_j \beta_j^2(1-x_j) v_j v_j^*=X_+^{-1}
$$
in the strong topology. By the change of variables in (5),
$$
 (u_j)_n=q^{n/2}\big((v_j)_n-(v_j)_{n-1}\big),\qquad
 (y_j)_l=-q^{-(l+1)/2} (H v_j)_l/\sqrt w ,
$$
using zero at index $-1$. Here $(l,k)$ in the cut block is on global upper diagonal $l+k+1$, so stationarity uses $(W-W^0)_{0,l+k+1}$. Thus the gradient in (6) satisfies
$$
 \mathbb E\sum_j \beta_j^2(1-x_j)\langle y_j,E_i u_j\rangle
       =\sum_{n\ge1} C_n\,\mathbb E(W-W^0)_{0,n},\qquad
 C_n=-\!\!\sum_{l+k=n-1}\frac{q^{(k-l-1)/2}}{\sqrt w}
                                     (T_{l,k}-T_{l,k-1}),              \tag{7}
$$
with the same zero convention. Summations can be exchanged by exponential decay of $E_i$ in the sum of the two indices and the bounds after (6).

Write $g(z)=f(rz)$ and $b(z)=1/g(z)$. The triangular factorization giving the Cauchy matrix is $T_{l,k}=-\sum_{a=0}^k g_{l+a+1} b_{k-a}$. Consequently
$$
\begin{aligned}
 C(z)&=\sum_{n\ge1} C_n z^n
   =\frac{(1-rz)b(rz)}{\sqrt w}\sum_{n\ge1} g_n (z/r)^n
                   \sum_{a=0}^{n-1}q^a\\
  &=K f(z)(f(z)-f(qz))
   =K(f(z)^2-1+rz).
\end{aligned}
$$
The series converge absolutely on the circle by the bare product. This expression gives the exact cost of the full gradient. Indeed $W^0 f^*=f$ and the two operators $W,W^0$ are orthogonal, so
$$
 2\tau (W-W^0)(f^*)^2=-\|(W-W^0) f^*\|_\tau^2 .
$$
Twice (7) is now $2K(A^0-\mathbb E A_i)-K\|(W-W^0) f^*\|_\tau^2$. Substitute this and (3) into the expansion (4), (6). The static cost beside $g^0\sum_{l\ge i} z_l/w_{i-1}$ is
$$
 (\rho_i^{-1}-1)\left(m+\frac{q-\rho_i}{1-q}\eta_i\right).
$$
Using $m=t/2-g^0$ gives (1).

## Determinants of neighboring restrictions

There is also an exact formula involving only squared singular values of consecutive rectangular blocks of the same orthogonal matrix. Let $M_i'$ be $M_i$ with column zero removed. For $0<x\le1$ put $s=x^{-1}-1$. Then
$$
 \frac{\rho_i G_i(x)}{x}
   =\frac{\det(I+s M_i^*M_i)}{\det(I+s (M_i')^* M_i')}.
$$
This is the Schur complement in (5). All cross-blocks are Hilbert-Schmidt by exponential decay. The operator $M_i'$ also results from deleting row zero of $M_{i+1}$. Consequently
$$
 \mathbb E\log\frac{\rho_i G_i(x)}x
  =-\mathbb E\log\langle e_0,(I+s M_i M_i^*)^{-1}e_0\rangle .
$$
Use stationarity for the numerator determinant, $\det(I+s M_i^* M_i)=\det(I+s M_i M_i^*)$, and the Schur complement for the row deletion. These assertions are independent of the sign question in (1).
