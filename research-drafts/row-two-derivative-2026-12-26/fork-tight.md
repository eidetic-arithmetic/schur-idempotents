# Bounds at a fixed column in the lower fork cylinders

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

## A refinement of the replay

The [additional checker](fork-tight.py) runs the [entire continuation test](fork-coverage.md) on the indicated trees and takes four further maxima for each of several fixed cuts and price bands. The original test is sufficient for the rank argument.

Use the notation of [the physical iteration](ray-depth.md), in particular
$$
 \sigma=\log(q_*/q_t),\qquad
 D'_i=\log(q_i/q_t),\qquad
 V'_i=\log(d_i/d_t)-D'_i/2,\qquad
 R_i(s)=p_i/J_i(p_i s).
$$
Here $q_*$ is the bare ratio at the transition, $d_t=2q_t/(1+q_t)$ and $R^\circ$ is the corresponding input resistance function at the actual price $t$.

**Proposition.** A successful run of the checker gives the following uniform bound. A row
~~~text
bound h n U V Z E
~~~
applies on every tested leaf whenever $\sigma\le h$. It gives
$$
 |D'_i|\le U,\qquad |V'_i|\le V,\qquad 0\le e_i\le Z\quad(i\ge n),
 \qquad \|R_n-R^\circ\|_\infty\le E .
$$
Read $h$ as the decimal band endpoint, and round the four output maxima up when transcribing the binary64 results. All four estimates concern the actual optimizer constructed by the continuation theorem, simultaneously for every arrangement of the available singletons still undecided.

## Proof

In a leaf write $t^\circ$ for the trial price and $r$ for the vector called <code>r</code> by <code>entry</code>. It consists of absolute bounds in the raw variables after the final remainder sweep, increased by $10^{-12}$. These bounds apply at their own sites in the actual geometry. After the stencils and caps are stationary the bounds repeat exactly, as in [the array description](fork-coverage.md#the-arrays-and-the-trial). The suffix maxima used there for shifting the finite test are unnecessary here. In particular $|t^\circ-t|\le r_0$.

First choose a candidate bracket $[a,b]$ for $q_t$ about the last trial ratio. Its choice is untrusted. Test that it is inside $[.761,.770]$ and
$$
 T(\sqrt a)>t^\circ+r_0,\qquad
 T(\sqrt b)<t^\circ-r_0.
$$
Use [the same Lambert test](fork-coverage.md#from-the-geometry-checks-to-translated-rigidity), through index 220 with positive Horner summation. The tail of the denominator series is bounded by $443^2(.770)^{221}/(1-.78)<10^{-18}$. Up to index 220 each term of that series, traced through the summation, uses at most 442 arithmetic operations. With unit roundoff $2^{-53}$ the relative error is below $10^{-13}$ even after the rational operations and square root (allow four ulps for the power $1/2$ in this supplementary check). Thus the absolute margin $10^{-11}$ suffices, with the same floating point assumptions as [the main test](fork-coverage.md#arithmetic). For the band $\sigma\le h$ intersect with
$$
             [.7680624486259(1-h),.7680624486261].
$$
This contains the required interval even after rounding, using [the critical bracket](ray-linear.py) and $e^{-h}\ge1-h$. A case can be skipped only if the two intervals are separated by at least $10^{-12}$. If the intersection is empty within this margin the case is immaterial.

At one edge write $q,d$ for the trial pair, and $u,v$ for the bounds from $r$ on the variation of $\log q$ and of $\log d-\tfrac12\log q$. Put
$$
 c(x)=\frac{d^2(1+x)^2}{4xq}.
$$
Since $c$ is decreasing, we may take
$$
 D_i^+=\max(q/a,b/q)-1+u,\qquad
 V_i^+=\tfrac12(\max(c(a),1/c(b))-1)+v
$$
as bounds for the two absolute displacements. Indeed $|\log x|\le\max(x,1/x)-1$ and the variation of $\log c(x)$ at fixed $x$ costs just $2v$, as the two occurrences of the log ratio cancel. For $e_i^+$ use the specified trial shunt fraction plus its radius, or the cap on the [coupled variable](fork-continuation.md#coupling-consecutive-upper-bounds) at any optional site. Use zero for known absences.

For the last estimate put $E_i=\|R_i-R^\circ\|_\infty$. Start just beyond the first specified mark $f$, using the strictly positive lower bound $z$ for its shunt fraction from the test. By the [resistance recurrence](ray-depth.md#errors-from-changing-the-past),
$$
 E_{f+1}\le1.35(1.7+1/z)+5,\qquad
 E_{i+1}\le Q_i E_i+20D_i^++3V_i^++25e_i^+,
 \qquad Q_i=q/(1-u).
$$
First replace the incoming function by $R^\circ$ with cost at most $q_i E_i\le Q_i E_i$. We allow $Q_i>1$. Then $R^\circ\le4.2$ and removing the singleton costs at most $1.35(4.2)^2 e_i^+$. For the remaining changes use the segment in log coordinates. The term $q_i/d_i$ has log derivatives $1/2,-1$ in the two coordinates, and the parallel resistance at the bare input after the change of frequency has absolute log slope at most two. The coefficients needed are bounded by
$$
 1.35(.5/.62+3\cdot4.2)<20,\qquad 1.35/.62<3
$$
using the [geometric checks](fork-coverage.md#geometric-checks).

The bounds on $D_i^+,V_i^+,e_i^+,Q_i$ in the program include a further absolute $10^{-11}$, enough for fewer than 30 operations on inputs bounded by 4 with the displayed denominators bounded away from zero. In particular $1-u>.84$ by the log shift test. The lower bound on the first mark has $10^{-12}$ subtracted after forming the difference. The iteration for $E_i$ has only positive operations and at most 118 steps. The relative inflation $1+10^{-8}$ covers these operations and the initial positive expression, even counting 30 operations per step.

## Replay

Run as for the main test with the same manifest and index conventions.
~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
leancap-run python3 -B fork-tight.py
~~~
For separate ranges take the coordinatewise maximum of like rows. The maxima are used only for the sharper bounds.
