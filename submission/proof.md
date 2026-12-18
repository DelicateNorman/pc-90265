# Suppression of angular fluctuations in point vortex time averages

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Physics Commons PC-90265 / Partial result / 18 December 2026

## 1. A bound beyond the instantaneous fluctuation scale

Consider the unit-circulation, labeled point vortices in [1, 2].
Identify the plane with $\mathbb C$, let $Jx=ix$ and put
$K(x)=Jx/|x|^2$. The equations and initial law are
$$
 \dot W_i=\frac1{2\pi}\sum_{j\ne i}K(W_i-W_j),\qquad
 W(0)\sim\text{uniform on }
 \Gamma_N=\left\{\sum_i W_i=0,\ \sum_i |W_i|^2=N\right\}.
$$
Let $\mu_T$ be the empirical probability measure averaged over
$0\le t\le T$, and $\mathcal R$ the average over all planar
rotations, on functions or measures. Use $\mu_\infty$ for the
almost sure weak limit. Averages in probability norms below are
over the initial configuration, **after** taking the indicated
time average along each trajectory.

**Theorem.** Let $N\ge4$, $1\le q<\infty$ and $k$ a nonnegative
integer. For a complex $C^2$ function $f$ on the plane set
$$
 A_k(f)=\sup_x(1+|x|)^{-k}
 \big(|f(x)|+|\nabla f(x)|+|\nabla^2 f(x)|\big).
$$
If this is finite, then for every $0<T\le\infty$,
$$
 \boxed{\displaystyle
 \left\|\int f\,d(\mu_T-\mathcal R\mu_T)\right\|_{L^q}
 \le C_{k,q} A_k(f)
 \left(\frac1N+\frac{1}{N^{3/2}T}\right) .}                 \tag{1}
$$
The last term is zero at infinity. Constants do not depend on
$f,N,T$. In particular:

* For every fixed pair of distinct nonnegative integers $a,b$,
  the mean square of the limiting moment of $z^a\bar z^b$ is
  $O_{a,b}(N^{-2})$. This improves the order $N^{-1}$ upper
  bound in [1] for the quadrupole $(a,b)=(2,0)$ and treats
  the entire off-diagonal family. The **instantaneous**
  quadrupole has mean square $2/N$ [1].
* Simultaneously in a weak norm on measures, for $s>3$,
$$
 \big\|\,\|\mu_T-\mathcal R\mu_T\|_{H^{-s}(\mathbb R^2)}
 \,\big\|_{L^q}
 \le C_{s,q}\left(N^{-1}+N^{-3/2}/T\right).                 \tag{2}
$$
  Thus on any joint realization of the different initial spheres
  with the required marginals the infinite-time norm is almost
  surely $O_\epsilon(N^{-1+\epsilon})$ for each $\epsilon>0$.

This is an estimate at each $N$, allowing the long-time limit
**before** taking $N$ large. It does not imply exact radiality for
almost every configuration at a given $N$, as asked by Caglioti
and Cecchini [2, Conjecture 1.1].

**Method.** Lift the sphere to independent Gaussian positions.
A derivative along the dynamics is a sum over pairs. We choose its
one-point test so that conditioning the pair kernel on one position
reproduces the desired angular observable, with a correction for
random translations. The remaining pair sum has vanishing
one-position averages, so its fluctuations cost $N^{-1}$ rather
than $N^{-1/2}$. No independence between different times is used.
The integral operator that occurs is related to the Gaussian vortex
linearization in [3, (2.7), (2.13)–(2.15)]. We derive the needed
inverse directly, including the translation modes and growth bounds;
no viscous decay estimate is being used.

## 2. The Gaussian lift

For clarity, the collision-free dynamics is global. Antisymmetry and
$x\cdot K(x)=0$ give constant center and squared norm. The field is
$J$ applied componentwise to the gradient of the sum of pair log
distances, times $1/(2\pi)$. Hence this sum is conserved and the
field is divergence free. With the radius bounded, a fixed positive
product of distances excludes collisions. The divergence statement
also holds on the centered subspace by translation invariance and
zero center velocity, and on each centered sphere by zero radial
component at all radii. Thus normalized surface measure is preserved;
the diagonals have measure zero. Birkhoff applied to a countable
dense family of continuous functions on the disk of radius $\sqrt N$
gives the asserted existence of $\mu_\infty$ by compactness.

Write $\gamma(x)=\pi^{-1}e^{-|x|^2}$ for the planar Gaussian density,
and take $N$ independent samples $Y_i(0)$. Define
$$
 c=\frac1N\sum_i Y_i(0),\qquad
 S^2=\frac1N\sum_i|Y_i(0)-c|^2,\qquad
 W_i(0)=\frac{Y_i(0)-c}{S}.
$$
By orthogonal decomposition and polar coordinates, $c,S,W(0)$
are independent. Here $\sqrt N c$ has density $\gamma$,
$NS^2$ is a sum of $N-1$ independent mean-one exponentials,
and $W(0)$ has the required surface law. Keep $c,S$ fixed and set
$Y_i(t)=c+S W_i(t)$. At every deterministic time the $Y_i(t)$
are again independent with density $\gamma$, and homogeneity gives
$$
 \dot Y_i(t)=\frac{S^2}{2\pi}\sum_{j\ne i}K(Y_i(t)-Y_j(t)).  \tag{3}
$$
In particular we have not changed the observation horizon by a
random amount.

We will use the following elementary bounds, for each fixed
$q\ge1$. A bar over a one-point function denotes its empirical
mean on the $Y_i$ at a common time, and $\gamma h=\int h(x)\gamma(x)\,dx$.
Then
$$
 \|\overline h-\gamma h\|_q\le C_q N^{-1/2}\|h\|_{L^{2\lceil q\rceil}(\gamma)},
 \qquad
 \|c\|_q+\|S-1\|_q\le C_q N^{-1/2}.
$$
For the first bound expand the centered moment of even order
$2\lceil q\rceil$: any index used once gives zero, so at most
$\lceil q\rceil$ distinct indices occur; bound each term by
Hölder. The same argument for the exponentials, with
$|S-1|\le |S^2-1|$, proves the second. We will work on
$E=\{S\ge1/2\}$; by the Laplace transform
$\Pr(E^c)\le e^{N/4}2^{-(N-1)}$.

## 3. The first-order correction for centering

Normalize $A_k(f)\le1$. With bilinear dot products for complex
functions, define
$$
 F=f-\mathcal R f,\qquad D=\gamma(\nabla F),\qquad
 h(x)=F(x)-D\cdot x.
$$
Both $F,h$ have zero circular means at every radius. Also
$$
 \gamma(x\cdot\nabla F)=0,\qquad
 \gamma(x_j h)=0\quad(j=1,2),                              \tag{4}
$$
where $x_j$ denotes a Cartesian component here. The first follows
by differentiating the zero circular mean in the radial direction.
For the second use Gaussian integration by parts
$\gamma(\partial_j F)=2\gamma(x_j F)$ and covariance $I/2$.

At every fixed time,
$$
 \left\|\mathbf1_E\left(\frac1N\sum_i F(W_i)-\overline h\right)\right\|_q
 \le C_{k,q}/N.                                            \tag{5}
$$
Indeed Taylor expand at $Y_i$ with increment
$\xi_i=(S^{-1}-1)Y_i-c/S$. On $E$ the averaged remainder is bounded by
$$
 C_k(|S-1|^2+|c|^2)\,\frac1N\sum_i(1+|Y_i|+|c|)^{k+2}.
$$
This is $O_{k,q}(N^{-1})$ in $L^q$ by Section 2 and Hölder.
The averaged linear term is
$$
 (S^{-1}-1)\overline{x\cdot\nabla F}-(c/S)\cdot\overline{\nabla F}.
$$
By (4) and Section 2 it equals $-c\cdot D$ up to the same order
on $E$ (use $|S^{-1}-1|\le2|S-1|$ there). Now
$\overline Y=c$, i.e. the mean of the sample positions is $c$.
This proves (5). In particular the translation mode cannot in
general be omitted; for $f(z)=z$ it removes the entire first-order
observable.

## 4. Matching the one-position projection

For a scalar test $\psi$ define a symmetric pair kernel and its
one-position average by
$$
 B_\psi(x,y)=(\nabla\psi(x)-\nabla\psi(y))\cdot K(x-y),\qquad
 T\psi(x)=\int B_\psi(x,y)\gamma(y)\,dy .
$$
Here $T$ as an operator will be used only in this section and the
inverse construction. We need the following assertion:

**Lemma.** For $h$ above there is a $C^2$ test $\psi$ with
$\mathcal R\psi=0$, $T\psi=h$, and
$$
 |\psi(x)|+|\nabla\psi(x)|+|\nabla^2\psi(x)|
 \le C_k(1+|x|)^{b_k}                                     \tag{6}
$$
for some finite $b_k$ depending only on $k$.

**Projection formula.** Let $\partial_\theta=Jx\cdot\nabla_x$,
$U=\partial_\theta\psi$ and
$$
 \Omega(r)=\frac{1-e^{-r^2}}{r^2},\quad \Omega(0)=1,\qquad
 \mathcal V u(x)=\int\log|x-y|\,u(y)\gamma(y)\,dy .
$$
Then
$$
 T\psi=\Omega U+2\mathcal V U .                            \tag{7}
$$
Indeed $K*\gamma=Jx\,\Omega(|x|)$ by the circular mean
$\log\max(r,s)$ of the logarithm and radial mass $1-e^{-r^2}$.
For the second gradient in $B_\psi$, integrate by parts in $y$.
The divergence of $K(x-y)$ is zero, with no flux on a circle
about $x$; Gaussian decay handles infinity. The resulting term is
$$
 -2\int\psi(y)\,y\cdot K(x-y)\gamma(y)\,dy
 =2\partial_{\theta_x}\mathcal V\psi(x)
 =2\mathcal V(\partial_\theta\psi)(x).
$$
Here $-y\cdot K(x-y)=\partial_{\theta_x}\log|x-y|$ and rotations
commute with $\mathcal V$. The differentiated kernel is locally
integrable. This proves (7), including the sign.

**Fourier equation.** Use the radial probability $d\sigma(s)=
2s e^{-s^2}ds$ and angular coefficients with basis $e^{im\theta}$
and normalized circle measure. We first solve (7) for $U$ with
zero circular mean. For $m\ne0$, $l=|m|$, the equation on $r>0$
is
$$
 \Omega(r) U_m(r)-
 \frac1l\int \left(\frac{\min(r,s)}{\max(r,s)}\right)^l
 U_m(s)\,d\sigma(s)=h_m(r).                              \tag{8}
$$
This follows by expanding the real logarithm for unequal radii:
the coefficient of frequency $m$ is minus the ratio power divided
by $2l$. Equal radii have zero radial measure and the logarithmic
singularity is integrable. Formula (8) exhibits the same ratio
kernel as in the Gaussian vortex problem [3], in the present
length and probability conventions.

Write $U_m(r)=r v_m(r)$, $g_m(r)=h_m(r)/(r\Omega(r))$ and
$R(r,s)=\min(r,s)/\max(r,s)$. Then
$$
 (I-P_l)v_m=g_m,\qquad
 P_l(r,ds)=\frac{R(r,s)^{l-1}}{l}
 \frac{\min(r^2,s^2)}{1-e^{-r^2}}\,d\sigma(s).               \tag{9}
$$
$P_1$ is a probability kernel: integration of $\min(r^2,s^2)$
under $\sigma$ gives $1-e^{-r^2}$. It is reversible for the
probability $d\pi(r)=2(1-e^{-r^2})\,d\sigma(r)$ by symmetry.
The following bounds are uniform for $r>0$:
$$
 \min(1,s^2)\,d\sigma(s)\le P_1(r,ds)
 \le 2(1+s^2)\,d\sigma(s),\qquad 0\le P_l\le P_1/l.         \tag{10}
$$
For the first two bounds compare $1-e^{-r^2}$ with
$\min(1,r^2)$ from above and with half that value from below.

## 5. A controlled inverse, including the first angular modes

Two integrations by parts in the angular variable give
$$
 |g_m(r)|\le C_k l^{-2}(1+r)^{k+3}.                       \tag{11}
$$
Indeed $|\partial_\theta^2 h|\le C_k r(1+r)^{k+1}$ by the chain
rule and $\Omega^{-1}\le 1+r^2$ by $e^{r^2}\ge1+r^2$.
Thus $P_l g_m$ is bounded by $C_k l^{-3}$ using (10).
For $l\ge2$, $P_l$ contracts bounded functions by at least a
factor of two. Hence
$$
 v_m=g_m+\sum_{j=0}^{\infty} P_l^j(P_l g_m)                 \tag{12}
$$
solves (9) with a uniformly convergent bounded correction.

For $l=1$ constants are fixed. But
$\int g_m\,d\pi=2\int r h_m(r)\,d\sigma(r)=0$ by (4) for
both signs. The bounded function $P_1 g_m$ also has zero
$\pi$ mean. By (10) all probability rows contain the same
submeasure of mass $\eta=\int\min(1,s^2)\,d\sigma=1-e^{-1}$.
Consequently $P_1$ reduces the diameter of the range of any
bounded complex function by a factor at most $1-\eta$:
subtract the common measure and compare two probability averages
of the function. The sup norm of a zero-mean function is at most
its range diameter. Applying this argument to successive
iterates proves uniform convergence of the correction in (12)
for $l=1$ as well. Thus in all cases
$$
 |v_m(r)|\le C_k l^{-2}(1+r)^{k+3}.
$$

**Regularity without differentiating a mode series.** The individual
coefficients are continuous on $r>0$ by (10), dominated convergence
and (12). The series with coefficients $r v_m(r)$ and zero average
converges locally uniformly, with bound $C_k r(1+r)^{k+3}$.
It therefore gives a continuous $U$ vanishing at zero. Fourier
uniqueness and (8) imply
$$
 U=\Omega^{-1}(h-2\mathcal V U)                            \tag{13}
$$
everywhere: the means vanish by angular symmetry and continuity
handles the origin. All integrations against the logarithm are
legitimate by local integrability and Gaussian decay.

The potential of $U\gamma$ is $C^1$ with polynomial bounds. Indeed
the kernel and its first derivatives are locally integrable,
with derivative size $1/|x|$; on the unit disk in the difference
variable use the sup bound on $U\gamma$, and outside use Gaussian
moments. Local continuity of these convolutions follows by truncating
the near singularity and the tail. These are the distributional
first derivatives and hence classical ones. The function
$\Omega^{-1}$ is smooth at zero and has polynomial bounds through
two derivatives by its formula. Equation (13) now gives the same
$C^1$ bounds for $U$. To differentiate the potential a second time,
move one derivative onto $U\gamma$: this derivative is again
bounded by a polynomial times the Gaussian. Convolving it with
a first derivative of the logarithm gives continuous second
derivatives with polynomial bounds by the same estimates. Now (13)
gives $C^2$ and polynomial bounds for $U$, all constants depending
only on $k$.

Take the angular primitive
$$
 \psi(x)=\frac1{2\pi}\int_0^{2\pi}(\alpha-\pi)
                         U(e^{i\alpha}x)\,d\alpha .
$$
It satisfies (6), has zero circular mean, and by integration by
parts $\partial_\theta\psi=U$. Substitution in (7) proves the lemma.

## 6. Pair cancellation and the time estimate

Write
$$
 B_0(x,y)=B_\psi(x,y)-h(x)-h(y).
$$
Since $\gamma h=0$, the lemma shows that the average over either
argument with the other fixed vanishes. Moreover, by (6) and the
mean value bound on the gradient difference,
$$
 |B_\psi(x,y)|\le C_k(1+|x|+|y|)^{b_k}
$$
off the diagonal: the factor $|x-y|^{-1}$ has canceled.
In particular all fixed Gaussian moments of $B_0$ are bounded
uniformly for the normalized class of $f$. No lower bound on
the minimum distance is required.

At every fixed time,
$$
 \left\|\frac1{N(N-1)}\sum_{i<j}B_0(Y_i,Y_j)\right\|_q
 \le C_{k,q}/N.                                            \tag{14}
$$
To check this take an even moment $2p\ge q$. Expand the product
of $p$ copies of the sum and $p$ conjugates. Each surviving term
uses at most $2p$ different indices: an index appearing only once
among the $4p$ slots gives zero after conditional integration, by
independence at that time. There are at most $C_p N^{2p}$ such
terms, bounded individually by Hölder. Dividing by
$[N(N-1)]^{2p}$ gives (14).

Applying (3) to the sum of $\psi$ gives the exact identity
$$
 \overline h =
 \frac{2\pi}{S^2 N(N-1)}
 \frac{d}{dt}\sum_i\psi(Y_i)
 -\frac1{N(N-1)}\sum_{i<j} B_0(Y_i,Y_j).                   \tag{15}
$$
Indeed the first term equals the sum of $B_\psi$ over **unordered**
pairs divided by $N(N-1)$; each $h(Y_i)$ occurs $N-1$ times.
The sum of $\psi$ at either deterministic endpoint has $L^q$ norm
at most $C_{k,q}\sqrt N$ by its zero Gaussian mean and Section 2.
Thus on $E$, after averaging (15) over $[0,T]$, the derivative
contributes at most $C_{k,q}N^{-3/2}/T$ in $L^q$. The other term
costs at most $C_{k,q}/N$ by the triangle inequality for integrals
and (14). Combining with (5), also integrated in time, proves
(1) on $E$. On $E^c$ the desired average of $F(W_i)$ is bounded
deterministically by $2(1+\sqrt N)^k$. Multiplying by
$\Pr(E^c)^{1/q}$ absorbs this term into $C_{k,q}/N$.
Since the full average depends only on $W$, the lift gives precisely
the required norm. Restore $A_k(f)$ by scaling. For $T=\infty$
use the almost sure limit and Fatou at each fixed $N$.

## 7. Consequences and checks

Taking $f(z)=z^a\bar z^b$ with $a\ne b$ gives the moment claim,
since the rotational average vanishes. To see (2), let
$\lambda=\mu_T-\mathcal R\mu_T$ and use
$$
 \|\lambda\|_{H^{-s}}^2=\frac1{(2\pi)^2}
 \int_{\mathbb R^2}(1+|\xi|^2)^{-s}
       |\widehat\lambda(\xi)|^2\,d\xi .
$$
With $f_\xi(x)=e^{-i\xi\cdot x}$ we have
$A_0(f_\xi)\le C(1+|\xi|^2)$. For $q\ge2$, Minkowski in
$L^{q/2}$ and (1) bound the integral in that norm by a constant
times the squared rate times $\int(1+|\xi|^2)^{2-s}\,d\xi$,
finite for $s>3$ in dimension two. Smaller $q$ follow from
$q=2$. At infinity use Markov's inequality at threshold
$N^{-1+\epsilon}$ with $q>1/\epsilon$ and sum over $N$.
Borel–Cantelli gives the stated almost sure bound, with a countable
choice of $\epsilon$ tending to zero if needed. This conclusion
does not require independence across $N$.

**Direct checks of (7)–(8).** Take $m\ge1$, $j\ge0$ and
$\psi(z)=z^{m+j}\bar z^j/(im)$, so $U_m(r)=r^{m+2j}$.
For $m=1,j=0$ the pair gradient difference vanishes. For $m=2,j=0$,
$B_\psi(x,y)=(x-y)/(\bar x-\bar y)$ and at $x=r>0$
the mean over the angle of $y$ is $(1-|y|^2/r^2)_+$.
Averaging over the Gaussian radius gives $1-\Omega(r)$, also
obtained from (8). This is the pair phase in [1].

More generally set $a=m+j$. Direct differentiation gives
$$
 B_\psi(x,y)=\frac1m
 \left(a\frac{x^{a-1}\bar x^j-y^{a-1}\bar y^j}{\bar x-\bar y}
 -j\frac{x^a\bar x^{j-1}-y^a\bar y^{j-1}}{x-y}\right),
$$
omitting the last term if $j=0$. At $x=r$, $|y|=s$, expanding the
two denominators in the smaller radius ratio gives the constant
angular coefficient
$$
 \begin{cases}
 r^{m+2j-2}-(a/m)s^{2(a-1)}r^{-m}, &s<r,\\
 -(j/m)r^m s^{2j-2}, &s>r .
 \end{cases}
$$
The accompanying check.py compares this direct route (matching
the frequencies of the two fractions) to (8) for $1\le m\le12$,
$0\le j\le8$. The integrals reduce to factorials and exponential
polynomials by integrating powers against $e^{-t}dt$ on either
side of $r^2$. All 108 comparisons are exact; changing the sign
of the nonlocal term fails all of them. The script also checks
36 Cartesian angular quadratures including radius ratios 0.99
and 1.01, and the first-order effect of centering for 78 monomials.
These are supplemental finite tests. The theorem uses neither
trajectory simulation nor an assumption of shape ergodicity.

## Sources

1. X. Zhang and Z. Cui, Physics Commons [PC-90265, proposal #2580](https://github.com/OpenRSI-Foundation/physics-commons/issues/2580), [fixed materials](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/ab2389311c710eef382716a386c67290ce818707/vortices). See statement.md, range.md, clock.md, quadrupole.md and four.md.
2. E. Caglioti and M. Cecchini, [Stroboscopic Ergodic Averages and Radial Symmetry in the Vortex Model](https://arxiv.org/pdf/2607.00721v2), Eq. (1.3) with total circulation N, Conjecture 1.1 and Section 4.
3. T. Gallay, [Enhanced dissipation and axisymmetrization of two-dimensional viscous vortices](https://arxiv.org/pdf/1707.05525v1), Eqs. (2.7), (2.13)–(2.15) and the discussion of the first modes, for the Gaussian kernel comparison.
