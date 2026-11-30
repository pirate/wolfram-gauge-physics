# Angular mixing reduces memory, but cannot erase all fiber information

The stationary fiber-memory result leads to two complementary conclusions:
increasing the original angular rate cannot increase Laplace-weighted
count memory, yet even infinite angular speed does not give the
charge-only dynamics on the finite meshes considered here.

Both statements concern the existing reversible rules and the exact
stationary connection ensemble. They do not introduce a relaxation law,
force, or new transition. The second statement is a finite-volume
obstruction, not a uniform lower bound in a joint continuum limit.

## A monotone angular response

Write the generator as $G_\alpha=G_0+\alpha L_{\rm ang}$, with
$A=-G_0\succeq0$ and $B=-L_{\rm ang}\succeq0$ in $L^2(\pi)$.
All rates are measured against the original non-angular clock.
The uniform stationary measure $\pi$ is the same for every $\alpha$.
For $f=K-\mathbb E_\pi K$ and $s>0$, define

$$R_s(\alpha)=\int_0^\infty e^{-st}
\langle f,e^{tG_\alpha}f\rangle_\pi\,dt
=\langle f,(s+A+\alpha B)^{-1}f\rangle_\pi.$$

If $u_\alpha=(s+A+\alpha B)^{-1}f$, differentiation gives

$$\boxed{R_s'(\alpha)=-\langle u_\alpha,Bu_\alpha\rangle_\pi\le0.}$$

More strongly, put $v=(s+A)^{-1/2}f$ and
$D=(s+A)^{-1/2}B(s+A)^{-1/2}$. Spectral decomposition yields

$$R_s(\alpha)=\langle v,(I+\alpha D)^{-1}v\rangle
=\sum_j\frac{w_j}{1+\alpha\beta_j},\qquad w_j,\beta_j\ge0.$$

Hence the response is decreasing, convex, and completely monotone in
$\alpha$. This is a standard reversible-operator comparison, not a new
general theorem; the underlying Dirichlet-form framework is described
by [Aldous and Fill](https://www.stat.berkeley.edu/~aldous/RWG/Book_Ralph/Ch3.S6.html).
Here it applies directly to the graph-derived angular moves.

It does not assert that every time-lag correlation, every trajectory's
reaction count, or a seeded transient is monotone. In particular, it
does not contradict the earlier local angular activation witnesses.

## Where angular dependence first enters the correlation

Angular moves preserve the entire charge field, so $Bf=0$. Put
$g=G_0f=G_\alpha f$. For stationary autocovariance $C_\alpha(t)$,
the value, slope, and curvature at zero are independent of $\alpha$:

$$C_\alpha(0)=\|f\|^2,\qquad
C_\alpha'(0)=\langle f,G_0f\rangle,\qquad
C_\alpha''(0)=\|g\|^2.$$

The third derivative is

$$\boxed{C_\alpha'''(0)
=\langle g,G_0g\rangle-\alpha\langle g,Bg\rangle.}$$

Thus the leading angular difference, when its coefficient is nonzero,
is $-(\alpha_2-\alpha_1)\langle g,Bg\rangle t^3/6$.
This finite-volume expansion is not uniform in large angular rate or
volume and must not be extrapolated to long times.

## Infinite angular speed retains a larger state space than charge

Let $P_B$ be the orthogonal projection onto $\ker B$. At fixed finite
volume, the resolvents converge to

$$R_s(\infty)=\left\langle f,
\big(s+P_BAP_B\big)^{-1}_{\ker B}f\right\rangle.$$

One proof uses the variational characterization

$$R_s(\alpha)=\sup_u\left\{2\langle f,u\rangle
-s\|u\|^2-\langle u,Au\rangle-\alpha\langle u,Bu\rangle\right\}.$$

The positive $s$ term bounds maximizers. In finite dimension, any
large-$\alpha$ limit maximizer must have zero $B$ energy, and optimization
there gives the displayed formula. No irreducibility assumption is needed.

Every charge-field observable is in $\ker B$, but the inclusion is
strict. At $K=0$ all faces are reflections and every angular update is
idle. Arbitrary functions supported on those states are also in $\ker B$,
including functions that distinguish their hidden reaction availability.
They are angular-invariant, **not** conserved by the full dynamics:
Hurwitz moves and reactions can change them.

## A strictly positive memory gap that survives all angular rates

At $K=0$, let $\lambda(x)$ be the actual forward reaction rate and
$\bar\lambda_0=\mathbb E_\pi[\lambda\mid K=0]$. Define

$$h(x)=\mathbf1_{K=0}\big(\lambda(x)-\bar\lambda_0\big),\qquad
V_0=\|h\|_\pi^2.$$

Then $Bh=0$ and $P_qh=0$, where $P_q$ conditions on the complete charge
field. There is a simple sufficient condition for $V_0>0$:
$p>3F/2$, satisfied by all the few-defect cases here.

Before full-image filtering, a particular adjacent reflection pair is
flat with probability $1/p$. There are $3F/2$ dual edges. A union bound
therefore gives positive probability of no flat pair when $p>3F/2$.
Such a state has $\lambda=0$ and already has full image, since a common
$C_2$ image would make every such pair flat. On the other hand,

$$\bar\lambda_0
=72F\frac{p-1}{p^2}\frac{p^F}{p^F-1}>0.$$

Thus $\lambda$ is not constant in the $K=0$ conditional ensemble and
$V_0>0$. The local $1/p$ marginal follows from the same reflection-face
surface completion count used in the stationary sampler; independence
between edges is not needed for the union bound.

Now let $u_q=(s-P_qG_0P_q)^{-1}f$ be the charge-only resolvent solution,
lifted to raw states. Let $u_0$ be its value on the all-reflection charge
field. Symmetry of the triangular torus makes the uniform six-layout
birth average of $u_q$ the same for every rooted fan. Denote that average
minus $u_0$ by $c_s$. The equation at $K=0$ gives

$$c_s=\frac{s u_0+\mathbb E_\pi K}{\bar\lambda_0}>0.$$

For strict positivity, represent $u_0$ as the discounted expected
centered count under the charge-only chain started at zero defects.
The count is nonnegative and a birth has positive probability, so
$u_0>-(\mathbb E_\pi K)/s$.

On every all-reflection raw state, $G_0u_q=c_s\lambda(x)$, hence
$\langle h,Au_q\rangle=-c_sV_0$. Both $u_q$ and $h$ have zero angular
energy. Inserting $u_q+\varepsilon h$ into the variational formula and
optimizing $\varepsilon$ gives

$$\boxed{R_s(\alpha)-R_s^{(q)}
\ge\frac{c_s^2V_0^2}{\langle h,(s+A)h\rangle}>0,
\qquad 0\le\alpha\le\infty.}$$

This proves that no amount of angular speeding alone makes the
charge-only projection exact for the stationary count resolvent.
The bound depends on $F,p,s$; it does not establish a positive residual
fraction in a growing-volume limit.

Using the independent stationary draws from the previous calculation,
the angular-invariant residual $V_0$ is estimated as:

| $F,p$ | $V_0$ | Independent draws with $K=0$ |
| --- | ---: | ---: |
| $32,257$ | $44.60\pm3.97$ | 899 |
| $128,4099$ | $8.64\pm1.44$ | 775 |
| $512,65537$ | $1.95\pm0.73$ | 723 |

Each estimate uses all 8,192 draws, counting zero contribution when
$K>0$, so it includes the stationary probability of the all-reflection
sector. These are sampled values, not the numerical resolvent lower
bound above, whose denominator and $c_s$ have not been evaluated.

## Finite-rate intervention: an unresolved numerical effect

The new original-rule runs use 128 stationary trajectories for each
combination of $F=32,128$ and $\alpha=0,1,8,64$, with $p=257,4099$.
They share initial draws across angular rates and use independent
evolution clocks. Each lasts $T=F/4$, with 1,025 uniform checkpoints.
The observable is $R_s$ with $s=32/F$.

Covariances use the exact stationary mean and average over all available
time origins within each trajectory. The reported errors are one
standard error across independent trajectories; differences use paired
initializations. Estimated discounted integrals are:

| $F$ | $\alpha=0$ | $\alpha=1$ | $\alpha=8$ | $\alpha=64$ |
| ---: | ---: | ---: | ---: | ---: |
| 32 | $0.2884\pm0.0185$ | $0.3008\pm0.0194$ | $0.3102\pm0.0204$ | $0.2560\pm0.0159$ |
| 128 | $1.5328\pm0.1027$ | $1.5210\pm0.1092$ | $1.8320\pm0.1180$ | $1.5590\pm0.0968$ |

The $64-0$ differences are $-0.0324\pm0.0231$ and
$0.0262\pm0.1377$. A consistent reduction is not resolved in this
sample. The upward $\alpha=8$ fluctuation at $F=128$ is
$0.2992\pm0.1518$ relative to zero; it is retained, not interpreted as
a reversal of the exact monotonicity theorem. These data do not justify
a fitted angular-response curve.

Truncation and quadrature are separately controlled. Reversibility gives
$0\le C(t)\le v=\operatorname{Var}_\pi K$, so the omitted tail is at
most $ve^{-sT}/s$. For grid spacing $\Delta$, the trapezoid excess is
at most $\Delta^2(a+sv)/12$, where
$a=\mathbb E_\pi\lambda_+$. To derive this, decompose
$e^{-st}C(t)$ into positive exponentials and use the trapezoid error
bound $\Delta^2\beta/12$ for $e^{-\beta t}$ on the half-line.
The finite-interval excess is no larger. The two respective bounds are
$0.0002741,0.00003784$ at $F=32$, and $0.0012892,0.00018852$ at
$F=128$, both smaller than the sampling errors.

## Consequence for the search

Angular evolution is not a route to arbitrarily increasing stationary
count memory, nor does infinitely fast angular mixing erase the relevant
fiber state. The all-reflection phase retains a reaction-availability
variable that a charge-only description omits. A reduced theory must
retain this information or derive its memory term.

This is a structural constraint on the model, not a localized-particle
construction. The observed stationary charge field remains exchangeable;
no binding force or stable molecule has been obtained.

The [source-intermittency calculation](fiber-source-intermittency.md)
now derives the rare flat-pair rate distribution, the scale of the
angular-invariant residual, and the nonexponential first-reaction waiting
law of these all-reflection states.

Apparatus and observations:
[angular-rate intervention](../tools/fiber_angular_memory.py),
[32-face runs](../data/fiber-angular-memory-F32.json),
[128-face runs](../data/fiber-angular-memory-F128.json),
[underlying stationary drift draws](../data/fiber-stationary-drift.json).
