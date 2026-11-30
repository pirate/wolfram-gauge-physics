# Intermittent reaction availability and the first-source waiting law

In the all-reflection phase, a small mean reaction rate does not mean
a weak reaction everywhere. It is mostly zero availability, punctuated
by locally reactive connections with rates of order one. The distinction
changes the first-reaction waiting time by a factor of roughly four to
five in the measured few-defect regime.

The results below concern the original finite raw-link process stopped
at its first reaction. No reaction is disabled, no replenishment is
inserted, and no Poisson source process is imposed. The initial measure
is the exact stationary connection reference conditioned on $K=0$,
not the state immediately following an annihilation.

## Exact local expression for the source rate

On the honeycomb dual, call an edge flat when its two commonly based
reflection holonomies agree. Let $N$ be the number of flat edges,
$k_f\in\{0,1,2,3\}$ their degree at face $f$, and
$W=\sum_f\binom{k_f}{2}$ the number of flat two-edge wedges.
Each rooted fan reacts precisely when one of its two adjacent pairs
is flat and the other is not. Summing its twelve channels gives

$$\lambda=12\sum_f k_f(3-k_f)
=\boxed{48N-24W}.$$

Thus a single isolated flat pair supplies total forward rate 48 in the
original clock units. Multiple flat pairs sharing a face do not simply
add: the wedge term removes the double-flat, nonreactive fans.
The number 48 is channel multiplicity, not an energy quantum.

## A spatial rare-event law derived from raw links

First consider all-reflection connections without full-image filtering.
Fix any compatible raw sign field. Face reflection status constrains
these signs, not the $p$-valued shifts; all raw shifts are independent
uniform elements of $\mathbb F_p$.

The flatness guard for a dual edge is a nonzero linear form on the four
raw edges bounding its two-face quadrilateral. Its coefficients are
$\pm1$. Different dual edges have different four-edge supports on the
tori with side at least four, so any two forms are nonproportional.
Consequently their zero indicators satisfy

$$\Pr(I_e=1)=1/p,\qquad
\Pr(I_e=I_{e'}=1)=1/p^2\quad(e\ne e').$$

Disjoint raw supports are independent conditional on the sign field.
Each raw edge occurs in four quadrilateral boundaries, so the dependency
graph has maximum degree at most twelve. All of these bounds are uniform
in the compatible signs and hence remain valid for the sign mixture.

Writing $m=3F/2$ and $\mu=m/p$, we obtain exactly, before filtering,

$$\mathbb E N=m/p,\qquad
\operatorname{Var}N=(m/p)(1-1/p),\qquad
\mathbb E W=3F/p^2.$$

The local-dependence Poisson bound of
[Arratia, Goldstein and Gordon](https://dornsife.usc.edu/larry-goldstein/wp-content/uploads/sites/221/2023/06/AGG.pdf)
then gives, using a conservative constant and the convention
$d_{\rm TV}=\sup_A|P(A)-Q(A)|$,

$$d_{\rm TV}\big(\mathcal L(N),\operatorname{Pois}(\mu)\big)
\le 2\min(1,\mu^{-1})\frac{25m}{p^2}.$$

Here the neighborhood terms obey $b_1\le13m/p^2$,
$b_2\le12m/p^2$, and $b_3=0$, conditional on each sign field.
Applying the uniform bound before averaging signs avoids assuming
unconditional independence of whole neighborhoods.

The removed proper-image connections have probability $p^{-F}$ under
the all-reflection measure. Since $\lambda=48N$ whenever $W=0$,

$$\boxed{d_{\rm TV}\big(\mathcal L_{\rm full}(\lambda),
\mathcal L(48Z)\big)
\le p^{-F}+\frac{3F}{p^2}
+2\min(1,\mu^{-1})\frac{25m}{p^2},
\quad Z\sim\operatorname{Pois}(\mu).}$$

Thus if $p\to\infty$ and $F/p\to\eta<\infty$, the instantaneous
source rate converges in law to $48\operatorname{Pois}(3\eta/2)$.
This is a law of availability at one time, **not** a Poisson law for
reaction times. The flatness conditions evolve and retain memory.

In the few-defect scaling $p\sim F^2/\zeta$, most all-reflection states
have no immediate reaction available; isolated active pairs occur with
probability approximately $3\zeta/(2F)$. The exact mean rate is

$$\bar\lambda_0
=\frac{72F(p-1)}{p^2(1-p^{-F})}.$$

## Variance and the surviving angular-invariant variable

Flat-wedge indicators also have a bounded-degree dependency graph.
Each has probability $p^{-2}$, and an overlapping pair has joint
probability at most $p^{-2}$. Therefore
$\operatorname{Var}W=O(F/p^2)$, uniformly in the compatible signs;
its conditional mean is sign-independent. Cauchy–Schwarz bounds
$\operatorname{Cov}(N,W)=O(F/p^{3/2})$. Using the exact rate identity,

$$\boxed{\operatorname{Var}(\lambda\mid K=0)
\sim3456F/p.}$$

The full-image correction is negligible in this asymptotic, since the
removed configurations have $\lambda=0$ and probability $p^{-F}$.
In particular, the all-reflection contribution to the angular-invariant
drift residual from the [previous analysis](fiber-angular-memory.md),

$$V_0=\pi(K=0)\operatorname{Var}(\lambda\mid K=0),$$

has a determined scale in the few-defect limit:

$$\boxed{FV_0\longrightarrow
\frac{3456\zeta}{I_0(2\sqrt\zeta)}.}$$

This is a drift-variance scaling, not a proved nonzero limiting fraction
of the long-time memory kernel or a localized object.

## The original first-reaction process is a killed elastic process

Before the first reaction, every face remains a reflection. Identity
exchange and angular moves are idle; only the original Hurwitz moves
change the raw state. Let $H$ be their reversible generator under the
conditional all-reflection measure $\pi_0$, and put

$$\mathcal K=-H+\operatorname{diag}\lambda.$$

Stopping at the first original reaction gives survival

$$S(t)=\langle\mathbf1,e^{-t\mathcal K}\mathbf1\rangle_{\pi_0}.$$

The spectral measure is nonnegative, so $S$ is a mixture of exponential
survivals. A zero spectral component, if present, would represent states
that never react; its absence is not assumed here. For the hazard
$h(t)=-\partial_t\log S(t)$,

$$\boxed{h'(t)=-\operatorname{Var}_{\text{survival-tilted spectrum}}
(\text{killing eigenvalue})\le0,}$$

and, since $\mathcal K\mathbf1=\lambda$,

$$h(0)=\bar\lambda_0,\qquad
\boxed{h'(0)=-\operatorname{Var}_{\pi_0}\lambda.}$$

Jensen's inequality therefore gives
$S(t)\ge e^{-\bar\lambda_0t}$ and
$\mathbb E T\ge1/\bar\lambda_0$, allowing an infinite mean.
These inequalities are strict when the rate is nonconstant. If the
first two moments are finite, the exponential-mixture representation
also gives $\operatorname{Var}T/(\mathbb E T)^2\ge1$.

The variance asymptotic shows a microscopic initial change even as the
mean source rate vanishes:

$$-h'(0)/h(0)\longrightarrow48.$$

This is a statement about the initial hazard derivative, not a global
exponential hazard-decay fit or a proved waiting-time scaling limit.

## An exact frequency-dependent source rate

The average rate is not the only possible derived source descriptor.
Project onto constants in $L^2(\pi_0)$, with complementary projection
$Q$, and set $v=\lambda-\bar\lambda_0$. A Schur complement gives,
for $s>0$,

$$\widehat S(s)=\frac1{s+\bar\lambda_0-M(s)},\qquad
M(s)=\langle v,(s+Q\mathcal KQ)^{-1}v\rangle_{\pi_0}.$$

Thus the effective source rate
$r(s)=\widehat S(s)^{-1}-s=\bar\lambda_0-M(s)$ lies between zero
and $\bar\lambda_0$ and increases with $s$. Its high-frequency limit
is the instantaneous average; its zero-frequency limit is
$1/\mathbb E T$, interpreted as zero when the mean diverges.
This is an exact memory-dependent response of the stopped raw process,
not an inserted independent source law.

## Measured first-reaction waits

Each case uses 8,192 independently sampled full-image connections
conditioned on $K=0$. The original process is followed to its first
reaction or cutoff $F/4$. No trial reached the cutoff. The tabulated
mean is formally the restricted mean $\mathbb E\min(T,F/4)$ estimator;
no claim about unobserved arbitrarily long tails is required.

| $F,p$ | Initial mean rate, exact | Constant-rate mean wait | Observed restricted mean wait | Ratio to constant-rate mean |
| --- | ---: | ---: | ---: | ---: |
| $32,257$ | $8.93010$ | $0.111981$ | $0.47087\pm0.00588$ | $4.205\pm0.052$ |
| $128,4099$ | $2.24780$ | $0.444878$ | $2.02074\pm0.02320$ | $4.542\pm0.052$ |
| $512,65537$ | $0.562483$ | $1.777832$ | $8.24757\pm0.09225$ | $4.639\pm0.052$ |

The errors are one standard error across independent trials. The
increasing ratios suggest a renormalized slow source rate, but these
three sizes do not determine its limiting coefficient or prove a
Poisson arrival process after coarse graining.

The sampled initial rate variances are $433.28$, $101.88$, and $31.07$;
their leading predictions $3456F/p$ are approximately $430.32$, $107.92$,
and $27.00$. Rare nonzero samples make these variance estimates noisier
than the waiting-time means. The full data retain initial flat pairs,
wedges, rates, event times, and censoring indicators.

## Consequence for a bottom-up dynamical description

A local flat relation is an intermittent source of reactivity, with an
order-one rate when visible, rather than a weak homogeneous source.
Elastic evolution and survival conditioning then produce a slower,
memory-dependent first reaction. This supplies another necessary piece
of a faithful effective dynamics: charge, position, and a mean source
rate alone miss the waiting law.

These results do not yet classify how an inherited flat relation moves
through space, nor establish a persistent bound structure. No attractive
interaction or quantum amplitude has been added.

The follow-up [hidden-return calculation](fiber-source-capacity.md)
derives fixed-volume, large-prime lower bounds of $4$, $323/71$, and
$72930277681/15719845999$ on the waiting-time slowdown from the original
elastic words. These are variational bounds, not fitted source rates or
a proof of the limiting coefficient.

The [source-scale theorem](fiber-source-scale.md) shows that this waiting
law does not select small rotation amplitudes: the first newborn mark is
exactly uniform over nonzero prime-fiber shifts, independently of its
waiting time and birth location, under the same initial reference.

Apparatus and observations:
[original first-reaction evolution and geometric counts](../tools/fiber_source_waiting.py),
[source availability and waiting-time data](../data/fiber-source-waiting.json).
