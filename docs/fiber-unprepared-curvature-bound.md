# An all-time obstruction to small-curvature accumulation from unprepared starts

The [unit-emission circuits](fiber-unit-curvature-source.md) are legal
and their prepared-ensemble coefficients are positive. They do **not**
imply that an unprepared connection ensemble will accumulate small
rotations. There is an exact bound, valid before or after equilibration,
that excludes such accumulation in the current few-defect limit.

At $F=512,p=65537$, starting uniformly from the full-image all-reflection
sector, the probability of any one-edge rotation at any specified time
is at most $0.0005837923$, or $0.05838\%$. This holds for every angular
rate, even rates increasing without bound along a sequence of finite
models. It is an upper bound, not a measured frequency or a claim that
no trajectory ever visits a unit rotation.

The result uses the actual raw-link state space and original rules. It
does not replace them with a charge-only chain. It is an application of
elementary Markov positivity to the already derived connection counts,
not a new general theorem about Markov processes or a no-go theorem for
all Wolfram models, continuum limits, or physical curvature observables.

## Initial measure and an elementary domination principle

Use the supplied triangular torus, odd prime fiber size $p$, total
charge $Q=F$, full loop image, and reflection faces present. Write
$\pi$ for the uniform raw-connection measure on this invariant sector.
Its exact [population weights](fiber-finite-organization.md) are

$$w_0=p^F-1,\qquad
w_k=\frac{F!}{k!^2(F-2k)!}p^{F-2k}(p-1)^k,
\quad 1\le k<F/2.$$

Set $W=\sum_kw_k$ and $\pi_0=w_0/W$. The unprepared starting measure is

$$\mu_0=\pi(\,\cdot\mid K=0),\qquad \mu_0\le\pi/\pi_0.$$

Every original generator $G_\alpha$ preserves $\pi$. Its transition
kernel $P_t$ is positive, so multiplying the measure inequality gives

$$\boxed{\mu_t=\mu_0P_t\le\frac{\pi P_t}{\pi_0}
=\frac{\pi}{\pi_0}\quad\text{for every }t\ge0.}$$

For every nonnegative observable $f$,

$$\boxed{\mathbb E_{\mu_t}f\le\frac{\mathbb E_\pi f}{\pi_0}.}$$

No irreducibility, mixing time, or charge-field Markov property is
assumed. Reversibility is not needed for this inequality; stationarity
and positivity suffice. The same argument holds for a prescribed
time-dependent angular schedule whose generators all preserve $\pi$.
It does not authorize state-dependent feedback that changes that measure.

The observation time is specified independently of the observed state.
Conditioning on a detected small rotation or aligning trajectories at a
selected reaction changes the ensemble and is not covered by this same
initial-density bound.

## The complete conditional stationary mark law

Let $q$ be the complete face-category field and $K=N_E=N_Z$. Under
$\pi$, conditional on $q$, the $K$ rotation **distance classes** are
independent uniform draws from

$$\{1,\ldots,m\},\qquad m=(p-1)/2.$$

This follows directly from the [exact connection sampler](fiber-stationary-memory.md):
choose the rotation holonomies independently, and solve the surface
relation using one reflection face. Its completion count does not depend
on the chosen rotation labels. Restoring vertex frames changes an
oriented rotation by at most a sign under conjugation, leaving its
distance class unchanged. At $K=0$ there are no marks to condition on.

For $1\le d\le m$, define the small window $1\le d(z)\le d$ and let
$U_d$ count rotation faces in it. With $b_d=2d/(p-1)$,

$$U_d\mid q\sim\operatorname{Binomial}(K,b_d),$$

$$\mathbb E_\pi U_d=b_d\mathbb E_\pi K,\qquad
\pi(U_d\ge1)=\sum_k\frac{w_k}{W}\big[1-(1-b_d)^k\big].$$

This is stronger than uniform marks after averaging positions: there is
no stationary mark preference even after every defect position is fixed.
It describes this stationary mixture, not necessarily each individual
irreducible component.

Combining it with domination yields exact all-time bounds

$$\boxed{\mathbb E_{\mu_t}U_d\le
\frac{2d}{p-1}\frac{\sum_k k w_k}{w_0}=:B_U,}$$

$$\boxed{\Pr_{\mu_t}(U_d\ge1)\le
\min\left(1,\frac{\sum_k w_k[1-(1-b_d)^k]}{w_0}\right).}$$

The expected time-averaged count obeys the same $B_U$ bound for every
averaging duration. These are ensemble statements, not pathwise bans on
rare high-occupancy excursions.

## Unit births and angular visits must be counted separately

Let $\lambda_{+,d}$ count original forward channels whose newborn
rotation lies in the window. At stationarity, reverse reactions remove
uniformly marked rotations and pair with forward reactions at equal
rates. Therefore marked flux balance gives

$$\mathbb E_\pi\lambda_{+,d}
=b_d a,\qquad a=\mathbb E_\pi\lambda_+.$$

Using the established finite-population rates,

$$a=\frac1W\sum_k w_k\bar\lambda_+(k),\qquad
\bar\lambda_+(k)=72F\frac{p-1}{p^2}
\frac{(F-2k)_3}{(F)_3},$$

with the factor $p^F/(p^F-1)$ at $k=0$. Here $(x)_3=x(x-1)(x-2)$.
Consequently, for accumulated window births $N_{+,d}$,

$$\boxed{\mathbb E_{\mu_0}N_{+,d}(T)\le T B_B,
\qquad B_B=\frac{b_d a}{\pi_0}.}$$

This includes every subsequent birth and annihilation; it does not stop
the process after its first pair. It is independent of angular rate.
For the first window-birth time $\tau_B$,
$\Pr(\tau_B\le T)\le\min(1,T B_B)$ and thus
$\mathbb E\tau_B\ge1/(2B_B)$, allowing an infinite hitting time.

A rotation can also enter the window by angular motion without a birth.
For a proper window $d<m$, each $R/Z$ dual edge has stationary incoming
window flux $4\alpha/(p-1)$. There are two boundary labels, each with
one inward angular direction and two rooted realizations. The expected
number of $R/Z$ edges is $3\mathbb E_\pi[K(F-2K)]/(F-1)$. Hence

$$B_A=\frac{12\alpha}{(p-1)(F-1)\pi_0}
\mathbb E_\pi[K(F-2K)]$$

bounds the unprepared mean angular-entry rate. At $d=m$ this rate is zero.
Since initially $U_d=0$ and elastic/identity moves preserve rotation
classes, the probability of any window visit by $T$ is bounded by

$$\Pr\left(\sup_{s\le T}U_d(X_s)\ge1\right)
\le\min\big(1,T(B_B+B_A)\big).$$

Unlike the occupancy and birth bounds, this visit bound grows with
$\alpha$. Rapid angular motion can produce many brief visits without
producing a larger mean occupancy. No residence-time closure is used.

## Few-defect scaling: the obstruction is uniform in time and angular speed

Take $F,p\to\infty$ with $F^2/p\to\zeta\in(0,\infty)$. The existing
population calculation gives

$$\pi_0^{-1}\to I_0(2\sqrt\zeta),\qquad
\frac{\sum_k k w_k}{w_0}\to
M_\zeta:=\sqrt\zeta I_1(2\sqrt\zeta).$$

For a fixed window $d$,

$$B_U\sim\frac{2d\zeta M_\zeta}{F^2},\qquad
B_B\sim\frac{144d\zeta^2 I_0(2\sqrt\zeta)}{F^3},\qquad
B_A\sim\frac{12\alpha\zeta M_\zeta}{F^2}.$$

In particular,

$$\boxed{\sup_{t\ge0,\ \alpha\ge0}
\Pr_{\mu_t}(U_d\ge1)=O(F^{-2}).}$$

The bound also excludes concentration into any window $d=o(p)$:
its probability is $O(d/p)$ and tends to zero. This allows arbitrary
deterministic observation times $t=t(F)$ and arbitrary finite angular
rates $\alpha=\alpha(F)$ in each finite model. It rules out a persistent
finite population of vanishing-angle marks in this ensemble and scaling.
It does not rule out every proposed physical continuum interpretation.

On a horizon $T=cF$, the expected number of fixed-window births is
$O(F^{-2})$; for fixed $\alpha$, the probability of any angular or birth
visit is at most $O(F^{-1})$. These are asymptotic statements with
potentially loose finite-size constants.

Exact finite-sum bounds for a one-edge window are:

| $F,p$ | Probability of any unit at a specified time, at most | Expected unit births by time $F$, at most |
| --- | ---: | ---: |
| $32,257$ | $0.110739$ | $15.4348$ |
| $128,4099$ | $0.00877979$ | $1.39498$ |
| $512,65537$ | $0.000583792$ | $0.0961656$ |
| $2048,1048583$ | $0.0000370417$ | $0.00615801$ |

The time-$F$ visit bound at $\alpha=1$ is still vacuous for the first
three sizes; at $F=2048$ it is $0.460521$. This is retained explicitly:
the much smaller fixed-time occupancy bound must not be misreported as
the probability of ever seeing a unit.

## Why the positive prepared cubic coefficient cancels in the unprepared average

There is also an exact short-time cancellation, at every finite $F,p$.
Write $h_0=\mathbf1_{K=0}/\pi_0$ for the starting density relative to
$\pi$, and $\kappa(q)=4N_{ERZ}(q)$ for the inverse-reaction rate. Then

$$G_0h_0=\frac1{\pi_0}
\left[\kappa(q)\mathbf1_{K=1}
-\lambda_+\mathbf1_{K=0}\right].$$

Angular moves leave $q$ unchanged and are idle throughout $K=0$.
Therefore $Ah_0=AG_0h_0=0$. Using self-adjointness of the original
$G_0$ and $A$, for every observable $f$,

$$\mu_0 A f=0,\qquad
\mu_0G_0 A f=\langle AG_0h_0,f\rangle_\pi=0.$$

Apply this to the finite-field marked reaction intensity
$f=\lambda_{+,d}$. In the integrated count expansion, all angular
dependence through cubic order vanishes:

$$\boxed{\mathbb E_{\mu_0}N_{+,d}(t;\alpha)
-\mathbb E_{\mu_0}N_{+,d}(t;0)=O(t^4).}$$

This expansion is at fixed finite model and finite $\alpha$; its
remainder is not asserted uniform as $\alpha\to\infty$. The all-time
domination bound does not have that restriction.

Thus the positive prepared rank-three cubic contribution cannot simply
be multiplied by a motif frequency and called a net unprepared source.
The remaining configurations cancel it exactly at that order. Higher
transient responses are not proved zero by this argument.

## What a successful extension would have to change

More generally, if a starting density satisfies $\mu_0\le M\pi$, the
same ceiling persists. A nonvanishing chance of a shrinking-window
rotation in the few-defect limit requires at least $M=\Omega(p/d)$.
The unprepared all-$R$ start has bounded $M\to I_0(2\sqrt\zeta)$.
Conditioning on several exact correlations can supply a much larger
density ratio; this explains why the prepared circuits are compatible
with the obstruction, without proving their natural production.

Faster kernels, extra symmetric local moves, or a larger angular rate
cannot evade this bound if they preserve the same sector and reference
measure. To obtain concentration in this particular limit would require
a physically derived change in state counting, accessible sector,
invariant measure, or initial ensemble—not an inserted attractive force.
Other density scalings and other observables remain open.

The [calculation](../tools/fiber_unprepared_curvature_bound.py) evaluates
the exact finite sums with integer weights and rational arithmetic;
[saved numerical values](../data/fiber-unprepared-curvature-bound.json)
are decimal displays, not Monte Carlo estimates. No simulator rule or
initial-ensemble sampler was modified.
