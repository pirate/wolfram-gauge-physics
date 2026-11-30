# Finite-fiber departures: inherited returns versus additional equalities

The [released rank-four activators](fiber-released-activation.md) disperse
in the fixed-time fine-fiber model. That model excludes additional
equalities among its free coordinates, and integer arithmetic also
distinguishes relations that can coincide modulo a finite fiber size.
These two effects must be separated before interpreting finite-fiber
activity as replenishment.

We now have a branch-specific comparison of three descriptions: integer
affine constraints, finite-field affine constraints, and actual finite
raw links. It distinguishes inherited modular returns from additional
branch-relevant conditions. An explicit elastic word realizes the first;
released finite-fiber trajectories exhibit the second.

## What is—and is not—new information

For prime fiber size $p$, write the raw shifts as

$$a=Bz+c\pmod p,\qquad z\in\mathbb F_p^{m-r}.$$

This is an ensemble of raw connections with $r$ inherited relations.
The signs and affine forms determine every local group word. A guard
whose entire affine coefficient vector is zero modulo $p$ is implied
by this ensemble. A guard with a nonzero free coefficient that vanishes
at the sampled $z$ is an additional condition not implied by the plane.

Observing that condition narrows our description of the initial sample.
It is not physical creation of a new independent degree of freedom:
the raw evolution remains a sequence of reversible maps. Likewise, a
single numerical finite state should not be assigned a literal count
of all linear equalities it happens to satisfy. The rank is an ensemble
and conditioning descriptor.

The experiment stops at the first **update-target difference** caused
by an additional equality. An unused equality in a local read is not
automatically counted as a physical departure. For example, an
unconditional Hurwitz move can read special holonomies without changing
its algebraic update.

## Three synchronized descriptions

All three descriptions receive the same original proposal schedule:

1. The integer affine process regards only identically zero integer
   expressions as zero.
2. The finite-field affine process regards expressions whose coefficients
   and constants all vanish modulo $p$ as zero. It still assumes no
   additional accidental equality of its free parameters.
3. Actual $D_p$ raw links evaluate those free parameters and apply the
   original rules with their actual guards.

An integer/finite-field target difference is an inherited modular branch
return. A finite-field/actual target difference requires at least one
additional zero condition with nonzero free coefficients. The latter
event stops the trial; the former stops only the integer comparison.
Thus inherited returns can be followed without incorrectly labeling
them additional constraints.

At an actual departure, the chosen actual branch is also evaluated on
the affine forms. Its evaluated target must reproduce the independent
raw-link primitive. The nontrivial zero forms encountered are saved in
free-coordinate form. They are candidate additional conditions along
the executed branch, not a claim that every saved form is a distinct
or individually necessary new constraint.

## An exact inherited return after $p$ elastic moves

On two reflection labels, the existing Hurwitz map is

$$\begin{pmatrix}a\\b\end{pmatrix}
\longmapsto
M\begin{pmatrix}a\\b\end{pmatrix},\qquad
M=\begin{pmatrix}2&-1\\1&0\end{pmatrix}=I+N,\qquad N^2=0.$$

Therefore

$$\boxed{M^p=I+pN\equiv I\pmod p,\qquad M^p\ne I\text{ over }\mathbb Z.}$$

Start with one flat adjacent reflection pair on the actual 32-face
mesh, and braid one of its reflections with the next reflection using
the existing neighboring Hurwitz update. After $p$ repetitions every
finite raw affine form returns exactly to its initial value modulo $p$:
the boundary is unchanged and spoke reconstruction is unique. The
integer forms generally do not return.

A subsequent reaction at the original fan is then eligible in the
finite ensemble, provided the third reflection is distinct as required
by its guard, while the integer generic process leaves it idle. The
free-parameter condition is the original nonparallel requirement, not
an additional equality. The construction is recorded for $p=5,17,67$.

This is a legal finite sequence using no new transition. It proves that
inherited modular reactivity can return. It does not estimate how often
a random schedule realizes that sequence; its length grows with $p$,
so it does not contradict fixed-time convergence to the integer process.

## A coupling bound that does not depend on coefficient growth

Condition initially on an event $A_0$ excluding extra local identities
and flat pairs. Suppose this requires avoiding at most $M_0$ nontrivial
affine hyperplanes. With uniform free coordinates,

$$\Pr(A_0)\ge1-M_0/p.$$

Fix the proposal clocks. The generic finite-field affine trajectory is
then determined independently of the sampled free coordinates. Each
nontrivial affine zero query has unconditional probability $1/p$, and
conditional probability at most $1/[p\Pr(A_0)]$. A nonzero constant-only
query has probability zero. Each original proposal evaluates at most
three zero predicates; this also safely counts predicates not needed
for the final target.

The total proposal rate is $3F(15+2\alpha)$. A union bound over the
queries, followed by averaging the Poisson proposal count, gives

$$\boxed{\Pr(\tau_{\rm extra}\le T\mid A_0)
\le\min\left\{1,\frac{9F(15+2\alpha)T}{p\Pr(A_0)}\right\}
\le\min\left\{1,\frac{9F(15+2\alpha)T}{p-M_0}\right\}}$$

when $p>M_0$. This bound compares actual raw dynamics with the
**finite-field** affine process, not with the integer process. Modular
returns are already included, so no bound on the size of integer
coefficients is needed.

For bounded angular rates and initial exclusions $M_0=O(F)$, it provides
a controlled coupling window when $FT/p\to0$ and $F/p\to0$. This is
not a Poisson arrival model for additional equalities: avoided
hyperplanes and repeated queries create history dependence. The bound
is loose at the smaller fiber sizes studied below.

## Released first-departure observations

The initial plane is the four-constraint, distance-two post-reaction
activator on 32 faces. The raw sign field is fixed, $\alpha=1$, and
each prime fiber uses 32 clock trials followed until the first additional
branch condition or time two. Initial free-coordinate draws are rejected
if they have extra identity faces or flat adjacent reflection pairs.
In this preparation $M_0\le40$: one nonidentity rotation face and 39
nonflat reflection-pair guards must remain nonzero.

| Prime fiber size | Additional-condition departures by $T=2$ | Newly enabled reactions | Suppressed reactions | Forbidden-zero angular steps |
| ---: | ---: | ---: | ---: | ---: |
| 67 | 32 / 32 | 31 | 0 | 1 |
| 257 | 31 / 32 | 28 | 1 | 2 |
| 1,031 | 22 / 32 | 21 | 1 | 0 |
| 4,099 | 4 / 32 | 4 | 0 | 0 |
| 1,000,000,007 | 0 / 32 | 0 | 0 | 0 |

The 160 trials use 296,386 proposals before their respective stopping
times. Of the 89 departures, 84 enable a reaction absent from the
inherited-plane prediction, two suppress a predicted reaction, and
three block an angular step that would reach identity. Thus an additional
equality need not increase activity.

No inherited modular branch return was observed before stopping in
these trials. This does not contradict the explicit return word above
or exclude returns after an additional equality has already occurred.
Trial times without a departure are right-censored at two; means of
only the observed departure times would not estimate the unconditional
mean waiting time. Clocks are matched across fibers, so cross-fiber
samples are not independent.

These fractions are finite-sample, initialization-conditioned results,
not stationary source rates or a proved $1/p$ arrival law. In particular,
the rejected initial local equalities and subsequent event conditioning
must not be silently replaced by an independent uniform-link ensemble.

## Consequence for the physics search

Fresh branch-relevant equalities do occur naturally at finite fiber size;
manual replenishment is unnecessary to obtain them. But event counts
alone conflate them with repeated use and modular return of inherited
relations. Neither kind of event establishes a stable object or a force.

The [unstopped finite evolution and exact population reference](fiber-finite-organization.md)
now continue the original raw dynamics after these departures, deriving
a few-defect scaling and comparing spatial organization with a count-matched
reference. If a history-conditioned affine ledger
is continued as well, its increasing information rank must not be
presented as physical production of independent degrees of freedom.

Apparatus and observations:
[three-description comparison](../tools/fiber_finite_sources.py),
[first departures and inherited-return words](../data/fiber-finite-sources.json).
