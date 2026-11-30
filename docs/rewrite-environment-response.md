# Environmental protection beyond the two-state example

The matched-core intervention has a detectable counterpart in larger
grown graphs. In eleven eligible starting environments, lowering the
immediate termination hazard by one allowed outside-core rewrite increased
the estimated mean remaining lifetime in every comparison. Some cases
also increased survival through complete replacement of the initial core.

An exact finite counterexample shows why immediate hazard is not a complete
description: a rewrite can leave the core, its neighboring relationship,
and their zero current termination hazard unchanged, yet increase the
minimum number of events needed for termination from two to three and
increase the exact mean remaining lifetime.

These are kinetic effects of raw geometry under unchanged event rates.
They do not establish energetic binding, a growing lifetime scale, or
physical particles.

## 1. Larger matched continuations, selected without future information

Independently prepare eight graphs at each size \(R=32,128\), starting
from the existing seed with transparent growth and all compatible flips
at unit rate per site or edge. At the target growth count, enumerate
parent–parent rewrites outside each neutral core that change its immediate
termination hazard while leaving every core triple unchanged.

For each prepared graph with at least one eligible event/core pair,
choose one pair uniformly using a separate seeded draw. This selection
uses only the starting state. It does not use any subsequent lifetime
or turnover result. Orient the comparison as lower versus higher initial
hazard; the two arms differ by one reversible allowed rewrite.

Three of eight 32-relationship preparations and all eight 128-relationship
preparations admitted such an intervention. The five ineligible cases
were retained as ineligible rather than replaced by further samples.
The result therefore concerns this selected class of eligible contexts,
not a uniform average over every core or every possible environmental
intervention.

Run 128 independent continuations from each arm, with all compatible
flip rates still one and growth disabled. Follow the chosen episode to
termination or ten clock units. This measures **conditional remaining
lifetime** from a fixed starting core, not its unknown age since birth.
There are 2,816 continuations and 836,726 subsequent raw events.

## 2. Estimated intervention effects

Effects below are lower-hazard minus higher-hazard, averaged equally over
eligible starting contexts. Standard errors are across those context-level
effects, retaining variation in the environment rather than treating all
continuations as independent environmental samples. The small number of
contexts, especially at size 32, limits population inference.

| Relationships | Eligible contexts | Increase in mean remaining lifetime capped at 10 | Increase in full initial-core replacement while surviving | Change in survival to time 10 |
|---:|---:|---:|---:|---:|
| 32 | 3 of 8 | 0.563 ± 0.151 | 3.91 ± 3.91 percentage points | 0.26 ± 1.38 percentage points |
| 128 | 8 of 8 | 0.855 ± 0.161 | 9.18 ± 3.02 percentage points | 0.49 ± 0.79 percentage points |

The corresponding context-averaged capped lifetimes are 1.608 versus
2.171 at size 32, and 2.492 versus 3.347 at size 128. All eleven estimated
lifetime differences are positive, but this is not a proof that the true
effect is positive in every context or under every hazard-lowering move.

Early survival improves more clearly than the far tail: the estimated
gain in survival to time one is 20.57 ± 6.85 percentage points at size
32 and 18.36 ± 3.59 points at size 128. The survival-to-ten differences
do not establish an increase in long-lived population weight. Nor do
these two sizes establish a scaling law for the protection effect.

Five interventions involve one-vertex cores that have no survived
core-touching rewrite in either arm. Their survival gains are passive
protection, not identity through replacement. The other six involve
cores of length two or five; every one has a positive estimated change
in the probability of consuming all initial core relationships while
the episode continues. This distinction is retained in the raw records.

All selected hazard changes have magnitude one. The exact four-vertex
example changed hazard from two to zero, so its factor-of-two mean
lifetime effect is not a quantitative prediction for these contexts.

## 3. Equal current hazard can hide a different escape process

The finite component also contains the state

\[
S=((0,1,0),(2,3,1),(4,2,5),(4,3,5)).
\]

Its neutral core is the first relationship, \((0,1,0)\). Apply the
parent–parent flip to the last two relationships:

\[
S'=((0,1,0),(2,3,1),(6,5,3),(6,5,2)).
\]

Both the core and its sole neighboring relationship \((2,3,1)\)
are unchanged. The consumed relationships are at graph distance two
from the core. This distance is a combinatorial adjacency statement,
not an assumed physical spatial metric.

The core's boundary edge 1 still connects different child slots in both
states, so neither state has an immediately terminating move. Nevertheless,
the parent-port destination and other attachments outside the unchanged
neighbor have changed. Subsequent allowed updates of that neighbor
therefore expose the core differently.

Using the exact killed generator from the full four-vertex component,

\[
\mathbb E_S\tau=\frac{24549}{8027},\qquad
\mathbb E_{S'}\tau=\frac{27969}{8027},\qquad
\boxed{\mathbb E_{S'}\tau-\mathbb E_S\tau=\frac{3420}{8027}>0.}
\]

The short-time survival laws differ in their first nonzero loss order:

\[
\begin{aligned}
\Pr_S(\tau>t)&=1-t^2+\frac73t^3+O(t^4),\\
\Pr_{S'}(\tau>t)&=1-\frac56t^3+O(t^4).
\end{aligned}
\]

Direct enumeration of actual raw event sequences gives exactly two
shortest terminating histories of length two from \(S\), and five of
length three from \(S'\). At unit rates these account for the leading
coefficients \(-2/2!\) and \(-5/3!\). The certificate retains each
shortest history and its intermediate raw states.

This is an additional required event in the escape sequence, not an
energy barrier inferred from a lifetime fit. The core in this example
is passive until termination; the result demonstrates hidden environmental
kinetics, not active particle persistence. A longer mean and delayed
short-time loss do not alone prove stochastic dominance at every time.

## 4. The hierarchy of quantities needed to predict protection

For a fixed-size marked-core first-passage problem, let \(T\) be the
generator restricted to histories where the core episode survives.
The survival vector is \(e^{Tt}\mathbf1\), and the instantaneous
termination-hazard vector is \(h=-T\mathbf1\). Thus

\[
\left.\frac{d}{dt}S(t)\right|_0=-h,\qquad
\left.\frac{d^2}{dt^2}S(t)\right|_0=-Th.
\]

Equal values of \(h\) do not imply equal values of \(Th\), or of
the full first-passage solution \(m=(-T)^{-1}\mathbf1\). Here one
outside-neighborhood rewrite changes the first nonzero escape order
even while \(h=0\) in both states.

The larger intervention study intentionally selected nonzero changes in
\(h\), so it misses this equal-hazard mechanism by construction. Its
positive effects cannot be used as evidence that hazard alone is an
adequate effective state variable. Predictive descriptions need information
about how future raw moves open or close the escape channels.

The next mathematical target is whether such extra required steps can
accumulate in reachable active structures as the surrounding graph grows,
and whether that produces a genuine lifetime scale at fixed microscopic
rates. The present results establish finite environmental protection,
not that larger graphs already realize that regime.

[Larger matched continuations](../data/rewrite-environment-ensemble.json) ·
[Exact equal-hazard histories](../data/rewrite-environment-latency.json) ·
[Continuation experiment](../tools/rewrite_environment_ensemble.py) ·
[Escape-order calculation](../tools/rewrite_environment_latency.py).
