# Released activators: finite-rank capacity and dispersal

The [four-constraint constructions](fiber-angular-activation.md) provide
genuine positive conditional angular feedback. A different question is
whether the full dynamics preserves or regenerates a localized activator.
Here every original channel is released, without fixed anchors or an
added interaction. The calculation also yields a volume-independent
capacity bound for the generic rank-$r$ process.

## A fixed number of constraints cannot supply extensive reaction activity

Let $m$ be the number of distinct flat adjacent reflection pairs at an
instant. Each pair supplies a nonzero homogeneous covector with exactly
four raw-edge entries, on its two-face boundary. These covectors lie in
the inherited constraint space $C$, whose dimension is $r$.

Choose a basis from these $m$ rows, of rank $r'\le r$. Their combined
edge support $S$ has at most $4r'$ members. Every remaining row lies in
their span, so it has no support outside $S$.

A raw edge belongs to at most four such two-face boundaries: choose
one of its two incident faces, then one of that face's two other dual
neighbors. Counting row-edge incidences gives

$$4m\le4|S|\le16r',\qquad\boxed{m\le4r.}$$

An active forward fan has exactly one flat pair; a pair belongs to at
most four rooted fans. Therefore

$$\lambda_+\le48m\le192r.$$

In the $Q=F$ sector, $N_E=N_Z$, and independent identity boundaries give
$N_E\le r$. Each identity face belongs to nine rooted fans, so

$$\lambda_-\le36N_E\le36r,\qquad
\boxed{\lambda_{\rm total}\le228r.}$$

This constant is deliberately loose; the point is its independence of
volume, offsets, or angular rate. The bound holds even when most of the
constraint information has become nonlocal. It is not a fitted bound
from the released trajectories.

Consequently the expected accumulated reaction count obeys

$$\mathbb E N(T)\le228rT.$$

For any family of these integer-constraint processes with $r(F)=o(F)$,
the expected number of reactions per face per unit time tends to zero.
A fixed-rank seed cannot support an extensive active phase. It could
still support a localized object with a nonzero finite reaction rate;
the bound does not decide that question or bound the lifetime of such
an object.

The exact birth/death balance gives an additional useful distinction:

$$N_+(t)-N_-(t)=N_E(t)-N_E(0),\qquad
|N_+(t)-N_-(t)|\le r.$$

Repeated reactions can recycle the same constraints indefinitely. Large
cumulative event counts are not evidence of multiplication of independent
degrees of freedom.

These statements concern the generic inherited-rank process. At finite
fiber size, additional accidental equalities can enter on longer time
scales; the fixed-time fine-fiber limit deliberately excludes them.
The bound must not be used to dismiss activity supplied by such events
in a different joint volume/fiber/time limit.

## Released experiment and observables

Initial states are the exact post-reaction four-constraint planes from
the activation constructions. The two birth geometries have initial
intensities $76$ and $52$, and initial angular generator responses
$A\lambda=48$ and $96$. Raw signs are fixed to the saved preparation;
independent trials sample clocks, not a claim of uniform sampling over
all possible constraint planes.

Angular rates are $\alpha=0,1,8$. They share a common Poisson proposal
stream: all base channels are retained and the angular directions are
thinned to their exact respective rates. This gives matched trials with
the correct marginal laws. Comparisons across angular rates must use
paired errors, not treat these trajectories as independent samples.

The main observables are forward and backward intensity, cumulative
reactions, identity count, joint constraint support, number of flat
reflection pairs, and $A\lambda$. A positive $A\lambda$ means that the
angular generator would increase expected reaction intensity at that
state; it is a counterfactual diagnostic when $\alpha=0$.

We also retain the reaction intensity centered inside and outside the
dual radius-two ball around the initial activation hub. This is a
diagnostic on the supplied graph, not an emergent spatial metric.
An empty activity field contributes zero rate, not a purported measured
localization length.

Joint support is basis independent but must be interpreted carefully:
one delocalized relation can make it large while another remains local.
The number of zero relations represented by identity triangles and flat
two-face boundaries has the separate upper bound

$$r_{\rm visible}\le N_E+m.$$

This distinguishes spread-out information from the smaller amount still
visible to the local guards.

## Completed 32-face observations

Each birth geometry uses 32 independent clock trials per angular rate,
followed to time two. All 48 raw edges belong to the joint constraint
support at the final checkpoint in every trajectory.

| Initial birth distance | $\alpha$ | Mean reactions through $t=2$ | Mean final intensity | Mean $N_E+m$ at $t=2$ |
| --- | ---: | ---: | ---: | ---: |
| 1 | 0 | $15.813\pm1.581$ | 3.000 | 0.531 |
| 1 | 1 | $15.875\pm1.619$ | 3.500 | 0.594 |
| 1 | 8 | $13.313\pm1.312$ | 2.375 | 0.531 |
| 2 | 0 | $15.813\pm2.006$ | 3.375 | 0.719 |
| 2 | 1 | $14.500\pm1.726$ | 3.125 | 0.656 |
| 2 | 8 | $12.875\pm1.227$ | 3.250 | 0.594 |

Errors are one standard error over independent clock trials within a
condition. Individual final intensities are noisy and the table does
not establish a monotone angular-rate dependence.

Positive mean angular feedback is still seen in some early checkpoints,
but in none of the sampled states at $t=0.5,1,2$ for any of these six
conditions. Depending on the condition, between 15.6% and 25% of
trajectories still have some reaction activity at $t=2$. Thus reaction
activity can persist after the observed angular activator has disappeared.

For a given condition, zero positive-feedback observations among 32
independent trials still allows a one-sided 95% upper probability of
about 8.9%. Moreover, checkpoint sampling can miss short visits between
observations. This is not a proof of an absorbing inactive state,
irreversible information loss, or absence of recurrence.

The observations show dispersal and loss of the original local
activation structure in these preparations; they do not show a stable
localized object. Surviving identity/rotation pairs also have the
[diffusive encounter baseline](fiber-dilute-encounter.md), so their
lifetimes alone do not demonstrate binding.

## Larger volume and event-resolved returns

The distance-two preparation was also released on 128 faces (192 edges),
with 16 clock trials per angular rate. At time two the mean cumulative
reaction counts are $10.250\pm1.346$, $10.188\pm1.336$, and
$8.813\pm1.225$ for $\alpha=0,1,8$. Mean joint supports are respectively
$190.688$, $190.688$, and $190.313$ of the 192 edges.

None of those sampled final states has a flat reflection pair or an
active reaction fan. Mean identity counts remain $0.875$, $0.813$, and
$0.813$: separated charge defects can survive while instantaneous
reaction activity is absent. With only 16 independent clocks, zero
observations permit a one-sided 95% probability bound of about 17.1%;
this is not an exact zero-activity theorem.

The common clocks give paired differences in cumulative reactions at
$t=2$ for $\alpha=8$ minus $\alpha=0$ of

- $-2.500\pm1.311$ for 32 faces, adjacent birth;
- $-2.938\pm1.499$ for 32 faces, distance-two birth;
- $-1.438\pm0.922$ for 128 faces, distance-two birth.

These modest samples do not establish a general long-time monotonicity
law. They provide no observed integrated amplification of the released
seeds. Altogether the experiment uses 240 marginal trajectories on
759,926 shared maximal-clock proposals. Comparison with actual finite
raw-link dynamics found no discrepancies; shared proposals and paired
trajectories must not be counted as independent measurements.

To resolve visits between checkpoints, every angular update was examined
in an exact replay of the same 64 $\alpha=8$ trajectories on 32 faces.
The complete reaction histories agree with the released runs. There
are 13 actual positive intensity jumps in each birth geometry, for 26
total. The latest occur at times $0.466766$ and $0.278781$, respectively.
No positive angular intensity jump occurs in $[0.5,2]$ in either sample.

Of the 26 increases, 17 break an existing flat relation, as in the
constructed activator, while nine restore local flatness after it was
lost. Thus some early replenishment of locally visible relations really
occurs under the unmodified dynamics. It recycles inherited information,
not additional independent constraints, and does not sustain late
activation in these observed trajectories.

This event count is distinct from the checkpoint observable $A\lambda$:
an individual upward jump can occur even where the sum over directions
is nonpositive. Conversely, an interval with positive $A\lambda$ need
not realize an angular jump. The event audit strengthens the observed
lack of late replenishment but does not prove that positive-feedback
states are never revisited or that later recurrence is impossible.

## Consequence for the next physics calculation

The positive local mechanism is real, but these freely evolving
preparations disperse their joint constraints and do not maintain the
initial activator. Increasing volume does not turn them into a stable
localized object in the observed window.

There are two separate unresolved routes: determine long-time return
statistics of finite-rank correlations, or examine a joint finite-fiber
and volume regime that continually supplies new independent local
equalities. The latter must use the original microscopic process;
manually replenishing activators would change the question. The exact
rank-capacity bound explains why a fixed-rank calculation cannot by
itself demonstrate an extensive active phase. Neither route permits
relabeling a transient reaction burst as molecular binding.

The [finite-fiber follow-up](fiber-finite-sources.md) now separates
additional branch-relevant equalities from inherited modular returns,
constructs an exact return word, and measures first departures from the
seeded-plane prediction without adding a replenishment rule.

Apparatus and observations:
[released full-rule dynamics](../tools/fiber_released_activation.py),
[trajectories and checkpoint measurements](../data/fiber-released-activation.json),
[event-resolved angular replay](../tools/fiber_angular_return_events.py),
[positive angular events](../data/fiber-angular-return-events.json).
