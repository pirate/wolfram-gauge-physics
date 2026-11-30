# Reaction activation is not yet stabilization

The [bulk elastic calculation](fiber-bulk-symplectic.md) gave the unfolded
all-reflection identity $HQ=16Q$. We now include the original reaction
channels and an observable that remains meaningful when reflection faces
turn into rotations.

For the four rank-one/rank-two preparations examined, counting both
one-face and two-face rotational mismatch leaves a strictly positive
instantaneous total drift. The two known four-constraint activation
states also have positive drift, with exact bounds

$$
\boxed{G_\alpha U\ge 6U+32\alpha.}
$$

These are **snapshot bounds on the specified generic affine preparation
planes**, not global inequalities along the subsequent process. They
show that the existing local activation mechanism is not itself a
stabilizer of this observable. They do not rule out later damping, other
observables, finite-fiber effects, or organization elsewhere in the model.

## A gauge-invariant observable across charge states

For a based closed loop $\gamma$, write its affine holonomy as
$(\sigma_\gamma,z_\gamma)$. When $\sigma_\gamma=+1$, conjugating by any
vertex frame changes $z_\gamma$ only by a sign; its square is gauge
invariant. Reversing the loop also changes only that sign.

Count each elementary face once and each adjacent two-face boundary once:

$$
P=\sum_{\text{faces }f:\ \sigma_f=+1}z_f^2,
\qquad
Q=\sum_{\text{two-face boundaries }e:\ \sigma_e=+1}z_e^2,
\qquad U_c=Q+cP.
$$

Identity loops contribute zero. At an all-reflection state, $P=0$ and
$Q=\|J_sa\|^2$, exactly the previous mismatch. After a reaction, the new
nonidentity rotation contributes to $P$. Ignoring it can mistake a
transfer between loop sizes for a reduction of the combined mismatch.

The main observer is the unweighted $U=U_1$, with one contribution per
loop. We also calculate $c=0,4$ to expose the dependence on this choice.
No value of $c$ is used in any transition, and none is being identified
with physical energy. The short-loop family need not detect all global
connection information in an arbitrary mixed-charge state.

These squares refer to the integer or real affine lift. Reducing shifts
modulo $p$ changes their global interpretation; the displayed drift laws
are not identities for a wrapped angular distance on the finite cycle.

## Exact drift on a generic preparation plane

The existing preparations retain formal free coordinates $x$ and write
each raw edge shift as an affine function of $x$. For $\widetilde x=(x,1)$,
both observables are integer quadratic forms:

$$
Q=\widetilde x^T M_Q\widetilde x,\qquad
P=\widetilde x^T M_P\widetilde x.
$$

Every original rooted channel is evaluated, including its actual
reaction guard. Each changing channel contributes the difference of the
after and before matrices. Summing gives separate identity-exchange,
elastic, reaction, and angular drift matrices. The angular contribution
is multiplied by the original rate parameter $\alpha$.

The formulas apply where the formal branch conditions hold: outside
the additional equality hyperplanes that accidentally enable or disable
a channel. In particular, a generic nonzero rotation form is not assumed
to remain nonzero at every exceptional numerical assignment. For these
finite channel sums the excluded sets are explicit algebraic conditions,
not discarded stochastic events within the stated generic ensemble.

Numerical generalized eigenvalues locate candidate bounds. Their signs
are then established by exact rational symmetric elimination of the
integer drift-minus-bound matrix. The saved pivot records certify the
positive, negative, and zero inertia. Thus the inequalities below do not
depend on rounding a small numerical eigenvalue.

## First-reaction preparations still have positive total drift

On the 32-face torus with sign seed 950001, the original all-reflection
preparations give the following exact lower bounds for $U=Q+P$:

| Preparation | Independent relations | Exact snapshot bound |
| --- | ---: | --- |
| One flat pair | 1 | $GU\ge8U$ |
| Overlapping pair | 2 | $GU\ge3U$ |
| Nearby face-disjoint pair | 2 | $GU\ge4U$ |
| Distant face-disjoint pair | 2 | $GU\ge8U$ |

Angular channels are idle at these starting states. All rooted elastic
and reaction channels are included. The bounds are not asserted for
every rank-two plane, every sign sector, or every volume.

The one-flat-pair example shows why including $P$ matters. For the
two-face-only observer, the least generalized drift eigenvalue is numerically $-4$;
for $Q+P$ it is $8$. The nearby disjoint case similarly changes from
approximately $-9.6201$ to $4.3990$. The exact lower bound recorded for
the latter is $4$, not the rounded eigenvalue.

The reaction contribution alone is indefinite: it has both positive
and negative directions in each of these examples. Reactions can oppose
the elastic growth for some coordinate arrangements, but their complete
contribution does not overcome it in the unweighted observer on these
four preparation planes. This is not a claim that every individual
reaction increases mismatch.

## The known activation states inject, rather than damp, this mismatch

Use the two existing [rank-four activation preparations](fiber-angular-activation.md),
with seed 914407001 and birth distances one and two. There are two
stages in each calculation: the all-reflection precursor, and the
post-reaction state before its angular update.

The exact precursor bounds are respectively $GU\ge U$ and $GU\ge4U$.
In both post-reaction states the homogeneous total drift matrix obeys
$M_{G_0U}-6M_U\succeq0$. Their full angular drift is particularly simple:

$$
AU=32,
$$

with no linear or homogeneous quadratic term. The two angular directions
have opposite linear cross terms, which cancel; their squared increments
add. All enabled angular channels are counted, not just the direction
that opens a reaction site. Therefore for any $\alpha\ge0$,

$$
G_\alpha U=G_0U+32\alpha\ge6U+32\alpha
$$

at either of these homogeneous generic post-reaction preparations.
The exact homogeneous drift inertia is $(28,0,16)$ in both cases: 28
positive directions, no negative directions, and 16 zero directions in
the 44-dimensional free-coordinate chart.

The earlier activation result remains valid: the same states have
$A\lambda=48$ and $96$. Opening additional reaction sites and damping a
curvature-mismatch observable are different questions. The positive
activity feedback does not supply the latter here.

## What this does and does not settle

### A released trajectory, including affine offsets

A further calculation releases the adjacent-birth activation state with
the original $\alpha=1$ clocks, seed 951001. At times
$0,0.05,0.2,0.5,1$, the cumulative reaction counts are $0,4,8,8,8$;
one identity face remains at each sampled time. The last snapshot follows
1,591 original proposal slots. Nothing is frozen or selected to maintain
the initial neighborhood.

At all five snapshots, exact elimination gives homogeneous drift inertia
$(28,0,16)$. Including the constant coordinate and all angularly generated
linear terms gives full augmented drift inertia $(29,0,16)$ in every
case. Thus the positive sign is not an artifact of dropping offsets.
The later constant terms are $666$, $4984$, and $942814$; they must not
be replaced by the initial $32$.

This is one recorded trajectory and five exact snapshot calculations,
not an estimate of the fraction of damping states or an assertion about
the unsampled intervals. The [released-state record](../data/fiber-released-mismatch.json)
retains the entire proposal schedule, raw affine states, and drift
matrices; the [calculation](../tools/fiber_released_mismatch.py) derives
each drift from all original channels at that state.

### Remaining scope

We have moved beyond the purely elastic obstruction: the actual reaction
bank has now been included at the first-source preparations and at the
known positive-feedback states. None provides initial damping of the
combined short-loop mismatch.

We have **not** proved a global positive-drift theorem. These affine
preparation planes change after a jump, and their snapshot inequalities
cannot be iterated into a Gronwall bound without controlling all later
states. Nor is this observer a derived molecular energy. A later negative
drift would likewise need to be distinguished from transfer into longer
loops or from finite-fiber wrapping before being called stabilization.

The next mathematical target is the drift across released mixed-charge
states and complete reaction excursions, with the same observer and
unchanged rates. A proposed stabilizing mechanism must survive that
comparison rather than merely raise local reaction counts.

Apparatus: [original-channel quadratic drift calculation](../tools/fiber_mixed_mismatch.py).
Evidence: [integer matrices, rational pivots, and auxiliary spectra](../data/fiber-mixed-mismatch.json).

The [source-scale follow-up](fiber-source-scale.md) distinguishes
unfolded growth from bounded-fiber angular redistribution and derives
an exact transport/conversion balance for rotation-class observables.
It also proves that a first birth from the stationary all-reflection
reference has a uniform nonzero angular mark, not a small-angle mark.
