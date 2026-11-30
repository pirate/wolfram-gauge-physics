# Source memory does not select a small curvature scale

There is an exact limitation of the current first-source mechanism. From
the uniform full-image all-reflection reference on a prime cycle fiber,
the first newborn rotation is uniform over **all nonzero shifts**. Its
shift is independent of the first-reaction waiting time and the birth
location. The hidden-return slowdown therefore does not make the source
produce smaller rotations.

For $p=65537$, a one-edge rotation occurs with probability $1/32768$;
the mean shortest fiber displacement is $16384.5$ edges. These are exact
source-law statements, not estimates from the previous waiting-time runs.
They concern curvature in the supplied fiber graph, not calibrated
physical energy or a molecule's spatial size.

## The accidental symmetry of the word bank

For $c\in\mathbb F_p^\times$, define

$$
D_c(\sigma,a)=(\sigma,ca).
$$

It commutes with multiplication and inversion of affine dihedral
transports. It also preserves the guards used by channels 0 through 14:
identity, reflection/rotation type, and equality of based holonomies.
Consequently it commutes with those entire update maps, including their
shared-link lifts, not merely their linearized action.

This is an abstract group automorphism, generally **not** a gauge frame
change or an automorphism of the cycle graph. For instance multiplication
by two does not take the edge $(0,1)$ of $C_7$ to a cycle edge. The word
bank has this larger symmetry because it does not inspect adjacency.
The [earlier word-map analysis](fiber-word-conservation.md) concerns
related homomorphism and spectral-conservation restrictions; here the
consequence is a probability law for the actual source process.

The adjacency-aware angular channels do break this symmetry. However,
every angular channel is idle while all faces are reflections. Thus no
angular rate $\alpha$ can break the symmetry **before the first reaction**.

## A marked waiting-time theorem

Let $T$ be the first reaction time, and $Z\in\mathbb F_p^\times$ the
oriented shift of its newborn rotation, read in a fixed raw face frame.
The initial uniform full-image reference conditioned on all-reflection
faces is invariant under $D_c$, including within each compatible sign
sector. The full-image restriction is preserved by a group automorphism.

Couple two runs by the same original proposal clocks, roots and channel
choices, with initial connections related by $D_c$. Every pre-reaction
guard agrees, so they have exactly the same $T$, birth root, channel and
charge layout. Their terminal raw connections are related by $D_c$ and
their newborn marks satisfy $Z' = cZ$.

Multiplication acts transitively on $\mathbb F_p^\times$. Therefore for
any finite-time measurable set $B$,

$$
\boxed{\Pr(T\in B,Z=z)=\frac{\Pr(T\in B)}{p-1},
\qquad z\ne0.}
$$

The same factorization holds after conditioning on the birth location,
channel, or any other dilation-invariant pre-reaction history. It does
not assert independence from the full raw connection history, which
contains the angular labels themselves. If $T$ can be infinite, the
statement applies to the finite-event subdistribution and hence also
conditional on observing a first reaction.

Equivalently, the survival-conditioned hazard into each nonzero mark is
$1/(p-1)$ of the total hazard. This includes the nonexponential waiting
law and the [hidden elastic returns](fiber-source-capacity.md); no
constant-rate or Poisson approximation is needed.

Primality matters to the transitivity argument. For a composite fiber,
unit multiplication has multiple orbits and this proof alone gives
uniformity only within such orbits.

## Exact size distribution and the small-step source rate

Let $m=(p-1)/2$ and $d(Z)=\min(Z,p-Z)$ be cycle graph distance. Then

$$
d(Z)\sim\operatorname{Uniform}\{1,\ldots,m\},\qquad
\mathbb E d=\frac{p+1}{4},\qquad
\mathbb E d^2=\frac{p(p+1)}{12}.
$$

For a fixed window of $d_0\le m$ fiber steps,

$$
\Pr(d(Z)\le d_0\mid T\in B)=\frac{2d_0}{p-1}.
$$

So a typical first birth remains an order-one fraction of the fiber's
circumference as resolution increases. Fixed-step births become rare.

The previous exact initial mean rate is
$\bar\lambda_0=72F(p-1)/[p^2(1-p^{-F})]$. Splitting that rate by marks gives

$$
\boxed{\bar\lambda_{\le d_0}
=\frac{144F d_0}{p^2(1-p^{-F})}.}
$$

The initial rate of injecting squared geodesic displacement into the
new rotation is

$$
\bar\lambda_0\,\mathbb E d^2
=\frac{6F(p^2-1)}{p(1-p^{-F})}.
$$

This grows like $Fp$ in fiber-step units, although the number of births
per unit time decreases like $F/p$. It is not a physical energy flux.
Nor may one infer the waiting time to a later small-step birth by
dividing the mean first wait by its mark probability: after the first
reaction the state and available angular channels change.

## Separate transport, conversion, and angular redistribution

For any even rotation-class function $\varphi(z)=\varphi(-z)$ with
$\varphi(0)=0$, define

$$
P_\varphi=\sum_{\text{rotation faces }f}\varphi(z_f),
$$

with zero contribution from reflections. Hurwitz and identity-exchange
updates preserve this sum **pathwise**: they exchange face conjugacy
classes. In particular, they transport the entire rotation-class
multiset, rather than thermalizing the individual rotation amplitudes.

An active rooted $RRR$ fan has one equal pair and a distinct third
reflection. Let $\delta\ne0$ be their shift difference. Its twelve
reaction channels each create a rotation of shift $\pm\delta$. An
$ERZ$ fan has four inverse channels, each removing its rotation. Thus
the exact global balance is

$$
G_\alpha P_\varphi
=12\sum_{\text{active rooted }RRR}\varphi(\delta)
-4\sum_{\text{rooted }ERZ}\varphi(z)
+\alpha\sum_{\text{dual }R/Z\text{ edges}}a_\varphi(z),
$$

where the two-root angular contribution is

$$
a_\varphi(z)=2\sum_{\eta=\pm1:\ z+\eta\ne0\bmod p}
\bigl[\varphi(z+\eta)-\varphi(z)\bigr].
$$

This is a bookkeeping identity for the unchanged generator. None of
these costs is consulted by the update rules or declared to be energy.

### Finite-fiber damping can be redistribution on a bounded space

For squared graph distance the exact angular contribution is

$$
a_{d^2}(z)=4+2\mathbf1_{d=1}-2p\mathbf1_{d=m}.
$$

At small distances this agrees with the positive unfolded quadratic
drift. At maximal distance there is a compensating negative drift.
The formula also covers $p=3$, where both indicators are one and the
cost is constant on nonzero rotations. Its mean under the uniform
nonzero mark law is exactly zero.

To avoid interpreting the geodesic-square cusp as a special effect,
use the smooth, adjacency-spectral class function

$$
\varepsilon_p(z)=\frac{1-\cos(2\pi z/p)}{1-\cos(2\pi/p)}.
$$

It is the rotation part of the [lowest-cycle-mode observable](fiber-word-conservation.md),
normalized to one at a unit step. Again set its reflection contribution
to zero for this rotation-only balance. Direct substitution gives

$$
\boxed{a_{\varepsilon_p}(z)
=4\cos(2\pi z/p)+2\mathbf1_{z=\pm1}.}
$$

Large-angle marks have negative angular drift in this smooth observable
too. Its uniform-mark average is zero, and
$\mathbb E\varepsilon_p=p/[(p-1)(1-\cos(2\pi/p))]$.
For fixed integer $z$ as $p\to\infty$, the cost tends to $z^2$ and the
drift tends to $4+2\mathbf1_{|z|=1}$. This small-angle limit is not
uniform over the uniform birth distribution: most births have $d=O(p)$.

Immediately after a first birth from the stated reference, the number
of adjacent $R/Z$ edges is determined by its charge layout, not by its
mark. Hence the conditional mean angular drift of $P_\varphi$ is zero
at that instant, for any such class function. This is compatible with
positive drift in specially prepared unfolded states. It also explains
why finite-circle relaxation alone must not be called molecular cooling.

## Evidence and consequence for the search

The [calculation](../tools/fiber_source_scale.py) checks dilation
equivariance for all input triples, all 15 word channels, and every
nonzero scale factor at $p=3,5,7$: 313,440 exact comparisons. It also
checks the transport/reaction/angular cost balance on all 3,960 triples
at those primes.

More importantly for the shared-link realization, twelve actual
first-reaction trajectories at $p=17,31,257$ are replayed along their
entire multiplicative orbits using identical clocks. All 1,208 scaled
runs reproduce the corresponding event time, proposal count, birth
location and scaled terminal connection. Each orbit contains every
nonzero newborn mark exactly once. These are symmetry-orbit witnesses,
not 1,208 independent statistical samples. The general result follows
from the algebraic coupling argument, not from finite enumeration.
[Raw states and calculations](../data/fiber-source-scale.json) are retained.

The source has no mechanism to prefer the graph's unit scale in this
ensemble. Increasing resolution, prolonging the pre-birth wait, or
accelerating the same kernels cannot supply that preference. Any such
scale selection must arise from non-scale-invariant initial correlations
or subsequent adjacency-aware interactions. Simply filtering births by
an imposed energy threshold would not demonstrate its emergence.

The next question is whether the actual post-birth angular/reaction
feedback produces a persistent excess of near-identity rotations above
this exact uniform reference, and whether any excess survives controls
for lifetime selection and transfer into other loops. This is a sharper
target than interpreting activity or declining short-loop mismatch as
binding.

The [post-birth calculation](fiber-postbirth-scale.md) now supplies an
isolated-pair lifetime/hitting benchmark and a full finite-link comparison.
The preselected finite-link comparison does not resolve positive
small-angle enrichment; the benchmark separates increased visitation
from persistent angular concentration.
