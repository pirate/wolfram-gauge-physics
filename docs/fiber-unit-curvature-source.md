# Correlations can convert fiber adjacency into unit-sized curvature

The existing reaction and angular words admit two exact mechanisms that
produce rotations of **one fiber edge**, with all other raw coordinates
left free. A three-constraint preparation can produce a second pair
directly after an angular move. A two-constraint preparation can instead
annihilate its first pair, retain angular memory in the reflection
background, and subsequently emit a unit-sized pair.

These are results within the supplied triangular-torus/cycle-fiber model.
The update bank is unchanged. They do not establish spontaneous assembly
of the required correlations, sustained small-curvature enrichment,
physical cooling, an attractive force, or quantum matter. The unit length
is supplied by fiber adjacency; what is derived is its transfer into a
newborn holonomy, not the origin of a fundamental length.

## Observable and ensemble

Use the existing generic affine representation of a rank-$r$ preparation,

$$a=B\xi+c,\qquad \operatorname{rank}B=E-r,$$

with formally free coordinates $\xi$. A rotation is *forced unit-sized*
when its shift is identically $+1$ or $-1$, independently of $\xi$.
Let $\lambda_1$ be the total forward reaction rate producing these marks,
and $N_1(t)$ the corresponding accumulated birth count. Every eligible
rooted fan contributes its original twelve rate-one reaction channels.

This differs from evaluating a free nonzero shift at a finite-field point
and accidentally obtaining $\pm1$. The distinction is essential:
[uniform first births](fiber-source-scale.md) already have accidental unit
probability $2/(p-1)$. The present results concern correlated affine
preparations and a mark forced across their free coordinates. They do
not contradict that uniform-reference theorem or the
[released uniform-source null experiment](fiber-postbirth-scale.md).

Write $G_\alpha=G_0+\alpha A$ for the unchanged generator. A homogeneous
preparation has $c=0$. Word-only updates preserve homogeneity, so they
cannot create a nonzero constant rotation. Angular updates can.

## An exact nonnegative marked-source identity

In a homogeneous state, take the dual graph induced by reflection faces.
An edge is flat when its two based reflections agree. Let $k_u$ count
flat neighbors of $u$, and $n_Z(v)$ count rotation neighbors of $v$.
Then

$$\boxed{
(A\lambda_1)(a)
=48\sum_{v\in R} n_Z(v)
\sum_{u:\,uv\text{ flat}}(k_u-1).
}$$

To derive this, an angular move across an $R/Z$ edge shifts the reflection
at its endpoint $v$ by one unit. Consider a flat wedge $v-u-w$. Before
the move its based word is $(r_b,r_b,r_b)$ and the reaction guard inhibits
it. Afterwards the word is, up to orientation and frame,

$$ (r_{b+1},r_b,r_b). $$

Exactly one adjacent equality remains. Every original forward layout
produces a rotation

$$r_{b+1}r_b=z_1\quad\text{or}\quad r_br_{b+1}=z_{-1}.$$

The twelve layouts therefore give unit source rate $12$. For each $R/Z$
edge there are two rooted angular realizations and two directions,
giving the factor $48$. The inner sum counts flat wedges ending at $v$.

There are no omitted negative terms: initially $\lambda_1=0$ on a
homogeneous plane. A nonzero free linear mismatch cannot become a
constant by adding $\pm1$. If the moved reflection is the center of an
all-flat wedge, both equalities break and the fan stays inhibited.
Thus the displayed wedges exhaust the newly enabled unit sources.

The sign differs from the response of **total** reaction intensity.
Opening one unit source can close other, generic-amplitude sources.
Small-mark production and total activity are separate observables.

## Three constraints give direct secondary emission

Start with the [existing activation construction](fiber-angular-activation.md),
but retain only its identity-face relation and two hub-star flat-edge
relations. One constrained leaf neighbors the first rotation. This is a
rank-three post-reaction state $y$, reachable from a homogeneous all-$R$
precursor $x$ by an original reaction.

Each of four relevant angular selections opens one rooted unit source:

$$A\lambda_1(y)=48,\qquad
\mathbb E_yN_1(t)=24\alpha t^2+O(t^3).$$

For adjacent first-born $E,Z$, each selection changes total reaction
intensity by $-12$, despite adding unit-source intensity $12$. If their
birth distance is two, its total change is zero. Retaining the third
hub-star relation gives the earlier rank-four activator: each selection
opens two unit sources and $A\lambda_1=96$.

Importantly, summing over **every** first reaction from the all-$R$
precursors does not cancel the marked effect. Since angular moves are
idle at $x$ and word-only trajectories remain homogeneous,

$$\mathbb E_xN_1(t)
=\frac{\alpha}{6}(G_0A\lambda_1)(x)t^3+O(t^4).$$

The exact 32-face calculation gives:

| Preparation | First-pair distance | $G_0A\lambda_1$ | Leading $\mathbb E_xN_1(t)$ |
| --- | ---: | ---: | ---: |
| Rank three, two connected star relations | 1 | 96 | $16\alpha t^3$ |
| Rank three, two connected star relations | 2 | 384 | $64\alpha t^3$ |
| Rank four, full star | 1 | 192 | $32\alpha t^3$ |
| Rank four, full star | 2 | 576 | $96\alpha t^3$ |

These coefficients include clock/channel multiplicity and all alternative
first reactions, not a selected schedule. Each of the two choices of
second star edge connected to the affected leaf gives the rank-three
coefficient shown. Retaining the two star relations that avoid that leaf
gives zero at this order. Constraint placement matters, not just rank.

At fixed mesh and finite $\alpha$, both the proposal rate and
$\lambda_1$ are bounded. The count expansion follows by integrating
$\mathbb E[\lambda_1(X_s)]$; it is not a fitted simulation curve.

## A constraint budget separates direct emission from recycling

Let $K$ be the number of identities, equal to the total number of
nonidentity rotations in this charge sector. Let $C$ count rotations
whose shifts are forced nonzero constants, including but not limited
to units. While reflection faces remain,

$$\boxed{K+C\le r.}$$

Every such identity or constant rotation has a face-boundary covector
$\ell$ satisfying $\ell B=0$, so it occupies the $r$-dimensional
constraint row space. Their boundary covectors are independent: in a
linear combination of a proper subset of face boundaries, an edge next
to an omitted face forces the adjacent coefficient to vanish. Shared
edges propagate this conclusion through each selected component.

Consequently rank one cannot support any forced nonzero rotation in
this sector. At rank two, an existing pair plus a new unit pair would
require $K\ge2,C\ge1$, which is impossible. Rank three is the minimum
for that direct secondary-emission mechanism. This is **not** a claim
that rank two can never emit a unit pair.

There is also an intersection-form consequence. These constant face
boundaries lie in the radical just as identity boundaries do. The
[previous intersection bound](fiber-constraint-intersection.md) sharpens to

$$\sigma\le2\left\lfloor\frac{r-K-C}{2}\right\rfloor.$$

Thus a rank-three state containing two pairs and a forced unit rotation
has zero inherited intersection rank. A constant-curvature output uses
part of the finite correlation budget; it is not free amplification.

## Two constraints suffice if the first pair is recycled

Retain only the identity relation and the hub-star relation attached to
the affected leaf. The original words admit the sequence

$$\text{all }R
\xrightarrow{\text{birth}} ERZ
\xrightarrow{\text{angular step}} ERZ
\xrightarrow{\text{annihilation}}\text{all }R
\xrightarrow{\text{birth}} ERZ_{\pm1}.$$

The angular step leaves a nonzero affine offset. Annihilation removes
the first rotation but need not erase that offset; a subsequent reaction
can read it as an exactly unit-sized mismatch. The final state has
$K=C=1$, saturating the rank-two budget. The discarded-looking generic
rotation parameter remains encoded in the raw reflection connections:
no coordinate or information is projected away by these invertible words.

For the adjacent construction, one actual shared-link word sequence is
$(0,5),(4,15),(0,9),(32,3)$, where each pair denotes root and channel.
For distance two it is $(0,3),(4,15),(0,3),(25,3)$. These sequences prove
reachability, but the production coefficients below sum over all eligible
branches instead of prescribing these sequences as the dynamics.

At rank two, a unit birth cannot occur while a previous pair survives.
From a homogeneous all-$R$ start, fewer than four changing updates cannot
produce one: a first birth enables angular motion, and annihilation must
precede the unit birth. Hence the leading contribution is

$$\mathbb E_xN_1(t)
=\frac{\alpha}{24}(G_0A G_0\lambda_1)(x)t^4+O(t^5).$$

For adjacent first birth, the exact coefficient is
$G_0A G_0\lambda_1=768$, giving $32\alpha t^4$.
For distance two it is $6912$, giving $288\alpha t^4$.
The respective all-first-reaction response histograms are

$$\{0:38,\ 48:4,\ 96:6\},\qquad
\{0:16,\ 48:16,\ 96:32,\ 384:8\}.$$

Here a histogram value is $A G_0\lambda_1$ after that first reaction,
and its multiplicity counts the original channels. Summing each value
times its multiplicity gives the stated coefficient. Elastic and
identity-exchange channels cannot bypass the constraint budget; diagonal
generator terms vanish at this first nonzero order.

## What this changes, and the remaining question

There is now an explicit route from inherited correlations and the
existing adjacency-aware updates to forced small curvature, including
an exact minimum of two constraints for a unit pair in the generic
reflection-containing sector. The mechanism can persist through a
temporary absence of rotation faces as affine memory. Net reaction
suppression does not rule it out.

What is still missing is a derivation of how often these correlations
are created, revisited, and destroyed in the unprepared finite system,
and whether the unit outputs accumulate or simply disappear. A short-time
coefficient is neither a persistent phase nor a molecule. The next
mathematical target is the balance between correlation production,
unit-mark emission, and unit-mark loss under the fully released rules.

The subsequent [unprepared-ensemble calculation](fiber-unprepared-curvature-bound.md)
settles an important part of that question: it bounds shrinking-window
occupancy uniformly in time and angular rate in the few-defect scaling,
and proves cancellation of the prepared cubic contribution after the
complete uniform all-reflection average. The circuits above remain
valid, but do not evade that ensemble obstruction.

The [exact calculation](../tools/fiber_unit_curvature_source.py) and
[saved coefficients and symbolic preparations](../data/fiber-unit-curvature-source.json)
enumerate 1,344 first-reaction channels across fourteen related
32-face preparations. The angular-source identity is also evaluated
directly from all original angular words, and every enabled forward
layout at the resulting unit sources has its mark computed symbolically.
No CI, test infrastructure, viewer, or update rule was changed.
