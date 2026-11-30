# Minimal growth: exact boundary sewing and observed handle proliferation

The [shared-incidence calculation](rewrite-shared-incidence.md) showed
that reassociation alone cannot increase incidence cycle rank. This note
examines a declared class of **new growth rules**, rather than silently
changing that rule or selecting an output for its physical appearance.
The local catalogue is complete within its assumptions. It also gives
an exact boundary formula for topology changes and a finite growth
experiment with all connected rules.

The result is not a physical gauge theory. It distinguishes growth
that preserves a ribbon topology from growth that changes it, and
shows why simply increasing the graph size is insufficient.

## What is being enumerated, and what is assumed

Replace one ordered triple $(x,a,b)$ by a connected multiset of ternary
relationships. Keep each boundary atom exactly once and in its original
port type: $x$ in a parent port, $a,b$ in child ports. Every fresh atom
occurs exactly twice. Fresh names and relationship order carry no
meaning, while boundary identities and the three port positions do.

These assumptions retain the degree-two incidence regime that admits
the ribbon diagnostic. They are not a classification of every Wolfram
rule: changing arity, duplicating old ports, allowing singly used fresh
atoms, or producing disconnected components gives other classes.

If there are $r$ output triples and $k$ fresh atoms, port counting gives

$$3r=3+2k.$$

The smallest strict growth is therefore $r=3,k=3$. Enumerate its nine
slots: choose one of three parent slots for $x$, two distinct child
slots for ordered $a,b$ in $6\cdot5$ ways, then pair the remaining six
slots in 15 ways. Quotient only fresh naming and relationship order.
The 1,350 slot constructions yield 232 output classes, of which 152
are connected. The 80 disconnected outputs remain listed separately.
The group action is not free on every disconnected output, so simply
dividing the total slot count by six would give an incorrect count.

## The boundary descriptor

Use the cyclic order of each triple and pair the two occurrences of
each fresh atom. Follow the resulting ribbon boundaries through the
patch. Record their cyclic sequences of old boundary labels and the
number $k_0$ of boundary components containing none of those labels.
Equivalently, the boundary return map is a permutation $\tau$ of
$\{x,a,b\}$. This uses the same
[ribbon permutation construction](https://doc.sagemath.org/html/en/reference/discrete_geometry/sage/geometry/ribbon_graph.html)
as the previous note, not a Euclidean embedding.

| Boundary return cycles | Boundary-free components $k_0$ | Connected rules |
| --- | ---: | ---: |
| $(x\ a\ b)$ | 1 | 49 |
| $(x\ b\ a)$ | 1 | 49 |
| $(x\ a)(b)$ | 0 | 20 |
| $(x\ b)(a)$ | 0 | 20 |
| $(x)(a\ b)$ | 0 | 14 |

Every connected patch has two ribbon boundary components in total.
Its underlying graph has cycle rank one. Only the first row has the
same external cyclic return as the original triple; call these 49
rules **boundary-transparent**. This term refers to topology, not to
physical transparency or equality of all future observations.

For example, the following two outputs differ only in their boundary
assignment and have the same fresh incidence counts:

$$\{(x,a,u),(u,v,w),(v,b,w)\},$$

$$\{(x,b,u),(u,v,w),(v,a,w)\}.$$

The first is boundary-transparent. The second reverses the three-port
cycle and can add or remove a handle depending on its surroundings.

## Exact sewing law: a small descriptor of a global effect

Cut the original triple out of a resolved ribbon graph. Starting at
each exposed port, follow the outside ribbon boundary until another
exposed port is reached. This defines a context permutation
$\eta\in S_3$. It can encode paths extending far from the updated
triple; it is not merely the triple's immediate neighborhood.

Let $c(\rho)$ count permutation cycles and let
$\tau_0=(x\ a\ b)$ be the original local return. Boundary components
entirely outside the patch cancel in the comparison. With composition
meaning "right factor first", the exact change is

$$\boxed{\Delta F=k_0+c(\tau\eta)-c(\tau_0\eta).}$$

Growth adds two relationship vertices and three paired-atom edges to
the connected dual ribbon graph. Its incidence cycle rank rises by
one. From its Euler characteristic,

$$\boxed{\Delta g=\frac{1-\Delta F}{2}.}$$

This formula determines the genus effect in any resolved surrounding
graph, including cases where two of the old ports belong to the same
atom. The boundary **darts** remain distinct in that case.

It proves that all 49 boundary-transparent rules preserve genus in
every context and add one ribbon boundary component. Every other rule
fails to preserve genus in some context; the planar theta example
already witnesses failure for all of them. No proposed force or
continuum evolution enters this calculation.

The global nature of genus does not make this action at a distance:
one local surgery changes a global topological invariant. The formula
does not establish quantum entanglement or a nonlocal interaction.

## Exact drift and a failure of topology-only closure

For a controlled ensemble, choose uniformly among the 152 distinct
connected rules at each growth event. This is a specified distribution
over rule classes, not a uniquely justified measure over all possible
microscopic laws. Averaging the sewing law gives:

| Outside return $\eta$ | Mean genus change per event |
| --- | ---: |
| identity | $0$ |
| $(a\ b)$ | $5/19$ |
| $(x\ a)$ | $17/76$ |
| $(x\ a\ b)$ | $-49/152$ |
| $(x\ b\ a)$ | $103/152$ |
| $(x\ b)$ | $17/76$ |

Writing these six values as $\mu(\eta)$, a unit growth clock on every
relationship gives the exact full-state generator identity

$$\boxed{(Gg)(S)=\sum_{v\in\text{relationships}(S)}\mu(\eta_v).}$$

This is not an autonomous equation for genus. Two genus-zero,
two-relationship states give different drifts:

$$\{(0,1,2),(1,0,2)\}:\quad Gg=103/76,$$

$$\{(0,1,0),(1,2,2)\}:\quad Gg=37/76.$$

Consequently even $(g,E)$ is not a Markov projection. A reduced
description needs more boundary-connectivity information. The formula
provides an exact observable for detecting the topology-changing
effects, rather than guessing them from vertex counts or a drawing.

## Growth actually run, without imposing a target genus

The experiment uses pure growth: each relationship has rate one and
chooses an output uniformly from the declared rule bank. Each event
consumes one relationship and produces three with genuinely fresh
internal atoms. There are no reassociation or inverse events in this
experiment; combining them would define another dynamics.

There are 128 independent runs from each of a planar and a genus-one
theta seed, grown from two to 2,048 relationships. A separate control
uses only the 49 boundary-transparent rules, with 32 runs per seed.
This control deliberately imposes the topological boundary condition;
its genus conservation must not be described as spontaneous selection.

For uniform choice among all connected rules, the measured genus per
relationship is:

| Relationships | Initially planar | Initially genus one |
| ---: | ---: | ---: |
| 128 | $0.0900\pm0.0016$ | $0.0920\pm0.0015$ |
| 512 | $0.08827\pm0.00071$ | $0.08994\pm0.00079$ |
| 2048 | $0.08718\pm0.00039$ | $0.08727\pm0.00040$ |

Errors are one standard error across independent runs. At the largest
size this is $178.55\pm0.80$ and $178.72\pm0.82$ handles respectively.
The exact conditional mean next-event genus increments, evaluated on
those endpoints, average $0.17249\pm0.00090$ and
$0.17316\pm0.00100$. They remain positive.

These sizes show handle proliferation and similar final genus densities
from the two seeds; they do not prove an asymptotic density or a
universality class. The controls retain genus zero and one exactly,
as the sewing theorem requires. Neither experiment establishes a
manifold-like metric scaling or three spatial dimensions.

Across all four ensembles, 327,360 growth events were executed. Saved
data include every run's seed, checkpoint topology, boundary-return
histogram, and event time, plus one final raw graph per ensemble. They
do not contain every event history. With the chosen clock,
$\mathbb E E(t)=2e^{2t}$; this is scheduler time, not derived physical
cosmological expansion. Comparisons above are at fixed graph size.

## Port imbalance is forced bookkeeping, not an electric charge

Keeping each old port type preserves its previous atom imbalance, but
the fresh atoms must supply total imbalance $-2$. Among the connected
rules, 116 create imbalances $(-2,0,0)$ and 36 create
$(-2,-2,+2)$. Of the boundary-transparent subset, the counts are 39
and 10. Growth by neutral paired atoms alone is impossible within this
port convention.

More generally, every ternary state satisfies $\sum_vq_v=-E$.
In a closed degree-two state, $q_v\in\{-2,0,+2\}$, so
$N_{-2}-N_{+2}=E/2$. At least one-third of its $3E/2$ atoms have nonzero
imbalance. These are extensive structural counts, not rare charged
particles. Calling them electric charge would require additional
justification and a coupling law that is absent here.

## What this changes in the research direction

There is now a complete local growth catalogue and an exact interface
calculus connecting microscopic choices to global topology. The
unrestricted-counting experiment does not maintain a fixed simple
topology; the genus-preserving control does so because of an explicit
boundary condition. A successful physical model must explain its rule
selection or regime, not conceal that distinction.

A useful next mathematical question is whether boundary-connectivity
descriptors admit an exact reduced dynamics in restricted rule families.
Boundary-transparent growth leaves the return connections at surviving
outside relationships unchanged, suggesting a tractable replacement
process for the six local context types. That reduction should be
derived before claiming any continuum field equation. Reassociation,
internal transport, and growth must ultimately be analyzed together;
the present pure-growth model does not yet provide that coupled theory.

The follow-up [boundary branching calculation](rewrite-boundary-branching.md)
now derives that six-type generator exactly, including finite-size moments
and a limiting composition. It also gives explicit counterexamples:
the closed count observer loses conserved genus, and its closure fails
when the full growth catalogue is enabled.

[Complete rule catalogue and sewing calculation](../tools/rewrite_growth_classification.py) ·
[Catalogue data](../data/rewrite-growth-classification.json) ·
[Raw growth experiment](../tools/rewrite_growth_topology.py) ·
[Growth measurements and representative raw graphs](../data/rewrite-growth-topology.json).
