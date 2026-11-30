# Accumulating escape barriers around an unchanged active core

Existing boundary-transparent growth can enlarge the surroundings of an
unchanged two-relationship core so that its shortest terminating history
requires four rewrites instead of two. Independent continuations also show
longer finite-horizon lifetimes. This is a finite, deliberately prepared
construction, not spontaneous assembly or a proof of unbounded stability.

## Microscopic setup

Start from the reachable protected state in the
[matched-core calculation](rewrite-core-environment.md):

```text
[(6,1,2), (6,3,1), (4,2,5), (5,4,3)]
```

The last two triples form the tracked neutral core. At each preparation
stage, enumerate all 49 existing boundary-transparent growth patches at
every vertex outside that core. Keep both core triples literally unchanged.
Choose the child with the largest certified shortest exit length, breaking
ties by fewer shortest terminating histories, then enumeration order.

After preparation, disable growth. Every compatible neutral, parent-parent,
and child-child flip has rate one per raw match. An episode terminates when
its neutral core disappears, splits, or merges with another core, using the
same one-to-one overlap convention as the previous persistence calculation.
No energy, force, or additional slow rate is supplied.

The four selected growths, with zero-based row slots and catalogue indices,
are `(0,3)`, `(1,73)`, `(4,5)`, and `(1,83)`. Growth replaces its selected row
with the first output and appends the other two. Full rules, states, and
shortest-history witnesses are in the data file below.

## Exact finite escape orders

Breadth-first enumeration retains row slots and the marked core, identifying
only atom renamings. It aggregates raw-event multiplicities at each shortest
distance. Revisits at a greater distance cannot contribute to a shortest
terminating history: removing the return segment gives a shorter history
with the same marked state and subsequent possibilities.

All 980 candidate growths were resolved exactly within depth four; none
reached the state budget or required an inference from a depth cutoff.
This is exhaustive over each selected parent's immediate growth children,
not over all preparation histories.

| Parent relationships | Growth candidates | Exact exit-order counts |
|---:|---:|---|
| 4 | 98 | 22 at order 1; 76 at order 2 |
| 6 | 196 | 22 at order 1; 165 at order 2; 9 at order 3 |
| 8 | 294 | 22 at order 1; 65 at order 2; 207 at order 3 |
| 10 | 392 | 22 at order 1; 76 at order 2; 282 at order 3; 12 at order 4 |

Let \(d\) be the shortest terminating history length and \(n_d\) its raw
history count. With unit match rates, the survival probability satisfies

```math
S(t)=1-\frac{n_d}{d!}t^d+O(t^{d+1}).
```

Each shortest history contributes the unit-rate time-ordered simplex volume
\(t^d/d!\). Holding-time factors enter only at the next order. This counts
event histories, not unweighted quotient edges.

| Relationships | \(d\) | \(n_d\) | Leading survival loss |
|---:|---:|---:|---|
| 4 | 2 | 2 | \(t^2\) |
| 6 | 2 | 1 | \(t^2/2\) |
| 8 | 3 | 5 | \(5t^3/6\) |
| 10 | 3 | 2 | \(t^3/3\) |
| 12 | 4 | 11 | \(11t^4/24\) |

The extra protection is therefore a change in the first nonzero
short-time loss term, not merely a smaller current hazard. All five
starting states have zero immediate termination hazard.

## Lifetime and active turnover

For each fixed prepared member, run 1,024 independent continuations to
termination or time 10. Errors below are Monte Carlo standard errors across
those continuations, not variation across independently prepared geometries.
The time unit is the inverse raw-match rate, not a physical second.

| Relationships | \(\mathbb E[\min(\tau,10)]\) | \(P(\tau>1)\) | Complete initial-core replacement before termination or time 10 |
|---:|---:|---:|---:|
| 4 | 1.924 ± 0.050 | 0.666 ± 0.015 | 0.847 ± 0.011 |
| 6 | 2.135 ± 0.054 | 0.723 ± 0.014 | 0.875 ± 0.010 |
| 8 | 2.492 ± 0.056 | 0.835 ± 0.012 | 0.918 ± 0.009 |
| 10 | 2.850 ± 0.060 | 0.865 ± 0.011 | 0.951 ± 0.007 |
| 12 | 3.520 ± 0.066 | 0.942 ± 0.007 | 0.968 ± 0.006 |

The four-relationship member has the independently derived exact survival

```math
S_4(t)=e^{-2t}\left[\cosh(\sqrt2t)+\sqrt2\sinh(\sqrt2t)\right],
```

with unrestricted mean 2. Its sample has zero survivors at time 10, whereas
the exact survival there is about 0.00345. Zero observed survivors, and the
corresponding zero empirical standard error, do not mean zero probability.

There is also a structural simplification for this particular core. Write
its triples as

```math
(p,a,q),\qquad(q,p,b).
```

Its two neutral moves replace both relationships while preserving this
form, possibly exchanging row slots and renaming the internal atoms.
Boundary atom \(a\) remains at child slot 1 and \(b\) at child slot 2.
Both parent incidences stay internal. Consequently:

- No outside neutral or parent-parent event can touch the core.
- Its only surviving internal events are the two neutral moves, each at
  rate one. Both replace the entire current core.
- Every admissible boundary child-child flip terminates the episode:
  before that event, the opposite vertex is in a different neutral
  component. No neutral tree can first attach to this core without such
  a terminating event.
- Internal turnover changes neither the exterior state nor the boundary
  slot data determining exterior dynamics and termination rates.

Thus the pre-termination process separates into an exterior killed process
and an independent rate-two internal rewrite clock. If \(T_{\rm ext}\)
is the exterior killed generator, the joint generator has the form

```math
T=T_{\rm ext}\otimes I+I\otimes L_{\rm core}.
```

This is a structural factorization after identifying internal atom names
and row presentation; it does not require enumerating the whole exterior
state space. For the count \(N_H\) of surviving core rewrites before
\(\tau\wedge H\), it gives

```math
N_H\mid\tau\ \sim\operatorname{Poisson}(2\min(\tau,H)),
\qquad
\mathbb E N_H=2\mathbb E\min(\tau,H),
```

and

```math
P(\text{complete initial replacement before }\tau\wedge H)
=1-\mathbb E e^{-2\min(\tau,H)}.
```

This distinguishes persistence with continuing microscopic replacement
from a frozen remnant. It also exposes a limitation: this core's internal
phase supplies no feedback that maintains its protective surroundings.

## What remains open

The construction establishes a finite increase in escape order and measured
restricted lifetime. It establishes neither a growing asymptotic lifetime
scale nor survival ordering at every age. The short-time coefficient alone
cannot establish either: the exterior may have many later escape routes.

The next mathematical target is a repeatable outside-growth construction
with an exact escape-order recurrence and quantitative lifetime bounds.
If barriers saturate or bypasses proliferate, that is an obstruction to
record, not a reason to suppress compatible events. Separately, determine
whether such protective configurations assemble with appreciable frequency
under unselected growth and evolution. Neither result would by itself
derive energetic binding, quantum matter, or a molecule.

Calculation: [rewrite_escape_growth.py](../tools/rewrite_escape_growth.py).
Raw states, witnesses, and continuation data:
[rewrite-escape-growth.json](../data/rewrite-escape-growth.json).
