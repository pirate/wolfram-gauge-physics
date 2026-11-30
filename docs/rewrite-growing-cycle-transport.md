# What ongoing growth does to an ancestral neutral cycle

Keeping growth on introduces an exact, geometry-independent loss channel
for the neutral-cycle observer. Under uniform choice from the 49 existing
transparent patches, a growth event on a cycle vertex loses the old
neutral cycle with probability \(12/49\). This is not merely a change
in its length, and it is not a loss of the surface's topological class.

## A cycle map, rather than fixed-shape tracking

Collapse the three output vertices of a growth patch to the consumed
vertex, keep each surviving old edge, and collapse each fresh internal
edge. Parent-versus-child boundary types are preserved, so this restricts
to a map of the **neutral subgraphs** and hence a homology map

```math
p_*:H_1(N_{\rm new};\mathbb Z)\longrightarrow H_1(N_{\rm old};\mathbb Z).
```

Neutral components are trees or unicyclic graphs. For an old cycle passing
through the replaced vertex, a continuing cycle must traverse its old
incoming child port and old outgoing parent port. Inside the output patch,
follow parent edges from the incoming-port vertex. There is a unique such
path, if one exists. Reaching the parent-boundary vertex gives a unique
new cycle mapping to the old cycle. Reaching a root or internal cycle
instead means the old cycle has no neutral continuation.

New cycles wholly inside the patch map to zero. They are new cycles, not
continuations just because their vertices descend from the consumed row.
This distinguishes genuine continuation from simultaneous destruction
and replacement while allowing the continuing cycle to change length.
The argument also works for an old self-loop: its surviving old loop edge
identifies the nonzero pushforward, even though its only vertex was replaced.

## Exact local classification

Both possible incoming child slots give the same counts:

| Output vertices on the continuing cycle | Patches out of 49 |
|---:|---:|
| No neutral continuation | 12 |
| 1 | 18 |
| 2 | 14 |
| 3 | 5 |

If the old cycle length is \(\ell\) and the patch path has \(q\)
vertices, the new length is \(\ell-1+q\). Independently of this path
classification, 25 patches create no internal neutral cycle and 24 create
one. The joint counts, for either incoming slot, are:

| Old cycle continues? | New internal cycles | Patch count |
|---|---:|---:|
| Yes | 0 | 19 |
| Yes | 1 | 18 |
| No | 0 | 6 |
| No | 1 | 6 |

In particular, six patches destroy the old neutral cycle while creating
a new one: unchanged cycle count does not imply identity preservation.
The local calculation agrees with 2,058 actual contextual substitutions,
including core vertices, off-core vertices, and repeated boundary atoms
at self-loops. These finite cases support the local path proof; they are
not its all-size justification.

## Lifetime and growth-update bounds

With unit growth rate per relationship, an ancestral neutral cycle of
current length \(\ell_t\) has growth-loss intensity

```math
h_g(t)=\frac{12}{49}\ell_t.
```

This holds in arbitrary surroundings, with all compatible flips also
enabled. Neutral reassociations continue the unique neutral cycle; a
child-child merger, split, or disappearance ends the episode as before.
Such additional endings can only shorten its lifetime. Since
\(\ell_t\geq1\) while it exists,

```math
P(\tau>t)\leq e^{-12t/49},\qquad
\boxed{\mathbb E\tau\leq49/12\approx4.0833}.
```

The statement concerns an ancestral **neutral** cycle under ongoing
uniform growth, not physical matter, all possible observers, or a fixed-size
simulation. At growth rate \(\gamma\) per relationship, replace the
bound by \(49/(12\gamma)\). Setting growth to zero removes this channel;
it cannot be silently omitted from a claim about ongoing evolution.

Let \(G\) count successful growth events on the continuing cycle before
termination. At each such attempt, survival probability is \(37/49\),
independently of the current incoming slot. Competing flip endings only
truncate the sequence. Thus

```math
P(G\geq m)\leq(37/49)^m,\qquad \boxed{\mathbb E G\leq37/12}.
```

There is also an exact finite-horizon compensator identity:

```math
\frac{12}{49}\mathbb E\int_0^{\tau\wedge H}\ell_t\,dt
=P(\text{growth ends the cycle by }H).
```

Growth with \(+2\) rows at rate \(R\) is nonexplosive at finite time,
so these statements do not require an artificial population cap.

## Population balance is different from persistence

Let \(K\) be total neutral-cycle count and \(C\) the number of vertices
on those cycles. Growth off a cycle adds its fresh internal cycles;
growth on a cycle may also remove the old one. Therefore

```math
\boxed{\mathcal L_g K=\frac{24R-12C}{49}}.
```

For unit-rate completed flips, the earlier
[cycle-reaction law](rewrite-cycle-reactions.md) adds
\(N_+-N_-\), the counts of eligible cycle-creating and cycle-destroying
child-child matches:

```math
\mathcal L K=\frac{24R-12C}{49}+N_+-N_-.
```

This is an exact generator identity, not a closed mean-field equation:
\(C,N_+,N_-\) still depend on the detailed graph. Growth can replenish
cycle count while rapidly replacing individual cycles. A growing population
of loops must not be confused with stable individual excitations.

## Actual evolution with growth left on

Run 1,024 independent histories from the original two-row seed, tracking
its initial neutral cycle with the collapse map above. Every growth site
and every compatible flip has unit rate; growth rules are uniform. Stop
at cycle termination or time 2, with no population cutoff.

- Mean time-2 restricted lifetime: \(0.962\pm0.020\).
- Survival at time 2: \(0.1279\pm0.0104\).
- Growth directly ends the old neutral cycle in 580 histories; child-child
  cycle reactions end it in 313; 131 are right-censored at time 2.
- Mean successful core growth events: \(1.923\pm0.059\).
- The largest graph reached has 554 relationships.

These are sample estimates, not equality claims for the bounds above.
This seed-ancestral cohort is different from the already-grown core sample
below; their means do not estimate a matched causal effect of switching
growth on.

## What appears in unselected larger graphs?

Independently generate 24 graphs at each of 32, 128, and 512 relationships,
using uniform growth and all compatible flips. Retain every graph. Census
the isolated mixed-turn two-vertex cores studied previously; if any exist,
choose one uniformly using a separate seed, then run eight fixed-size
continuations. The latter are remaining-lifetime diagnostics, not ongoing
growth or birth-cohort lifetimes.

| Relationships | Eligible graphs / 24 | Total target cores | Conditional mean remaining lifetime, capped at 10 |
|---:|---:|---:|---:|
| 32 | 1 | 1 | 3.993; cross-graph uncertainty unavailable |
| 128 | 9 | 11 | 1.287 ± 0.237 |
| 512 | 16 | 24 | 1.888 ± 0.357 |

Errors are across eligible graph-level means, not all continuations treated
as independent environments. Graphs without a target are not replaced.
The observed mean parent-parent counts are 2.917, 12.625, and 52.042,
consistent with the typical growth sectors rather than the special
single-parent-pair chains. The sample does not support a strong growing
lifetime scale for this specific core type. It does not exclude other
protective structures.

## The neutral observer is not the whole fiber

Transparent growth preserves capped ribbon homology. An explicit growth
event breaks the seed's nontrivial neutral cycle while carrying its
nonzero topological class into a cycle using a child-child edge. The sole
remaining neutral loop is a new, capped-trivial boundary cycle.

The [topological-support calculation](rewrite-neutral-topological-support.md)
tracks that same class back into neutral support under two subsequent
allowed flips. This is why the lifetime bound above must not be described
as destruction of a topological charge, let alone physical particle decay.

Exact patch maps and contextual calculations:
[rewrite-growing-cycle-transport.json](../data/rewrite-growing-cycle-transport.json).
Ongoing-growth histories:
[rewrite-growing-core-survival.json](../data/rewrite-growing-core-survival.json).
Unselected graph census and conditional continuations:
[rewrite-typical-cores.json](../data/rewrite-typical-cores.json).
Calculations: [rewrite_growing_cycle_transport.py](../tools/rewrite_growing_cycle_transport.py)
and [rewrite_typical_cores.py](../tools/rewrite_typical_cores.py).
