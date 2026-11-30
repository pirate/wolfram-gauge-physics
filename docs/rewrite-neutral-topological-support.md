# Topological information can leave and return to neutral support

A disappearing neutral core need not lose its topological class. Here an
actual growth event moves the seed's nonzero capped-homology class outside
the neutral subgraph, and two subsequent allowed flips return the **same
transported class** to a new neutral core. We also derive an intrinsic
rank diagnostic that applies to large raw graphs without choosing a
particular cycle mark.

This concerns classical integral topology and the previously constructed
cycle fiber. No electric charge, energy, metric, amplitude, or physical
gauge group is assigned.

## An intrinsic support rank

Let \(G\) be the paired ribbon graph, \(N\) its neutral subgraph, and
\(\Sigma\) its ribbon thickening with every boundary component capped.
Define

```math
r_N=\operatorname{rank}\operatorname{im}
\left[H_1(N;\mathbb Z)\longrightarrow H_1(\Sigma;\mathbb Z)\right].
```

This asks how much of the surface's homology has a representative entirely
on neutral edges. Unlike total neutral-cycle count \(K\), it excludes
cycles that are merely boundaries. Unlike an ancestry mark, it is a property
of the current raw graph.

There is a direct combinatorial formula. Construct the ribbon dual graph,
retaining all face vertices but only dual edges crossing **protected**
(parent-parent or child-child) primal edges. Let its component count be
\(c_P^*\), and let \(c\) be the primal graph's component count. Then

```math
\boxed{r_N=K-c_P^*+c}.
```

To prove it, let \(B\) be the face-boundary matrix and \(B_P\) its
restriction to protected-edge rows. The neutral cycle space has dimension
\(K\). A face-boundary combination lies entirely on neutral edges
exactly when its coefficients are in \(\ker B_P\). With \(F\) faces,
\(\operatorname{rank}B_P=F-c_P^*\), because it is the incidence matrix
of that protected-edge dual graph. The full face-boundary map has kernel
dimension \(c\). Therefore

```math
\dim\bigl(\operatorname{im}B\cap H_1(N)\bigr)=c_P^*-c,
```

and quotienting the neutral cycle space gives the formula. Face tracing
and component counting suffice; a dense homology basis is unnecessary.
The implementation agrees with exact cycle-and-face matrix calculations
on all 98 transparent seed growths and the explicit examples below.

### A structural limit on neutral-only descriptions

The neutral cycles are pairwise vertex-disjoint simple curves in the
surface. Their homology classes consequently have zero pairwise
intersection: their span is isotropic. For total ribbon genus \(g\),

```math
\boxed{0\leq r_N\leq g},
\qquad \operatorname{rank}H_1(\Sigma)=2g.
```

Thus neutral cycles alone cannot span the full symplectic cycle fiber
when \(g>0\). In the present genus-one runs, they supply at most one
of its two independent directions. This is an all-size geometric
restriction, not a failure that a larger graph renderer could fix.

## Growth can only decrease this support rank

Transparent growth gives both a neutral-graph collapse map and an
isomorphism on capped ribbon homology. The inclusion maps commute with
that collapse. Hence the new neutral image, transported to the old capped
fiber, is a subspace of the old neutral image:

```math
p_*\operatorname{im}H_1(N_{\rm new})
\subseteq\operatorname{im}H_1(N_{\rm old}),
\qquad r_N^{\rm new}\leq r_N^{\rm old}.
```

Fresh internal neutral cycles collapse to zero; the capped collapse is
an isomorphism, so those fresh cycles are capped-trivial. Neutral
reassociations preserve the neutral-cycle image under their induced
transport. Parent-parent flips leave all neutral annular cores untouched
and likewise preserve its rank. Of the current move types, child-child
flips are therefore necessary to increase neutral topological support.
They can convert topology previously represented outside the neutral
subgraph into a neutral cycle, without creating new surface homology.

## An executable departure and return of the same class

Start from

```text
[(0,1,2), (1,2,0)]
```

Its neutral cycle has chain coordinates \((1,-1,0)\) in atom order
\((0,1,2)\), and nonzero capped coordinates \((-1,0)\).
Apply existing transparent rule 83 at the first row. The actual result,
using the growth routine's remaining-row-first ordering, is

```text
[(1,2,0), (0,3,2), (4,1,3), (5,4,5)]
```

The capped collapse matrix is

```math
P=\begin{pmatrix}0&1\\-1&0\end{pmatrix},\qquad \det P=1.
```

The old class has transported representative
\((-1,1,0,-1,0,0)\) in target atom order \((0,1,2,3,4,5)\).
Its exact chain projection is the old \((1,-1,0)\). Atom 3 is a
child-child edge, so the representative is no longer wholly neutral.
The target's sole neutral core is the self-loop at atom 5, whose capped
class is \((0,0)\). Thus \(K\) stays one while \(r_N\) drops from
one to zero.

Now normalize atom names, retaining row order, and execute:

| State | Raw triples | \(r_N\) |
|---|---|---:|
| After growth, renamed | `(0,1,2), (2,3,1), (4,0,3), (5,4,5)` | 0 |
| Neutral flip on rows 0,1 at slot 2; renamed | `(0,1,2), (1,2,3), (4,0,3), (5,4,5)` | 0 |
| Child-child flip on rows 1,2 at slot 2; renamed | `(0,1,2), (1,3,0), (4,3,2), (5,4,5)` | 1 |

These two flips form a shortest return to positive neutral support from
the growth output. Transporting the original cycle through their actual
surviving-dart maps yields final representative
\((1,-1,0,0,0,0)\), with capped coordinates \((-1,0)\).
The new neutral core on rows 0 and 1 has **exactly that same class**;
the surviving self-loop on row 3 remains capped-trivial.

The old neutral lineage ended, but the topological class persisted and
acquired a new neutral representative. This is not a closed raw history:
the final graph differs from the seed. Nor does survival of a transported
integer class make it an electric charge or provide dynamical feedback.

## Typical graphs contain many loops but little neutral handle support

Apply the rank diagnostic to all 72 unselected graphs from the
[growth-and-core study](rewrite-growing-cycle-transport.md), with no
selection based on their future dynamics. Every graph has genus one and
full capped rank two:

| Relationships | Graphs with \(r_N=0\) | Graphs with \(r_N=1\) | Range of total neutral-cycle counts |
|---:|---:|---:|---:|
| 32 | 15/24 | 9/24 | 2–10 |
| 128 | 22/24 | 2/24 | 20–33 |
| 512 | 22/24 | 2/24 | 89–122 |

Most larger sampled graphs have many neutral loops but no nonzero capped
class supported on them. Their two-dimensional capped fiber has not
disappeared; it requires edges outside the neutral subgraph. These finite
fractions do not establish an asymptotic limit or an equilibrium law.

The next meaningful localization question is therefore about representatives
of **nontrivial capped classes in the full graph**, including protected
edges—not just the lifespan or count of neutral cores. A persistent class
alone is also insufficient: the topology was fixed by the chosen rule
bank, and persistence must not be confused with a derived particle.

Calculation: [rewrite_neutral_topological_support.py](../tools/rewrite_neutral_topological_support.py).
Ranks, exact matrix comparisons, and full transport certificate:
[rewrite-neutral-topological-support.json](../data/rewrite-neutral-topological-support.json).
