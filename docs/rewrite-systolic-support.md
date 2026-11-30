# Exact localization of the full cycle fiber

The full genus-one cycle fiber has short representatives even when no
neutral cycle carries nonzero capped homology. Exact shortest-basis
calculations on the 72 unselected graphs show that its representative
vertex fraction shrinks with size, but its absolute cycle lengths grow.
An all-size construction proves that a shrinking fraction alone cannot
establish a finite-sized object.

Lengths here count raw graph edges. They are intrinsic combinatorial
observables, not physical distances, energies, or a supplied Euclidean
metric. The genus-one topology was fixed by the seed and transparent rule
bank; it was not spontaneously generated in these runs.

## What is minimized

Work in the full paired ribbon graph, with faces capped as in the existing
integral cycle-fiber construction. Let

```math
s(G)=\min\{|C|:[C]\neq0\text{ in }H_1(\Sigma;\mathbb Z)\}
```

be the homological systole, allowing closed walks. A shortest nonzero walk
is simple: if it decomposed at a repeated vertex, at least one shorter
component would have nonzero homology. Its class is primitive on the
orientable surface, hence nonzero modulo two. Therefore the shortest
nonzero mod-two walk also gives this integer systole, not merely a proxy
that misses an even-winding shortest cycle.

To expose the second independent direction, compute shortest closed walks
in each of the three nonzero mod-two classes. The two shortest distinct
classes give successive minima \(s_1,s_2\), with \(s_1=s(G)\).
They provide a lower bound on the summed lengths of any integral homology
basis represented by two closed walks.

### Integral certificates, not an assigned two-state gauge group

A primal spanning tree and disjoint dual spanning tree leave two edges.
The associated fundamental dual cycles give integral edge annotations
\(a(e)\in\mathbb Z^2\). They annihilate all face boundaries and
evaluate to the coordinate vectors on the two remaining primal
fundamental cycles, so they provide integral capped-homology coordinates.

For the finite search, reduce these annotations modulo two and lift each
vertex \(v\) to \((v,h)\), \(h\in(\mathbb Z_2)^2\). An edge changes
\(h\) by its annotation. Breadth-first searches from every \((v,0)\)
find the exact shortest walks returning to \((v,h)\) for each nonzero
\(h\). This uses established
[homology-cover methods of Erickson and Nayyeri](https://jeffe.cs.illinois.edu/pubs/pdf/homcover.pdf),
with a straightforward all-root search rather than their optimized
algorithm. The mod-two labels are a computational search device, not a
new microscopic group or physical interaction.

We retain the **integer** period vectors of the selected walks. In every
one of the 72 graphs their determinant is \(\pm1\). Consequently these
particular pairs are genuine integral bases, and attain the mod-two lower
bound: their total length is globally minimal among integral bases
represented by closed walks. Mod-two independence alone would not have
proved this. Integral coordinates also agree by unimodular changes of
basis with the previous exact matrix construction on all 98 seed growths.

## Results in unselected graphs

Use exactly the existing 24 independently grown graphs at each size; do
not select graphs for a short cycle or favorable geometry. All compatible
flips were enabled during preparation. Uncertainty is one standard error
across graphs.

| Relationships | Shortest nonzero cycle \(s_1\) | Second minimum \(s_2\) | Vertices in the selected optimal basis / all vertices | Graph diameter |
|---:|---:|---:|---:|---:|
| 32 | 4.083 ± 0.390 | 7.833 ± 0.524 | 29.82% ± 1.92% | 12.08 ± 0.39 |
| 128 | 7.125 ± 0.600 | 12.167 ± 0.746 | 12.70% ± 0.71% | 27.96 ± 0.77 |
| 512 | 11.625 ± 1.677 | 24.250 ± 2.447 | 6.14% ± 0.59% | 56.67 ± 2.07 |

Systoles range from 3 to 41 at the largest size, so the distribution is
broad. The mean selected basis uses about 31.46 vertices there. Its union
is a witness carrying the entire rank-two homology, but the chosen union
need not minimize vertex count among tied shortest bases and is not a
uniquely identified material object.

The earlier neutral-only analysis found \(r_N=0\) in 22 of these 24
largest graphs. These full-graph bases resolve the missing support:
nontrivial representatives exist, but generally require protected edges.
The measurements do not establish a bounded absolute length, a scaling
exponent, a physical spatial dimension, or a persistent particle.

## A growth inequality for this intrinsic length

For any single existing transparent growth event,

```math
\boxed{s(G)\leq s(G')\leq s(G)+2}.
```

For the lower bound, collapse the new patch. It preserves the capped
class and deletes fresh edges, so a new nontrivial cycle projects to a
nontrivial closed chain no longer than itself. Some simple component of
that chain must still be nontrivial.

For the upper bound, take an old shortest cycle. If it avoids the consumed
vertex it is unchanged. Otherwise replace its passage through that vertex
by a path through the connected three-vertex output patch. A simple path
between the appropriate boundary vertices uses at most two fresh edges.
The capped class is the unique transported old class, hence remains
nonzero. In particular, growth outside any one chosen systolic witness
leaves the systole **exactly unchanged**.

With rate-one growth at each of \(R\) vertices, a chosen shortest simple
cycle contains \(s\) vertices. Only those sites can increase the systole,
each by at most two, so

```math
0\leq\mathcal L_gs\leq2s,
\qquad
\boxed{\mathcal L_g(s/R)=\frac{\mathcal L_gs-2s}{R+2}\leq0}.
```

Thus the systolic fraction is a bounded supermartingale under growth alone
with uniform site rates, even though absolute systole never decreases.
This does not force the fraction to tend to zero, and compatible flips
can change its drift. A falling fraction is not, by itself, evidence of
binding or stabilization.

### An exact local response in a sampled graph

For the first unselected 32-row graph, \(s=3\). Its chosen systolic witness
uses rows 0, 6, and 7. Computing every patch on those rows and using the
unchanged-witness argument on the other rows accounts for all 1,568
site/rule choices:

| Systole increment | Choices |
|---:|---:|
| 0 | 1,466 |
| 1 | 72 |
| 2 | 30 |

Therefore \(\mathcal L_gs=132/49\), while
\(\mathcal L_g(s/R)=-81/833\). Direct enumeration of all compatible
flips in this state gives \(\mathcal L_fs=1\), so the full generator
still decreases the fraction, by \(1759/26656\), while increasing
absolute systole. These are conditional generator values for this graph,
not a closed evolution equation for systole alone.

## An all-size counterexample to fractional localization

Existing transparent rule 100 replaces a vertex by a triangle:

```math
(x,a,b)\longmapsto(x,u,v),(u,a,w),(v,w,b).
```

Apply it once at every old vertex in a round, then repeat. These are
constructed reachable histories, not unselected growth or a proposed new
physical law. Each round multiplies vertex count by three. Every old
nontrivial walk lifts by one triangle edge for each old edge, doubling its
length. Conversely a shortest new representative cannot immediately
backtrack along an old edge or waste a contractible triangle loop; its
passages between distinct triangle boundary vertices cost at least one
internal edge per old edge. Collapsing gives the matching lower bound.

Hence every shortest nonzero class length doubles each round. Starting
from the two-row toroidal seed,

```math
R_k=2\,3^k,\qquad s_{1,k}=s_{2,k}=2\,2^k.
```

The union of a two-cycle shortest basis has at most \(4\,2^k\) vertices,
so its fraction is at most \(2(2/3)^k\to0\), despite
\(s_{1,k}\to\infty\). Direct exact calculations give:

| Round | Relationships | Systole | Selected shortest-basis vertex fraction |
|---:|---:|---:|---:|
| 0 | 2 | 2 | 100% |
| 1 | 6 | 4 | 100% |
| 2 | 18 | 8 | 77.78% |
| 3 | 54 | 16 | 55.56% |
| 4 | 162 | 32 | 38.27% |
| 5 | 486 | 64 | 25.93% |

This is an exact obstruction to inferring finite combinatorial size from
a shrinking support fraction. A future physical continuum limit could
involve a derived rescaling of edge lengths, but none has been established
here and one cannot silently supply it to make these curves finite-sized.

## What this changes in the research direction

The full cycle fiber can now be probed through exact, intrinsic shortest
representatives and certified integral bases. This replaces neutral-core
counting with a topologically faithful localization measurement. The next
question is whether localized representatives persist under actual state
updates, with absolute scale and representative changes distinguished
from the permanently imposed genus. Nothing here derives energy, quantum
amplitudes, or molecular binding.

Calculation: [rewrite_systolic_support.py](../tools/rewrite_systolic_support.py).
Integral annotations, shortest-walk witnesses, rooted distances, generator
responses, and constructed histories:
[rewrite-systolic-support.json](../data/rewrite-systolic-support.json).
