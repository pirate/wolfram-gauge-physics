# Beyond trees: topology resolution and nonconstant pointed fibers

The same fresh-node reassociation rule, applied without the tree grammar,
has a completely explored eight-state example. A double ternary self-loop
resolves into either a genus-zero or a genus-one ribbon structure. The
topology is then preserved by further permitted updates. Its pointed
fibers need not have constant cardinality, and raw match multiplicities
give nonuniform probabilities on isomorphism classes.

This is a finite combinatorial result, not evidence of a spacetime
dimension, quantum branching, electric charge, or a particle. In
particular, the initial seed already has incidence cycles. The rule
cannot increase their number.

## Exact semantics outside the tree grammar

States are multisets of ordered triples, modulo atom renaming. Repeated
triples remain distinct relationship occurrences. Retain the two rules

$$\{(x,y,c),(y,a,b)\}\to\{(x,a,w),(w,b,c)\},$$

$$\{(x,a,y),(y,b,c)\}\to\{(x,w,c),(w,a,b)\},$$

with $w$ fresh. A match consumes two distinct relationship occurrences.
Different pattern variables may have the same value; no injectivity
restriction or tree condition is imposed. Only the two matched
relationships are consumed. Any other occurrence of an old atom remains.
The [relations-and-fresh-elements formulation](https://www.wolframphysics.org/technical-introduction/the-updating-process-in-our-models/updating-events-and-causal-dependence/)
is important here: it is not a command to delete an old atom and all
its incident context.

The earlier tree experiments are the restriction where the eliminated
atom has exactly its two indicated occurrences. They did not distinguish
this rule from an in-place rotation. Outside that restriction the two
are different rules. In particular, applying the opposite fresh-node
rule need not undo a shared-node event: it cannot reattach the old
context by identifying a fresh atom with an existing one.

The stochastic experiment assigns rate one to every raw match, including
parallel matches with isomorphic outcomes. This scheduler is an explicit
assumption. The entire reachable state graph is also retained, so the
structural results do not depend on sampling one history.

## Conservation and monotonicity derived from the rule

For an atom $v$, let $p_v$ count parent-port occurrences, $c_v$ count
the other two ports, $d_v=p_v+c_v$, and define its **port imbalance**

$$q_v=p_v-c_v.$$

Every event removes one parent and one child occurrence of $y$, then
creates $w$ with one of each. Other pattern roles keep their port type,
even when variable values coincide. Thus

$$\boxed{(p_y,c_y)\mapsto(p_y-1,c_y-1),\qquad
(p_w,c_w)=(1,1).}$$

Every surviving atom keeps its $q_v$. Only a zero-imbalance atom can
disappear, and every new atom has zero imbalance. Consequently the
multiset of **nonzero** imbalances is conserved exactly. The name
"imbalance" is intentional: this is not a derived electromagnetic
charge or its coupling to a field.

If $d_y=2$, the old atom disappears and is replaced. If $d_y>2$, it
survives and the number of active atoms increases by one. Call the
latter a fission event; surviving occurrences can be in the context or
in other identified pattern roles. All other incidence degrees stay
unchanged. In particular

$$J=\sum_v\left\lfloor\frac{d_v-1}{2}\right\rfloor$$

decreases by exactly one at every fission and is unchanged otherwise.
A sharper port-sensitive budget is

$$D=\sum_v\big(\min(p_v,c_v)-1_{q_v=0}\big).$$

Active atoms have positive degree, so this expression is nonnegative.
It too decreases by exactly one per fission. If $Z$ counts zero-imbalance
atoms and $E$ counts relationships, then

$$D+Z=\frac{3E-\sum_v|q_v|}{2}.$$

Therefore at most $D(0)$ fissions can occur. This does not prove that
all available budget is eventually used: a state can lack the required
two-relationship match.

### Incidence cycles cannot be created

Use the bipartite incidence **multigraph**, with one vertex per atom,
one per relationship occurrence, and one edge per port. Repeated ports
are parallel incidence edges, not collapsed edges. If $V$ is the atom
count and $C$ is the component count, its cycle rank is

$$\beta=3E-(V+E)+C=2E-V+C.$$

The rule preserves $E$. A nonfission move preserves $V,C$. A fission
increases $V$ by one and either preserves $C$ or increases it by one:
the retained patch remains connected, while the residual old atom and
its attached context can at most split off one extra component. Hence

$$\boxed{\Delta\beta\in\{0,-1\},\qquad\beta(t)\le\beta(0).}$$

If $O$ counts odd-degree atoms, it is conserved, and

$$\beta=\frac{E-O}{2}+J+C.$$

This explains both limits of the rule. It cannot grow cycles from an
incidence tree; but a closed even-degree seed can retain unavoidable
cycles after its excess incidence has been resolved. The earlier tree
results therefore cannot be extrapolated to a spontaneously generated
mesh with new loops.

## A ribbon structure determined by resolved ports

When every atom has degree two, pair its two port occurrences. Each
ternary relationship becomes a trivalent vertex, with cyclic order
given by its ordered ports $(0,1,2)$. These data define an orientable
ribbon graph without selecting coordinates or a genus. This is the
standard [permutation construction of ribbon graphs](https://doc.sagemath.org/html/en/reference/discrete_geometry/sage/geometry/ribbon_graph.html).

Let $\sigma$ rotate the three ports at each relationship and $\alpha$
pair equal-atom occurrences. The number of boundary components is
$F=\#\operatorname{cycles}(\sigma\alpha)$. The ribbon graph has
$E$ vertices, $3E/2$ edges, and $C$ connected components. Its total
orientable thickening genus is

$$\boxed{g=C+\frac E4-\frac F2.}$$

The thickened graph is a surface **with boundary**. Its construction
does not make the evolving hypergraph a two-dimensional spatial mesh,
and no disk-filling dynamics has been added.

In this degree-two sector, a permitted event is a ribbon-preserving
edge rotation. Both local patches have the same external cyclic order
$(x,a,b,c)$. This remains true if external port values are identified.
The move thus preserves boundary cycles and genus. It is a restriction
of the familiar fatgraph/Whitehead move construction, not a new theorem
about all surface flips; see [Bene](https://arxiv.org/abs/0904.4067).

## Complete resolution of the minimal shared seed

Start with two distinct occurrences of $(0,0,0)$. The initial atom has
$(p,c)=(2,4)$, imbalance $-2$, and $D=2$. Initially $\beta=4$;
there is no degree-two pairing and the ribbon diagnostic is undefined.

The complete quotient has eight states and 18 raw match events. These
are all states, not a depth-truncated sample:

| ID | Ordered relationships | Role in the reachable graph |
| ---: | --- | --- |
| 0 | $(0,0,0),(0,0,0)$ | Initial shared seed |
| 1 | $(0,0,1),(1,0,0)$ | One fission completed |
| 2 | $(0,1,0),(1,0,0)$ | One fission completed |
| 3 | $(0,1,2),(1,2,0)$ | Genus one, one boundary |
| 4 | $(0,1,0),(1,2,2)$ | Genus zero, three boundaries |
| 5 | $(0,0,1),(1,2,2)$ | Genus zero, three boundaries |
| 6 | $(0,1,2),(2,1,0)$ | Genus zero, three boundaries |
| 7 | $(0,1,2),(1,0,2)$ | Genus zero, three boundaries |

The nonzero transition rates are

$$0\xrightarrow{2}1,\quad0\xrightarrow{2}2,\quad
1\mathrel{\mathop{\rightleftarrows}^{1}_{1}}2,$$

$$1\xrightarrow{1}3,\quad1\xrightarrow{1}4,\quad
2\xrightarrow{1}3,\quad2\xrightarrow{1}5,$$

$$4\xrightarrow{1}6,\quad6\xrightarrow{2}4,\quad
5\xrightarrow{1}7,\quad7\xrightarrow{2}5.$$

State 3 also has two raw self-events. Its unlabelled shape is stationary,
but relationships and neutral atoms continue to be rewritten.

The closed classes are $\{3\}$, $\{4,6\}$, and $\{5,7\}$, reached
with probabilities $1/2,1/4,1/4$ respectively. Thus

$$\boxed{\Pr(g=1)=\frac12,\qquad\Pr(g=0)=\frac12.}$$

The two genus-zero classes remain distinct under the ordered-port rules;
genus and the imbalance multiset are not a complete classification of
reachable components.

The initial fission has total rate four. From either intermediate
state, the final fission has total rate two, regardless of intervening
$1\leftrightarrow2$ moves. Therefore the resolution time is a sum of
independent exponentials of rates four and two:

$$\boxed{\mathbb E\tau=\frac34,\qquad
\Pr(\tau\le t)=(1-e^{-2t})^2.}$$

These are exact classical probabilities for the chosen scheduler, not
amplitudes. Both outcomes have incidence cycle rank two. A handle is
one possible resolution of pre-existing singular connectivity—not the
creation of cycles from an acyclic vacuum. The original imbalance
$-2$ atom can never disappear, so this is also not an example of
complete microscopic replacement.

## The pointed quotient is not a fixed-size fiber bundle

Mark one currently neutral atom, then identify pointed graphs only
when a port-preserving graph isomorphism carries one mark to the other.
Over an unpointed state $T$, this gives

$$F_T=\{\text{neutral atoms in }T\}/\operatorname{Aut}_{\rm ports}(T).$$

In either genus-zero closed class, the asymmetric state has two
inequivalent pointings and the symmetric state has only one. The latter
has a two-element vertex automorphism group exchanging its neutral
atoms. The pointed graph is a three-vertex path: its middle state lies
over the symmetric graph, its two endpoints over the asymmetric graph.
All four directed path transitions have rate one.

Thus the coarse fibers have sizes two and one. Transport on these
isomorphism classes cannot be a family of bijections or an ordinary
covering of the base graph. Keeping objects, event maps, and their
automorphisms retains the missing information; arbitrarily choosing
one of the symmetric positions would not resolve the ambiguity.

For the genus-one state, the vertex automorphism group is trivial and
there are two inequivalent pointings. Each of its two raw self-events
swaps them. Its pointed chain has rate two each way and gap four.
This derived two-element history action is not a supplied physical
gauge group. In the planar case the pointed gap is one, versus three
for the unpointed two-state chain; the extra mode is again a passive
observer mode, not a material object.

### Why uniform state counting is wrong here

In a genus-zero class, the asymmetric graph transitions to the symmetric
one at rate one; the reverse total rate is two. The stationary weights
are therefore $2/3$ and $1/3$, not $1/2$ each. They agree with

$$\pi(T)\propto\frac1{|\operatorname{Aut}_{\rm ports}(T)|}.$$

In the degree-two sector this follows by temporarily labeling the fixed
atom set and replacing the removed degree-two name by the fresh name's
role. The two local directions are inverse match events on that labeled
state space. Uniform labeled counting pushes down with orbit size
$V!/|\operatorname{Aut}_{\rm ports}(T)|$. No such reversible stationary
argument applies across the earlier fissions, which increase $V$.
The automorphisms here act on atoms and preserve the relationship
multiset and port order; permutations of identical relationship
occurrences are not additional atom automorphisms.

## Consequence for the next mathematical step

This supplies a non-tree example where topology selection, symmetry
stabilizers, event multiplicities, and variable pointed fibers all come
from the same raw rule. It also identifies what that rule cannot do:
it has a finite fission budget, never increases incidence cycle rank,
and creates no new nonzero port imbalances.

A larger spacetime or matter claim cannot follow just by running this
fixed-size rule longer. Growth or different local operations would be
new microscopic assumptions and must be studied explicitly. Any next
fiber construction should preserve the stabilizer and event information
exposed here rather than impose a constant template. Ribbon topology,
finite holonomy, and observer memory remain distinct from a physical
gauge field and molecular binding.

[Exact enumeration and absorption calculation](../tools/rewrite_shared_incidence.py) ·
[All states, raw events, symmetries, and pointed transitions](../data/rewrite-shared-incidence.json).
