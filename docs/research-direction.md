# Research direction: unresolved questions from the interview

The objective is to make mathematical progress on the program described in
[Stephen Wolfram's World Science Festival interview](https://www.youtube.com/watch?v=yAJTctpzp5w):
start from discrete relationships and local replacements, then determine
what geometric and physical structures follow. The software is an
experimental instrument for those questions, not the product being developed.

The interview motivates a program; it is not a proof of its proposed
physical correspondences. Results in this repository must identify the
microscopic assumptions and the scope of their conclusions separately.

## Questions, in working order

### 1. Can a rewrite system supply its own internal structure?

Wolfram's [local gauge-invariance proposal](https://www.wolframphysics.org/technical-introduction/potential-relation-to-physics/local-gauge-invariance/)
relates gauge freedom to equivalent local rewrite choices and relates
field-like effects to their subsequent causal consequences.
[InfraGaugeTheory](https://github.com/WolframInstitute/InfraGaugeTheory)
lists obtaining fibers from hypergraph rewriting and natural clustering
into fibers among its goals. This is the missing construction to address,
not an instruction to pick a finite group with desirable properties.

The first tractable target is a completely explored finite example:

1. Specify the raw rewrite rule, seed, event semantics, and exploration bound.
2. Define what a proposed observer retains. This projection is an explicit
   assumption unless independently derived; it cannot be selected afterward
   just to produce a desired group.
3. Identify detailed alternatives over the same retained description.
4. Derive which actual transitions relate them. Record where maps are
   absent, partial, nonunique, or incompatible across overlaps.
5. Separate arbitrary relabelings from alternatives with different future
   invariant consequences. A coarse observer's inability to distinguish
   states does not make those states gauge copies.

For a candidate projection, the set-theoretic fiber is

```math
F_x=p^{-1}(x).
```

That formula does not define fiber adjacency, a group action, or transport.
Each must be supplied by an explicit construction and checked against raw
histories. Candidate transports may be relations rather than bijections;
do not replace them with permutations merely to fit the existing library.

For a deterministic raw update, an exact reduced update exists only if
the proposed reduction is consistent:

```math
p(s)=p(s')\ \Longrightarrow\ p(Ts)=p(Ts').
```

For branching evolution, compare the projected successor structure under
the declared semantics instead. Preserve multiplicities when those are
part of the question. A failure can identify information the observer
must retain; it is not permission to invent a closure law.

**Useful outcome:** a finite construction with explicit projection,
transport, and equivalence conditions; or a counterexample showing why a
particular proposed reduction cannot support them. Neither outcome alone
establishes electromagnetism.

The [binary-reassociation construction](rewrite-derived-tree-fibers.md)
now supplies one such example: actual local relational rewrites generate
a five-state candidate fiber. Protected-patch transport is a flat product,
while boundary-crossing events split one fiber across four coarse outcomes.
An exact first-exit calculation distinguishes all five internal states, so
the fiber's graph symmetries are not automatically gauge redundancies.

The [shared-incidence extension](rewrite-shared-incidence.md) now removes
the tree restriction while retaining the same fresh-node rule. Its
minimal eight-state example resolves into two ribbon genera, with exact
match-weighted absorption probabilities. Port-preserving automorphisms
make the pointed fiber size vary between one and two, so ordinary
fixed-cardinality bundle transport is not adequate on that quotient.
The same calculation proves a non-increasing incidence cycle rank and
a finite fission budget; longer runs of this rule alone cannot supply
unbounded topological growth.

The [minimal growth classification](rewrite-growth-classification.md)
explicitly introduces a new paired-incidence rule class: 152 connected
outputs, with 49 preserving the old cyclic boundary in every context.
An exact boundary sewing law predicts genus changes. Uniform choice
over the full catalogue produces substantial handle proliferation in
growth to 2,048 relationships; the topology-preserving subset is an
explicitly constrained control, not an emergent selection result.

The [cycle-transport derivation](rewrite-homology-transport.md) supplies
integral maps from the actual resolved rewrites. The minimal toroidal
state generates an infinite cyclic shear action, with no invariant
positive-definite norm on its rank-two cycle space. Reassociation also
preserves the abstract quotient obtained by contracting zero-imbalance
edge components. For the 49 boundary-transparent growth rules, patch
collapse induces an isomorphism on homology after quotienting boundary
classes: the extra graph cycle is precisely a new boundary class.
This gives growth-compatible handle-cycle transport, but neither a
derived energy nor physical quantum amplitudes.

The [protected-cohomology calculation](rewrite-protected-cohomology.md)
now derives a reassociation-invariant counting form which grows by
positive rank-one contributions. Its local copy law gives an exact
pure-growth branching process and first-positive-definiteness waiting
time. Once positive, the form and intersection pairing determine a
compatible complex cycle plane, with only finite integral holonomy.
Coupled raw runs reveal suppression of this activation by reassociation;
a four-relationship witness proves the failure of a rank-only closure.
The counting form is an explicit observable, not a derived energy law.

The [full-catalogue transport calculation](rewrite-topology-changing-transport.md)
finds an obstruction even at fixed genus: capped cycles need not have
a single-valued induced transport. Full graph cohomology instead has
injective forward maps, with an explicit boundary-circulation response.
A two-growth witness loses and restores flatness while demonstrating
the information lost by intermediate capping. Including collective
flat combinations of protected edges gives a stronger form whose
kernel is an intrinsically isotropic neutral-cycle subspace, and a
raw square-to-hexagonal cycle-metric example. Neither lattice shape
is a claim about physical Euclidean geometry.

The [realized-holonomy analysis](rewrite-forest-holonomy.md) now
separates those metric symmetries from the raw dynamics: both complete
square and hexagonal reassociation components have identity cycle
holonomy. Neutral components are disks or annuli, so protected-port-fixed
histories yield only commuting annular twists; unmarked returns add
at most a finite extension. A constructed genus-two example realizes
two independent twists. Richer cycle dynamics must therefore involve
a mechanism outside this fixed-attachment reassociation sector, not
simply more nodes or a gauge-group label attached to its lattices.

An [explicit growth-history comparison](rewrite-growth-path-comparison.md)
does escape that sector: two short forward histories reach the same
unmarked graph with noncommuting cycle comparison data generating
\(SL(2,\mathbb Z)\). Their ancestral protected-edge positions differ.
The exact one-growth history set is smaller than its generated group and
is not closed under composition. This gives both a bottom-up mechanism
for noncommuting comparisons and a sharp warning against interpreting
formal group closure as executable dynamics or physical gauge symmetry.

The [ancestral-intersection bound](rewrite-ancestral-intersection.md)
extends the obstruction to every transparent growth depth: a surviving
single-edge measurement bounds the relevant comparison-matrix entry by
one. Three individually flat protected directions can already saturate
the genus-one cycle observer at six relationships, and no further
transparent growth introduces a fourth. The existing full growth
catalogue and its boundary-responsive graph cohomology, not more nodes
in this restricted observer, are the next route to richer cycle dynamics.

The [boundary-locality analysis](rewrite-boundary-nonlocality.md) rules
out another false positive: face circulation can change under an
arbitrarily distant rewrite while a probe's neighborhood is unchanged.
Canonical inherited cohomology also vanishes on every fresh internal
cycle. A physical-field candidate must instead derive intrinsic local
state values and their rewrite dynamics, not infer propagation from
global face reconnection or transported observer coordinates.

The [intrinsic cyclic-port connection](rewrite-port-connection.md)
provides such a local structural observable: cyclic port fibers determine
unique edge lifts, and 114 of the 152 growth patches have nonzero
holonomy on their fresh internal cycle. Its exact reassociation law
depends only on boundary-dart cycle coefficients. A raw growth followed
by four reassociations creates and removes nonflatness. The three-valued
arithmetic follows from the cyclic fiber, while the parent mark remains
extra raw structure; this is not yet physical gauge freedom or a force.

The [port-connection growth sectors](rewrite-port-growth-sectors.md)
give an exact classical growth generator: 19 patches preserve the
connection, 19 act as a vertex-reflection sector, and 114 force internal
nonflatness. At most two vertices of a nonflat connected state can
repair global flatness by reflection. This yields an all-size bound
showing that flat-state occupancy vanishes under uniform pure growth,
plus an explicit two-growth repair and a failure of binary Markov closure.

The [collective port-obstruction calculation](rewrite-port-collective.md)
replaces that binary label by a complete mod-three cycle constraint.
A reachable six-relationship state supports a three-way cancellation
with no single or pair cancellation, realized by three actual growth
events. This is connected to established Heawood/Tait coloring theory,
not claimed as new gauge physics. The events commute, so cancellation
of their global obstruction is not yet a causal interaction. Reference
face constraints also miss 18 nonflat profiles in the toroidal example.

The [parent-section analysis](rewrite-parent-section.md) identifies
information that the connection alone misses: identical loop holonomies
can accompany two or zero eligible reassociations. On loopless graphs,
inactive parent assignments are perfect matchings. Parent incidence gives
exact activity drifts and proves that positive reassociation activity is
forward invariant. The growth-only first moments close, while inactive
matching controls have an exact activation-time law. These are event
kinetics, not an identification of the parent section with physical matter.

The [neutral-annulus kinetics](rewrite-annular-kinetics.md) resolves
the reassociation contribution into two local motifs and gives an exact
stationary law for a one-sided annular component. Its core-length
distribution tends to \(2^{-k}\), with mean approaching two, while
the remaining vertices occupy attached trees. Core length alone fails
Markov closure because branch shapes change expansion rates. The result
is a conditional fixed-component equilibrium, not an assumed stationary
measure for growth or evidence of an energetically bound particle.

The [growth-and-relaxation calculation](rewrite-annular-growth.md)
shows why that qualification affects the dynamics: in an exact nine-state
stationary source ensemble, full-catalogue growth increases the expected
loop count, but growth followed by relaxation decreases it. The
level-to-level law contains a resolvent for reassociation before the next
growth. Post-growth snapshots need not be equilibrated even in the
infinitely fast finite-size limit; discarding the relaxation correction
can give the wrong sign of an effective drift.

The [component-coupling analysis](rewrite-component-coupling.md) exposes
a more basic limit: the existing growth and reassociation rules never
recombine separated neutral components, and their conditional local
dynamics are autonomous. A complete two-vertex, port-type-preserving disk
classification identifies the missing protected-edge flips. One candidate
flip merges two neutral annuli and reaches a flat connection sector that
the old fixed-size dynamics cannot reach. This motivates studying the
completed local class before further large sweeps of the restricted bank;
it does not supply a physical force or select the new moves' rates.

The [completed-transport calculation](rewrite-completed-transport.md)
shows that adding only the same-slot child–child flip already changes
the based cycle transport from an infinite cyclic group to
\(SL(2,\mathbb Z)\). A six-state component, reached by one existing
growth, contains explicit closed histories for both elementary shears;
their words are executable, unlike unrestricted words in a group of
growth-path comparisons. The same result excludes a nonzero invariant
symmetric quadratic form on this cycle fiber. This is ancestry-sensitive
topological transport, not yet a raw dynamical gauge field or quantum norm.

The [raw cycle-reaction calculation](rewrite-cycle-reactions.md) supplies
an all-size merger/splitting criterion for the child–child move and an
exact four-state Markov quotient of the six-state example. Tree geometry
produces a derived nonexponential return law, while cycle count and
component sizes alone fail closure. At equal event rates the annulus
survives only one internal replacement on average, excluding this small
example as a robust particle candidate. A larger-size persistence search
must keep the microscopic rate ratios fixed rather than install stability
by slowing the destructive move.

The [equal-rate persistence experiment](rewrite-cycle-persistence.md)
follows 2,619 prospectively selected cycle episodes at 32, 128, and 512
relationships. Some survive full replacement of their birth relationships;
a replayed example undergoes 58 core-touching rewrites, 41 while its
immediate termination hazard is zero. This identifies intermittent
geometric protection without slowing destructive events. Typical capped
lifetimes remain short, however, and the size comparison does not establish
particle-like stability. The next causal question is whether changing
the surrounding branch/contact geometry changes a fixed core's survival.

The [matched-core environmental intervention](rewrite-core-environment.md)
answers that causal question exactly in a small reachable example. One
allowed outside-core rewrite leaves both core triples unchanged but
doubles mean lifetime, with every event rate still one. The exposed and
protected environments form an exact two-state survival process; protection
also raises the probability of complete birth-core replacement before
termination from \(4/7\) to \(6/7\). This is derived kinetic protection,
not an energetic binding law, and it does not yet establish increasing
lifetimes in larger systems.

The [larger environmental response study](rewrite-environment-response.md)
finds positive estimated remaining-lifetime effects in eleven eligible
matched contexts, without choosing contexts by their future survival.
An additional exact example leaves the core and its neighboring triple
unchanged, with zero immediate hazard in both arms, but raises the minimum
escape sequence from two events to three. Predicting protection therefore
requires transition information beyond current hazard. Neither result yet
establishes a growing lifetime scale or energetic binding.

The [outside-growth escape construction](rewrite-escape-growth.md) now
keeps one active two-relationship core unchanged while growing its
surroundings from four to twelve relationships. Exact shortest termination
lengths increase from two to four; independent continuations show increasing
restricted lifetimes. Internal replacement remains a rate-two process,
so protection does not work by freezing the core. This is a deliberately
prepared finite family, not spontaneous assembly or an asymptotic stability
result. The next question is whether protection admits a repeatable growth
construction with lifetime bounds, rather than only a larger short-time
escape order.

The [repeatable chain construction](rewrite-escape-spines.md) identifies
a concrete obstruction: a context-independent six-event local bypass caps
the minimum escape order at six, however long these chains become. A
size-independent positive early-exit probability follows from the same
witness. Nevertheless, full raw continuations show increasing restricted
lifetimes through 260 relationships. This separates short-time barrier
order from typical persistence and redirects the analysis toward the
competing activation routes and their probabilities. It does not establish
spontaneous protection or particle-like stability.

The [activation-time decomposition](rewrite-spine-activation.md) finds
that about 87% of this family's measured mean lifetime increase is the
wait for first exposure, with a smaller recurrent-protection contribution.
For kill-accessible finite classes of this isolated core type, the raw
rules imply mean positive-hazard occupation between one-half and one time
unit and at most three exposure episodes on average. A separate locked
genus-zero component illustrates why accessibility is an essential
condition, not a universal assumption of eventual decay. These results
distinguish a prepared transient delay from a stable excitation. The same
study extends the exact binomial parent-parent-edge growth law to all
compatible flips: the whole prepared family's single-parent-pair sector
has probability only about \(2.2\times10^{-24}\) at 516 relationships
under unselected uniform growth. This does not exclude protective local
patches in typical sectors, which are the next objects to examine.

The [ongoing-growth cycle map](rewrite-growing-cycle-transport.md) now
distinguishes a continuing neutral homology class from a newly created
replacement loop. Twelve of 49 growth patches lose the old neutral cycle,
giving a uniform ancestral-neutral-cycle mean lifetime bound of \(49/12\)
when unit-rate growth remains on. Unselected larger graphs also show short
remaining lifetimes for the previously prepared core type.

Crucially, the [neutral topological-support calculation](rewrite-neutral-topological-support.md)
shows that loss of this observer need not lose the capped cycle class.
One actual growth-plus-two-flip history takes the same class out of and
back into neutral support. The intrinsic rank is
\(r_N=K-c_P^*+c\leq g\), while the full capped fiber has rank \(2g\).
In 22 of 24 unselected 512-relationship graphs, all 89–122 neutral cycles
are capped-trivial. The next localization question must therefore include
protected edges and nontrivial full-graph cycle representatives, rather
than treating neutral-core persistence as particle persistence.

The [full-fiber systolic calculation](rewrite-systolic-support.md) finds
exact shortest integral homology bases in all 72 unselected graphs. At
512 relationships, one optimal basis uses about 6% of vertices, but its
absolute cycle lengths continue growing. An exact growth inequality
\(s\leq s'\leq s+2\) explains why the systolic fraction can decline
without absolute contraction. A repeatable existing-rule construction
has \(R_k=2\,3^k\) and \(s_k=2\,2^k\): its basis fraction tends to
zero while its shortest nontrivial cycle diverges. Relative concentration
alone therefore cannot establish a finite-sized excitation.

### 2. How does a local choice change later possibilities?

Start with two valid alternatives from the same raw state. Record their
consumed and produced relationships and any additional read supports.
Compare later admissible matches and invariant measurements, not node
positions in the viewer.

Separate four possibilities: pure renaming, independent updates that
can be exchanged, histories that merge, and persistent differences in
later behavior. Common final states alone do not prove equality of causal
histories or causal invariance of the rule.

**Useful outcome:** an explicit local-choice effect and its dependency
support, or a proof that a proposed effect disappears under the correct
equivalence. To interpret it as a field requires additional spatial,
scaling, and dynamical results.

The [exact boundary-response calculation](rewrite-boundary-response.md)
now follows all 49 alternatives at one growth site. Two initially identical
boundary responses diverge after an internal reassociation: a new contact
channel opens with first-contact probability 1/11 in one case and is
inaccessible before outside contact in the other. Full first-contact laws
distinguish 48 alternatives; one subsequent match-availability observation
distinguishes all 49. The same calculation separates raw multiway event
counts from identical stochastic contact laws under the original rule.
The immediate task is therefore a predictive, composable description of
these local consequences, not further cycle-persistence scaling or assigning
a symmetry group to alternatives that have different future effects.

The [two-patch composition calculation](rewrite-patch-composition.md)
now exhausts all 2,401 pairs of those growth outputs. Internal evolution
factorizes before contact, but contact eligibility depends jointly on the
two incident slots. A pair equivalent in the original reference probe has
contact probabilities 1/4 and 1/8 beside the same evolving neighbor, so that
response equivalence is not preserved by sewing. An original-rule contact
also changes a three-edge interface to five under either assignment of the
new relationships. The next construction must therefore retain contextual
response information and allow interface-changing event maps, rather than
assume a fixed product of three-port fibers survives interaction.

### 3. Which rules sustain a geometric regime?

The interview identifies [dimension fluctuations](https://www.youtube.com/watch?v=yAJTctpzp5w&t=4277s)
as a direction to investigate. First establish whether a dimension can
be estimated consistently at all in the chosen evolution.

Extend bounded rule searches using multiple seeds, larger graphs, and
declared update schedules. Compare graph-ball growth and return probes
across scale. Test source sampling and the loss of information introduced
by projecting a hypergraph to a simple graph. Do not interpret a short
plateau or a three-coordinate drawing as a three-dimensional continuum.

**Useful outcome:** a growing range of stable geometric scaling, a
characterization of genuine spatial/temporal variation, or a restriction
showing that a rule family cannot sustain the proposed regime.
Matching a target dimension during search is selection, not a prediction;
any such selection must be stated.

### 4. Can a structure persist and move through rewriting?

The interview leaves a [concrete particle model](https://www.youtube.com/watch?v=yAJTctpzp5w&t=5138s)
unresolved. Search for invariant structure with a traceable history, not
a named particle or a familiar rendered shape.

Distinguish persistence through change from an untouched region. Check
whether a candidate survives replacement of its node IDs, moves relative
to surrounding structure, and remains identifiable after an encounter.
Measure lifetimes relative to background activity under specified clocks.

**Useful outcome:** a reproducible persistent or propagating structure,
its invariant descriptor and failure conditions; or a no-go result for
a specified candidate family. Localized eigenvectors, frozen defects,
and finite periodic orbits alone do not establish particles or binding.

## How existing finite-fiber work fits

The fixed-mesh studies choose the spatial mesh, fiber adjacency, rule
bank, and stochastic scheduler. Calculating consequences of those choices
can be useful, but does not derive the choices from bare rewriting.

- Exact gauge quotients and patch gluing help test whether a proposed
  description loses predictive information or double-counts equivalent states.
- Constraint and encounter calculations can test whether internal
  relationships persist through activity, rather than merely remaining untouched.
- Localization and equilibrium restrictions test particular candidates
  for persistence and binding.
- The diffuse-refinement limit excludes one proposed route to sustained
  reactions on the stated time scales. Its heat equation is a known
  limiting process, not the project's physical target.

These are supporting laboratories. Further work needs an explicit link
to one of the questions above or another named unresolved suggestion
from the interview. A finite-model theorem may be useful without being
a derivation of nature; that boundary belongs in its statement.

## What should drive a compute run

Before a substantial run, write down the question, assumptions, measured
quantity, and what outcome would change the next research decision.
Choose the budget to resolve that uncertainty: finite enumeration for a
bounded classification, long histories for persistence, or multiple
sizes and seeds for a scaling claim. Report incomplete exploration as
incomplete, not as absence of a phenomenon.

Keep raw witnesses and counterexamples. Use known physics to evaluate
an independently produced result, not to supply hidden forces or shapes.
Prepared initial conditions are legitimate controlled experiments when
identified as such; they do not demonstrate spontaneous formation.

Deprioritize repeated confirmations of a known diffusion limit, larger
fixed-fiber parameter sweeps without a discriminating question, cosmetic
viewer work, and standalone kernel speed records. Performance work is
in scope when it makes a named mathematical experiment feasible.

The next milestone need not be a molecule. A consistent rewrite-derived
fiber construction, a precise obstruction to one, a robust geometric
regime, or a persistent structure would each answer a nearer question.
Quantum probability, physical charge, mass, and unit calibration remain
separate obligations before molecular claims.
