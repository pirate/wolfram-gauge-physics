# Which local rewrite choices have different observable consequences?

There is an exact local-choice effect in the existing relational rule bank.
Two outputs of the same growth site initially offer identical boundary
matches. An internal reassociation opens an additional boundary interaction
in one alternative, while the other cannot open it before the outside is
consumed. The corresponding first-contact probabilities are **1/11 and 0**
under unit match rates. The distinction also exists without probabilities:
the relevant two-event continuation is possible in one case and impossible
in the other before any outside contact.

Exhausting all 49 transparent outputs gives a stronger restriction on a
candidate fiber: their identical external cyclic return does not make them
interchangeable. Under all compatible flips, first-contact timing and channel
distinguish 48 alternatives. Including one subsequent match-availability
observation distinguishes all 49. Thus this boundary-only projection admits
no nontrivial exact predictive identification of these alternatives for the
specified observations and dynamics.

This addresses the README's local-choice question, not particle persistence.
It derives a finite internal response and an obstruction to treating that
response as mere gauge freedom. It does not derive a physical field.

## Raw experiment and declared observer

Start from the same seed

```math
S=\{(0,1,2),(1,2,0)\}.
```

Consume the first relationship using each of the existing 49 connected,
boundary-transparent growth outputs. Every alternative preserves the three
interface atoms, their parent/child types, and the external cyclic return.
The remaining outside relationship is always \((1,2,0)\). Internal atom
names and internal row order are quotiented out; the interface ports remain
anchored to the source relationship. Renaming the whole experiment does
not change the results.

After this single growth, turn growth off and allow the specified fixed-size
flips everywhere. Stop at the first event consuming the outside relationship.
This is a stopping time of the full four-relationship flip process: boundary
events are counted as exits, not forbidden or postponed. Before that event
the outside cannot change, since there is only one outside relationship.

The observer records the contact time, which original interface port was
used, and the actual flip kind. It does not initially inspect the graph
produced by that contact. Time uses declared unit-rate raw matches, not
seconds or a derived quantum measure. Separately retain event multiplicities
without assigning probabilities.

An internal disk flip preserves the open patch's boundary signature,
connectedness, port types, and size. Its canonical target remains among the
49 outputs. Consequently the pre-contact calculation is finite and complete,
not a depth-limited sample. The saved data include every raw event, its
consumed rows, produced graph, and surviving-dart map.

## A two-state internal response obtained from the rules

Consider these two growth outputs, with the same outside row understood:

```math
\begin{aligned}
A&=\{(0,3,4),(3,1,2),(5,4,5)\},\\
B&=\{(0,3,4),(4,1,2),(5,5,3)\}.
\end{aligned}
```

Both are internally nonflat according to the existing cyclic-port probe.
Both have zero parent-parent edges, two immediate neutral boundary matches,
and one internal neutral match. Neither initially permits contact through
interface atom 2. Equal nonflatness is only equality of that coarse probe,
not a claim that the full connections are identical.

In A the internal rule executes

```math
\{(0,3,4),(3,1,2)\}
\longrightarrow\{(0,1,6),(6,2,4)\}.
```

Atom 2 has moved from the second child slot to the first child slot. It now
occupies the same child slot at both endpoints, enabling the actual rule

```math
\{(1,2,0),(6,2,4)\}
\longrightarrow\{(1,4,7),(6,0,7)\}.
```

The latter event consumes the previously unchanged outside relationship.
The internal event consumed two growth-produced occurrences; the contact
consumes one internal-event-produced occurrence. Thus the dependency chain
is growth choice, internal reassociation, boundary contact. No distant face
tracing, transported ancestry variable, or geometric embedding causes this
effect: the rule's local matching condition changes.

Before contact, A and its open partner form a complete two-state component.
For B the complete internal component is instead

```math
B\ \longleftrightarrow\
B'=\{(0,3,2),(3,4,1),(5,5,4)\}.
```

Neither member enables the atom-2 contact. Every pre-contact internal path
stays in this pair, proving the impossibility claim for arbitrarily many
internal events, not just for the first two steps.

Let neutral matches have rate \(\alpha>0\), and same-slot child-child
matches rate \(\beta\geq0\). These are explicit clock parameters. In the
order (closed A, open A), the killed generator is derived as

```math
K_A=\begin{pmatrix}-3\alpha&\alpha\\
\alpha&-3\alpha-\beta\end{pmatrix}.
```

There are two neutral contact channels at each state, and a child-child
contact of rate \(\beta\) only at the open state. Solving the two backward
equations gives

```math
\Pr_A(\text{first contact is child-child at port 2})
=\frac{\beta}{8\alpha+3\beta},\qquad
\mathbb E_A\tau=\frac{4\alpha+\beta}{\alpha(8\alpha+3\beta)}.
```

For B the probability is zero and \(\mathbb E_B\tau=1/(2\alpha)\).
At unit rates these are \(1/11\) versus zero, and \(5/11\) versus
\(1/2\). Parent-parent flips are absent in these two components; adding
that primitive does not produce the example. A two-state response was
**discovered by exhausting the actual transitions**, not attached as a
preferred internal fiber.

## All 49 alternatives: timing and branching are different observations

Write \(H_k\) for internal raw-event count matrices by move kind, retaining
self-return events and multiple matches. Let \(H=\sum_kH_k\), \(B\) be
the exit-rate matrix, and \(r_i\) count all internal and boundary matches.
The killed generator and first-contact density are

```math
K=H-\operatorname{diag}(r),\qquad F(t)=e^{tK}B.
```

Equality of two rows of \(K^mB\) for \(m=0,\ldots,48\) is necessary
and sufficient for equal first-contact laws at all times, by
Cayley-Hamilton. Exact integer arithmetic therefore decides the question
without fitting curves or truncating the time interval. The column rank of
\([B,KB,\ldots,K^{48}B]\) also bounds below the dimension of any
time-homogeneous linear realization reproducing every initial response.

For the stronger event-resolved question, refine the exit-response partition
by counts of each move kind into every block. The stable partition preserves
all kind-labelled internal history counts followed by contact. This is a
sufficient event-multiplicity-preserving equivalence, not a quantum amplitude
or a quotient of histories by causal invariance.

| Allowed moves after growth | Distinct all-time contact laws | Response linear rank | Stable event-kind partition blocks |
|---|---:|---:|---:|
| Original neutral reassociation | 1 | 1 | 5 |
| Neutral plus child-child | 41 | 41 | 44 |
| All compatible flips | 48 | 48 | 48 |

For all compatible flips, strong Markov partition refinement also yields
48 blocks. It attains the rank lower bound. The immediate exit response
has only two values; its successive time derivatives distinguish
\(2,4,10,23,39,46,48\) classes. Thus the current boundary gate alone
does not have a closed autonomous dynamics across the whole family.
Exact distinguishability is not a claim that every pair can be resolved
robustly from a small finite sample; some differences first appear at
high derivative order.

### Why the original rule gives a null timing result

Under neutral reassociation there are always exactly two boundary matches,
one at port 0 and one at port 1. Therefore, for every initial alternative,

```math
\Pr(\tau>t)=e^{-2t},\qquad
F_0(t)=F_1(t)=e^{-2t}.
```

Nevertheless their raw branching differs. The derived five-block internal
event-count quotient, in the saved block order, is

```math
H_N=\begin{pmatrix}
2&0&0&0&0\\0&1&0&0&0\\0&0&0&0&0\\
0&0&0&0&1\\0&0&0&2&0
\end{pmatrix}.
```

The numbers of histories with \(m\) internal events followed by contact
at a particular neutral port are respectively
\(2^m,1,\mathbf1_{m=0},2^{\lfloor m/2\rfloor},2^{\lceil m/2\rceil}\).
Already \(m\leq2\) distinguishes the five sequences. Identical
first-contact probability laws therefore discard real differences in the
ordered multiway history counts. Neither those counts nor their differences
have been interpreted as Born probabilities or interference.

## The last pair is distinguished by what the contact enables next

Under all flips, B and B' above are the sole pair with the same complete
first-contact law. Apply the same contact channel at port 0. Immediately
afterwards, the B output has three neutral matches and **one child-child
match**; the B' output has three neutral matches and **no child-child
match**. This is an invariant count of actual next events, not a node name.

Augment the observer by the Boolean question: is a child-child match
available immediately after contact? The original response column space
has dimension 48 and equal entries on B and B'. The new immediate exit-rate
column has entries one and zero there. It lies outside that space, giving
response rank **49** and distinguishing every growth alternative.

Thus even the one surviving identification was an artifact of stopping the
observation too early. For these probes there is no nontrivial lossless
quotient of the 49 initial states, and no smaller time-homogeneous linear
response model. This is not a lower bound for all conceivable observers,
nonlinear encodings, approximate descriptions, or other rule families.

## Scope and consequence for the gauge program

The microscopic assumptions remain the paired ordered-triple grammar,
the selected transparent growth catalogue, and the stated flip bank.
Genus preservation is selected, not emergent. The outside contains one
relationship; there is no macroscopic propagation or dimensional claim.
No growth occurs after preparation in this controlled calculation.

Absorbing-chain response and Markov lumping are established tools; see
[Ward and López-García's exact network-process analysis](https://link.springer.com/article/10.1007/s41109-019-0206-4).
The model-specific results here are the exact response classification,
the executable local opening/blocked alternative, and the subsequent
obstruction to treating these particular alternatives as equivalent
descriptions. They are not a new general lumpability theorem or QED.

The next gauge construction must retain the internal information that
changes later allowed events, or explicitly account for memory after
eliminating it. A connection built only from the common cyclic boundary
cannot predict these effects. To connect patches, the emitted incidence
data must also be retained: the last-pair counterexample shows why first
contact probabilities alone are not a composable interface description.

[Exact calculation](../tools/rewrite_boundary_response.py) ·
[Complete states, events, response matrices, and witnesses](../data/rewrite-boundary-response.json).
