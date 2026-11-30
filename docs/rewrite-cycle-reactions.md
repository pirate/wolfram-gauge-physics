# Raw cycle reactions: an exact law, geometric memory, and a persistence limit

The added child–child flip changes raw neutral cycles, not just the
transport of an ancestry-marked probe. Its cycle births and deaths have
an exact structural classification. In the six-state component reached
by one existing growth, this gives a solvable formation/destruction
process with a nonexponential return time.

At equal microscopic rates, however, the candidate annulus survives only
one internal neutral rewrite on average before disappearing. There is no
long-lived particle in this small example. The predictive improvement is
an exact reaction law and an explicit identification of which raw shape
information must be retained; no energy or force has been imposed.

## 1. The local flip is a switch in a partial functional graph

Orient neutral edges from their parent occurrence to their child
occurrence. Write \(f(v)\) for the destination of the edge at vertex
\(v\)'s parent port. It is undefined at a neutral-tree root. Every vertex
has at most one outgoing edge, so each component is a tree or has one
directed core cycle.

Consider an eligible child–child edge joining distinct vertices \(v,w\)
in the same child slot. Each endpoint has at most one incoming neutral
edge, since the other child slot is the only available one. In the move

\[
\{(x,a,z),(y,b,z)\}
\longleftrightarrow
\{(x,u,b),(y,u,a)\},
\]

retain vertex identities by following their parent **occurrences**.
The parent occurrences remain on the corresponding output vertices,
while the other child attachments exchange destinations. Thus

\[
\boxed{f'=\tau_{vw}\circ f}
\]

on the same domain, where \(\tau_{vw}\) exchanges \(v,w\). This is
an identity derived from the triples, not a separately supplied update
on a coarse graph. It also covers repeated boundary atoms: parent
occurrences, rather than potentially equal parent names, identify the
two vertices.

## 2. Complete cycle-count classification

Let \(K\) count directed neutral cores. Call two off-core vertices
*forward-comparable* when repeatedly following \(f\) from one reaches
the other. For an eligible child–child flip:

| Position of the endpoints before the event | \(\Delta K\) |
|---|---:|
| Different neutral components, with at least one endpoint on a core | \(-1\) |
| Both endpoints on the same core | \(+1\) |
| Both off-core and forward-comparable | \(+1\) |
| All other cases | \(0\) |

To see this, cut the incoming neutral edges at the two endpoints and
exchange their destinations. Cutting two points on one cycle and
cross-rejoining produces two cycles. Cutting two different cycles joins
them into one. If only one component contributes a core endpoint, its
cycle is absorbed into the other component's basin; that basin can end
at either a root or another cycle.

For comparable off-core endpoints, the directed segment between them
closes into a new cycle while the old root or core remains in the other
piece. Incomparable branches merely exchange attachments. When one
endpoint is on the core and the other is in its own basin, the core is
rerouted without changing the number of cycles. These cases exhaust the
partial-functional-graph possibilities, including self-loops on the
neutral cores. The consumed child–child edge itself must be nonloop.

Original neutral reassociation has \(\Delta K=0\). The compatible
parent–parent flip also has \(\Delta K=0\): its endpoints are roots
of two neutral trees, and exchanging branches between roots cannot
create a directed cycle.

Let \(N_+\) and \(N_-\) count the eligible child–child edges in the
positive and negative cases above. With rate \(\eta\) per such edge,
and no growth during this fixed-size observation,

\[
\boxed{\mathcal L K=\eta(N_+-N_-).}
\]

This formula permits neutral and parent–parent moves at arbitrary rates;
their direct contributions vanish, although they can change the future
counts \(N_+,N_-\). Growth would supply a separate contribution and
has not been folded into this formula.

The certificate evaluates 914 raw events across the 108-state toroidal
component and a separate 121-state planar component. All agree with the
classification: 46 comparable-off-core births, 20 same-core splits,
70 deaths, 144 child–child events with no count change, 526 neutral
events, and 108 parent–parent events. The functional-graph argument is
the all-size basis of the result; those are bounded computational checks.

The event is local, but its topological classification uses the surrounding
forward paths. This does not introduce a long-range force or a new
nonlocal read requirement into the update rule.

## 3. A raw, exactly closed four-state description

Use the six-state component from the
[executable transport calculation](rewrite-completed-transport.md).
It begins at the reachable state

\[
S_0=((0,1,1),(0,2,3),(4,2,5),(5,4,3)).
\]

Keep neutral reassociation at rate \(\gamma>0\) per raw match and the
same-slot child–child flip at rate \(\eta>0\) per eligible edge.
Do not include growth or parent–parent flips in this finite experiment.
The rates are declared clock choices, not physical constants.

Only \(S_0\) has a neutral annulus. The other five states have two
neutral trees, with component sizes \((1,3)\). Their rates of forming
an annulus nevertheless differ: two states have rate \(\eta\), and
three have rate zero. Thus even \(R,D,K\), the full component-size
multiset, and the absence of core cycles do not determine the next
cycle-formation rate.

The exact shape classes are:

- \(A=\{S_0\}\): annulus present.
- \(B=\{S_1,S_2\}\): two tree shapes directly connected to the annulus.
- \(C=\{S_3\}\): the balanced tree shape.
- \(D=\{S_4,S_5\}\): the remaining two tree shapes.

Every raw state within a class has the same total rate into each other
class. Consequently these classes form an exact Markov quotient, with
row-generator

\[
Q=\begin{pmatrix}
-2\eta&2\eta&0&0\\
\eta&-(\eta+2\gamma)&\gamma&\gamma\\
0&2\gamma&-2\gamma&0\\
0&\gamma&0&-\gamma
\end{pmatrix}.
\]

Four is the minimal number of classes in a strong Markov lumping that
retains the annulus indicator: \(B\) must be separated by its nonzero
rate into \(A\); then \(C\) and \(D\) must be separated by their
different rates into \(B\). Reflection-related states within \(B\)
and within \(D\) do have identical class-transition rates.

The six-state raw generator is symmetric, so its stationary distribution
is uniform. The quotient probabilities are \((1,2,1,2)/6\), giving

\[
\boxed{\Pr_{\rm stat}(K=1)=\frac16.}
\]

The unchanged self-paired relationship \((0,1,1)\) is not the candidate
being measured: it is frozen under this restricted fixed-size bank.
The annular candidate uses the other two relationships in the neutral
cycle and remains present through actual replacements of those relationships.

## 4. Exact persistence through replacement

While the process is in \(A\), the two neutral events replace the
annulus relationships but leave the raw shape in \(A\) after relabeling.
The two child–child events destroy that annulus by absorbing its cycle
into the neighboring tree. Therefore an annulus episode has lifetime

\[
\tau_A\sim\operatorname{Exp}(2\eta),\qquad
\mathbb E\tau_A=\frac1{2\eta}.
\]

The number \(N\) of internal neutral rewrites before the episode ends is

\[
\Pr(N=n)=\frac{\eta}{\gamma+\eta}
\left(\frac{\gamma}{\gamma+\eta}\right)^n,\qquad
\boxed{\mathbb E N=\frac\gamma\eta.}
\]

At equal rates \(\gamma=\eta=1\), the mean episode lasts \(1/2\)
clock unit and contains one internal rewrite. The probability of surviving
at least ten internal replacements is \(2^{-10}\). The example supports
identity through replacement, but not robust long-lived persistence at
equal microscopic rates.

Choosing \(\eta\ll\gamma\) would lengthen survival measured in internal
updates. That hierarchy would have been imposed in the event rates; it
would not establish an emergent stabilization mechanism.

## 5. The return time has derived geometric memory

After leaving \(A\), the process starts in \(B\). Let \(\tau\) be
its first return time to \(A\). Eliminating the transient states
\(B,C,D\) gives the exact Laplace transform

\[
\boxed{
\mathbb E[e^{-s\tau}]
=\frac{\eta(s+\gamma)(s+2\gamma)}
{s^3+(\eta+5\gamma)s^2+(3\eta\gamma+5\gamma^2)s+2\eta\gamma^2}.
}
\]

In particular,

\[
\mathbb E\tau=\frac5{2\eta},\qquad
\operatorname{Var}\tau=\frac{25}{4\eta^2}+\frac5{2\eta\gamma},\qquad
\mathrm{CV}^2=1+\frac{2\eta}{5\gamma}.
\]

The nonzero excess over the exponential variance comes from excursions
into the tree-shape classes. It is raw geometric information discarded
by the binary annulus indicator, not an unexplained history variable.

For example, eliminating \(C,D\) from the forward equations produces
the memory kernel

\[
\mathcal K(t)=2\gamma^2e^{-2\gamma t}+\gamma^2e^{-\gamma t}
\]

in the \(B\) equation, together with the terms determined by any initial
populations in \(C,D\). Keeping all four classes restores an ordinary
Markov equation.

When \(\gamma\to\infty\) at fixed \(\eta\), the transform tends to
\(2\eta/(2\eta+5s)\). The binary description then approaches rates
\(A\to\text{trees}:2\eta\) and
\(\text{trees}\to A:2\eta/5\). This rate is derived by relaxing the
five tree shapes, not assigned from the stationary occupation alone.

The positive-rate assumptions matter. At exactly \(\gamma=0\), only
\(A,S_1,S_2\) are accessible from \(A\), and the mean off-episode is
\(1/\eta\), not \(5/(2\eta)\). For arbitrarily small positive
\(\gamma\), rare visits to slowly escaping tree shapes retain a finite
contribution to the mean. The limiting distribution and mean cannot
be interchanged without controlling those rare excursions.

At equal rates the full six-state generator has eigenvalues
\(0,-2,-2,-4,-3\pm\sqrt3\). Its gap is \(3-\sqrt3\), on the
microscopic rate scale; there is no separated slow relaxation mode here.
This finite result is not a claim about larger components.

## Consequence for the physics search

We can now detect cycle formation/destruction from actual events and
distinguish persistence through replacement from inactivity. We also
know that component counts alone miss predictive information, and have
an exact example of the extra geometric state required.

The small candidate does not exhibit emergent binding or a particle
lifetime separated from the update scale. The next useful experiment
is a size-dependent persistence study at fixed microscopic rate ratios,
retaining the contact and branch information in the exact reaction law.
Increasing a manually chosen lifetime ratio would not answer that
question. The analysis remains classical stochastic graph dynamics;
quantum amplitudes and physical units have not been derived.

[Exact reaction and persistence data](../data/rewrite-cycle-reactions.json) ·
[Calculation](../tools/rewrite_cycle_reactions.py).
