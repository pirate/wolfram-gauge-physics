# A matched-core intervention: geometry doubles the exact mean lifetime

An allowed rewrite outside a neutral core changes its survival law while
leaving every core relationship unchanged. At unit rate for every eligible
raw move, the intervention doubles the mean episode lifetime from one to
two clock units and increases the probability of surviving replacement of
all original core relationships from \(4/7\) to \(6/7\).

This establishes an environmental effect by a controlled change of raw
state, rather than by selecting long-lived histories. It is an exact
finite-model result. No force, energy, slower destructive rate, or extra
gate variable has been supplied to the rules.

## 1. The core is held fixed

Use the reachable four-relationship state

\[
S_E=((0,1,1),(0,2,3),\underbrace{(4,2,5),(5,4,3)}_{\text{neutral core}}).
\]

Apply the compatible parent–parent flip to occurrences zero and one,
introducing fresh atom 6:

\[
S_P=((6,1,2),(6,3,1),\underbrace{(4,2,5),(5,4,3)}_{\text{same core}}).
\]

Neither consumed relationship belongs to the core. Its two triples,
internal atoms 4 and 5, boundary atom names 2 and 3, and intrinsic port
holonomy all remain unchanged. The whole graph retains its size, paired
incidence, ribbon genus one, and two boundary cycles.

What changes is the port slot at the *outside* end of each core boundary
edge. In \(S_E\), edges 2 and 3 each join matching child slots and
admit a child–child flip that ends the core episode. In \(S_P\), both
join different child slots, which have no alternative expansion under
the completed port-compatible disk rule. Immediate termination hazard
changes from two to zero.

Both experiments then evolve freely under the **same full compatible
flip bank**, with every eligible edge having rate one. Growth is disabled
for this first-passage calculation. The intervention changes only the
initial environment, not the subsequent law. No physical work or energy
cost is assigned to the intervention.

## 2. The exact surviving process has only two environmental states

The complete raw fixed-size component has 108 states. Of these, 34 have
one neutral core and 74 have none. Starting at either \(S_E\) or
\(S_P\), only two canonical raw states are reachable **before that
core episode ends**: the exposed and protected states above.

This is a reachable-state fact of the full event bank, not a restriction
imposed to keep the model small. The rest of the graph can continue
evolving after termination, but those later events do not affect the
first-passage time being measured.

The raw events in the two surviving states are:

| Event outcome | Exposed \(E\) | Protected \(P\) |
|---|---:|---:|
| Replace both core relationships, with the episode surviving | Rate 2 | Rate 2 |
| Rewrite the outside environment into the other state | Rate 1 | Rate 1 |
| End the core episode | Rate 2 | Rate 0 |

The two internal neutral rewrites preserve the canonical environmental
state but consume and replace the actual core relationships. They remain
part of the raw event clock and turnover count. They do not appear as
off-diagonal transitions in the two-state survival generator.

With row distributions, the generator restricted to the surviving states is

\[
\boxed{T=\begin{pmatrix}-3&1\\1&-1\end{pmatrix}.}
\]

Its row-sum deficits \((2,0)\) are the rates into termination. The
calculation constructs the full 34-state killed generator from actual
raw events and then identifies this closed surviving subcomponent.
All counted rates are counts of eligible edges, not fitted coefficients.

## 3. Exact causal survival response

Let \(\tau\) denote the first end of the core episode. Since
\((T+2I)^2=2I\), exponentiation gives

\[
\begin{aligned}
\Pr_E(\tau>t)&=e^{-2t}\cosh(\sqrt2\,t),\\
\Pr_P(\tau>t)&=e^{-2t}
\left[\cosh(\sqrt2\,t)+\sqrt2\sinh(\sqrt2\,t)\right].
\end{aligned}
\]

Therefore protection improves survival at **every** positive time:

\[
\boxed{\Pr_P(\tau>t)-\Pr_E(\tau>t)
=\sqrt2e^{-2t}\sinh(\sqrt2\,t)>0.}
\]

Integration or the first-passage equations \(-Tm=\mathbf1\) yield

\[
\begin{array}{c|cc}
& E & P\\\hline
\mathbb E\tau & 1 & 2\\
\operatorname{Var}\tau & 2 & 3
\end{array}
\]

At time one, survival probabilities are approximately 0.2948 and 0.6651.
The early-time expansions are
\(1-2t+3t^2+O(t^3)\) and \(1-t^2+O(t^3)\), respectively. In the
protected state, termination requires an environmental transition first;
it has no first-order loss term.

Both tails nevertheless decay at rate \(2-\sqrt2\). Protection changes
the initial survival law and its weight, not the eventual decay exponent.
The survival-probability ratio tends to \(1+\sqrt2\), not infinity.
This is finite kinetic protection, not an absorbing stable state or a
size-dependent separation of lifetimes from the microscopic clock.

## 4. The improvement includes real turnover

Surviving internal rewrites occur at rate two in both environmental
states. Each consumes **both** core relationships and replaces them.
The expected numbers before termination are thus two and four.

The lifetime Laplace transforms are

\[
\mathbb E_E[e^{-s\tau}]=\frac{2(s+1)}{s^2+4s+2},\qquad
\mathbb E_P[e^{-s\tau}]=\frac{2}{s^2+4s+2}.
\]

The internal rate-two event clock does not change the environmental
state. The probability of at least one such rewrite before termination
is \(1-\mathbb E[e^{-2\tau}]\), giving

\[
\boxed{\Pr_E(\text{full birth-core replacement before termination})
=\frac47,\qquad
\Pr_P(\text{full birth-core replacement before termination})
=\frac67.}
\]

The intervention therefore does not merely postpone updates. It increases
the probability that the core retains its episode identity through
complete replacement of its original relationships.

## 5. What the causal claim covers

The two initial states differ by one actual allowed outside-core rewrite,
and all subsequent event rates are held fixed. The exact survival laws
are calculated over all possible continuations, not over a selected
sample of survivors. This establishes a causal role for the surrounding
port geometry in this finite model.

It does not establish that the same two-state description controls the
previously selected 128-relationship witness. That larger case has more
environmental degrees of freedom. It also does not establish energetic
binding, a force between particles, spatial propagation, or stability
under continuing growth.

The resulting exposed/protected kinetics has a recognizable connection
to established stochastic gating models. For example,
[Gopich and Szabo's primary work](https://pmc.ncbi.nlm.nih.gov/articles/PMC6260960/)
studies reactions whose accessibility changes between reactive and
unreactive conformations. The analogy is to the switching mechanism:
our calculation does not derive their diffusion, molecular conformations,
or binding physics. Here the gate is an exact quotient of explicit graph
rewrites, not a supplied two-state variable. The two-state first-passage
mathematics itself is not claimed as new.

This turns the earlier observation of intermittent protection into a
controlled, exact example of environment-dependent persistence. The next
question is whether comparable protection arises reproducibly in larger
unprepared environments and produces a lifetime scale that increases
without choosing slower microscopic rates.

[Exact intervention and generators](../data/rewrite-core-environment.json) ·
[Calculation](../tools/rewrite_core_environment.py).
