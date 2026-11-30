# Neutral annular kinetics: local reactions and entropic core concentration

The parent-section activity now has an exact reassociation contribution,
derived from two local motifs. A tractable annular sector also has a
complete stationary distribution: although its number of vertices can
grow arbitrarily, its mean core-cycle length approaches two under
rate-one reassociation. Most vertices lie in attached trees.

This is a classical entropic effect of the raw state count, without an
imposed energy. It is not a stable particle, binding force, spatial
dimension, or equilibrium claim for a growing full simulation.

## 1. The intrinsic two-letter cycle word

Orient every neutral edge from its parent port to its child port. Each
vertex has at most one outgoing neutral edge, so every neutral connected
component is a tree or has one directed core cycle. At each core vertex,
record whether the incoming core edge uses child port 1 or 2. This gives
a cyclic word in \(\{1,2\}\); the remaining child port supports a rooted
tree or a protected attachment.

The existing reassociation rule has the following effects on this word:

\[
11\leftrightarrow1,\qquad 22\leftrightarrow2,\qquad
12\leftrightarrow21.
\]

Contraction uses two distinct core vertices with equal turns. Its inverse
requires an available neutral branch at the unused child port; it is not
an unconditional word substitution. Opposite adjacent turns exchange.
Reassociations entirely inside attached trees leave the core word unchanged.
Protected attachment order on each annulus boundary is retained.

The intrinsic port holonomy on the directed neutral core is
\(\chi=\sum_i c_i\pmod3\). Thus equal-turn contraction/expansion changes
it by one turn, while exchanging opposite turns leaves it unchanged.
This is the earlier port connection evaluated on the actual core, not
a newly assigned cycle amplitude.

## 2. A local motif formula for the coupled activity generator

Let \(L\) count parent–child self-loops, as in the parent-section note.
Let \(C_2\) count directed neutral two-cycles with equal turns, either
11 or 22. Let \(B_1\) count parent–child self-loops whose remaining child
port has an attached neutral branch, so expansion is an allowed match.

Each equal-turn two-cycle has two distinct contraction events, each
creating one self-loop. Each expandable self-loop has one expansion
event, removing it. No other reassociation changes \(L\). At rate one
per raw match,

\[
\boxed{\mathcal L_r L=2C_2-B_1.}
\]

Since \(A=R-2D-L\), with \(R,D\) conserved by reassociation,
\(\mathcal L_r A=B_1-2C_2\). Combining with full-catalogue growth at rate
one per relationship and reassociation at rate \(\gamma\) per match gives

\[
\boxed{\mathcal L A=\frac{24R+13L}{19}
       +\gamma(B_1-2C_2).}
\]

For transparent growth, replace the first term by \((58R+31L)/49\).
This is an exact generator identity. It is not yet a closed equation for
\(A\), because the motif counts themselves evolve with the attached trees.
All 326 raw reassociations of the previous four-relationship closure
satisfy the motif identity and the allowed core-word transformations.

## 3. One-sided annuli give a solvable stationary sector

Consider a neutral annulus with \(m\) distinct protected attachment ends,
all on one of its boundary circles, in a fixed cyclic order. Its core
turns are then all the same, say 1. There are exactly \(m\) neutral-component
vertices: its \(m\) neutral edges account for \(2m\) darts, leaving \(m\)
protected attachment darts among the \(3m\) total.

If the core has \(k\) vertices, each supports a nonempty rooted ordered
binary tree of protected leaves. Write their leaf counts as
\(n_1+\cdots+n_k=m\), with \(n_i\ge1\). A branch with \(n_i\) leaves has
\(C_{n_i-1}\) possible shapes, where \(C_j\) is the Catalan number.

Let \(T(x)=xC(x)\) generate these nonempty branches. Choosing the cyclic
cuts between the labeled leaves yields

\[
N_{m,k}=\frac{m}{k}[x^m]T(x)^k
=\boxed{\frac{m}{2m-k}\binom{2m-k}{m}},
\qquad 1\le k\le m.
\]

This is a standard Catalan coefficient calculation applied to the raw
component decomposition. The factor \(m/k\) counts a distinguished cut
and then removes the choice of which of the \(k\) branches was distinguished.
Summing gives \(N_m=\binom{2m-1}{m-1}\).

All these configurations are connected by the actual reassociations.
Equal-turn core contractions reach a one-vertex core; tree rotations
change its branch bracketing; expansion followed by the other contraction
changes the cut in the cyclic leaf order. These moves generate all
cyclic forests with the fixed protected attachments.

Each raw event has its inverse at the same rate. With protected leaves
labeled, there is no nontrivial component automorphism fixing them all.
The finite irreducible generator is therefore symmetric and its stationary
measure is uniform on these \(N_m\) detailed component states. This is
conditional equilibrium of a fixed reassociation component; growth does
not preserve that component or this stationary measure.

## 4. Exact core statistics and holonomy populations

The stationary distribution and mean are

\[
\Pr_m(k)=\frac{N_{m,k}}{\binom{2m-1}{m-1}},\qquad
\boxed{\mathbb E_m k=\frac{2m}{m+1}}.
\]

In particular \(\Pr_m(k=1)=m/(2m-1)\), and for each fixed positive \(k\),

\[
\Pr_m(k)\longrightarrow2^{-k}.
\]

The core remains microscopic in this equilibrium ensemble even though
the surrounding rooted trees contain arbitrarily many vertices. This is
entropic concentration, not evidence of energetic binding.

For turn-1 annuli, \(\chi=k\pmod3\), so the limiting probabilities are

\[
\Pr(\chi=0)=\frac17,\qquad
\Pr(\chi=1)=\frac47,\qquad
\Pr(\chi=2)=\frac27.
\]

Turn-2 annuli exchange the last two entries; reversing the chosen loop
orientation also exchanges them. The asymmetry is conditional on that
orientation and side convention, not an observed physical charge asymmetry.
The phases arise from the port structure and state counts, not a supplied
Boltzmann weight or uniform distribution over an assumed gauge group.

Clock conventions matter at finite size. If instead one samples one
uniformly chosen available event at every discrete step, the stationary
state weight is proportional to its degree \(m-\mathbf1_{k=1}\), not
uniform. For \(m>1\), its self-loop probability is exactly \(1/2\), rather
than \(m/(2m-1)\). The \(m=1\) component has no event clock. The rate-one
per-match continuous-time convention is used for the other formulas.

## 5. Exact finite components and the missing closure

The calculation embeds the changing annulus in a full resolved graph:
its protected leaves connect to a second, fixed annular component. Only
the first component's events are followed. This restriction isolates a
genuine independent reassociation factor, rather than introducing an
extra rewrite. Its boundary leaves remain individually distinguished.

Complete enumerations for \(m=1,\ldots,6\) contain
\(1,3,10,35,126,462\) states, with the exact core-length counts above.
The generators are symmetric. Their numerical spectral gaps for
\(m=2,\ldots,6\) are approximately
\(1,0.6972,0.4940,0.3727,0.2954\). These small examples do not establish
an asymptotic mixing exponent or uniform timescale separation.

Core length alone is not Markovian. At \(m=4,k=2\), branch leaf sizes
\((1,3)\) provide one core-expansion match, whereas \((2,2)\) provide two.
Both have the same contraction rate two. Discarding branch shape would
therefore discard information affecting the next event.

For fixed finite components with sufficiently fast reassociation, the
equilibrium mean of \(L\) is the sum of \(m/(2m-1)\) over the one-sided
annuli. Two-sided annuli cannot have a one-vertex core. But plugging this
mean into a growth equation and simply dropping the reassociation term
is not justified: growth changes the component structure and subsequent
relaxation can contribute at the same effective order. A controlled
averaged growth law must account for that change explicitly.

We now have a local coupling law and a nontrivial equilibrium prediction
for a real raw-rewrite sector. The outstanding physics question remains
whether a growing coupled system develops a relevant geometric and
dynamical regime—not whether a finite graph calculation can be given
physical terminology.

See [exact component data](../data/rewrite-annular-kinetics.json).
Regenerate with `uv run --offline --with sympy --with numpy --with networkx python tools/rewrite_annular_kinetics.py`.
