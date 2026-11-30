# Rewrite holonomy determines a local geometric operator

The [lineage construction](rewrite-lineage-holonomy.md) has full
$S_{n-2}$ holonomy. That forbids a nontrivial *exactly parallel* metric
on its feature fiber. It does not mean that elementary holonomy is
spatially nonlocal. Here the actual short rewrite loops determine a
local operator, and the original rewrite generator bounds its quadratic
form. Slowly changing feature observables must consequently be smooth
on an intrinsic graph, without prescribing a diffusion equation.

This concerns real-valued observables of the passive marked-tree
process. Neither the observables nor the loop functional are physical
matter fields, quantum amplitudes, or an added Hamiltonian.

## Which geometry the loops actually see

Fix an $n$-leaf tree $T$, with $m=n-2$ proper internal features. Let
$I_T$ be the tree of internal vertices and their parent-child edges,
including the root. Each feature corresponds to its edge to its parent.
Thus features are the $m$ edges of $I_T$.

Two adjacent edges of $I_T$ give a three-internal-vertex patch. Its
five reassociations form a pentagon and exchange precisely those two
features. Two disjoint internal edges instead give a commuting square
with identity transport. These are the elementary two-dimensional
faces, not arbitrary closed walks. Count each unoriented face once.
The underlying pentagon label exchange is known; see
[Lubiw, Masárová, and Wagner](https://arxiv.org/abs/1710.02741).

Define $H_T$ by joining features exchanged by such an elementary loop.
This derives, rather than chooses, the adjacency:

$$\boxed{H_T=\operatorname{Line}(I_T).}$$

Equivalently, place each feature at the midpoint of its actual internal
edge, with each raw tree edge of length one. Shortest-path distance in
$H_T$ is exactly tree distance between these midpoints. No Euclidean
coordinates are used. The line graph can have triangles at branching
vertices; these are not spatial gauge loops carrying supplied transport.

## Squared loop defect is precisely a spatial Dirichlet form

Let $P_{p,T}$ be the permutation matrix obtained by composing the five
actual event maps around pentagon $p$, based at $T$. On its exchanged
features $e,f$, this matrix is a transposition. For a feature readout
$\phi\in\mathbb R^m$,

$$\|(I-P_{p,T})\phi\|^2=2(\phi_e-\phi_f)^2.$$

Therefore the sum over elementary pentagons through $T$ satisfies

$$\boxed{K_T:=\sum_{p\ni T}(I-P_{p,T})^\top(I-P_{p,T})
=2L_{H_T},}$$

where $L_{H_T}$ is the unweighted combinatorial Laplacian. Squares add
zero. This equality is invariant under changing the enumeration of
features; all matrices conjugate together.

Equal counting of elementary faces specifies this diagnostic. It does
not make completed pentagons primitive rate-one events. In particular,
$K_T$ is **not** the generator of the original evolving tree.

The full permutation group and local smoothness are compatible. Every
nontrivial pentagon has $\|I-P\|_{\mathrm{op}}=2$, yet its effect on
a smooth macroscopic readout can be small. If $\phi$ is $a$-Lipschitz
on midpoint distances rescaled by $n^{-1/2}$, then

$$\frac1m\phi^\top K_T\phi
\le\frac{2|E(H_T)|}{mn}a^2\le\frac{3a^2}{n}.$$

For the last inequality, an internal tree has maximum degree three,
and $|E(H_T)|=\sum_v\binom{\deg_{I_T}v}{2}
\le3(m-1)/2$. This bound is conditional on a smooth readout; it does
not assert that all actual observables become smooth.

## The original rewrite generator forces slow modes to be smooth

Now let $\Psi_T$ assign a feature readout at every tree, with norm

$$\|\Psi\|^2=\frac1{Nm}\sum_T\|\Psi_T\|^2,
\qquad N=C_{n-1}.$$

For a raw rewrite $T\to T'$, write $P_{T,T'}$ for the actual lineage
transport, and set
$\delta_{T,T'}\Psi=\Psi_{T'}-P_{T,T'}\Psi_T$.
The unchanged rate-one marked-cover generator $\mathcal L$ has
Dirichlet form

$$\mathcal E_{\mathrm{raw}}(\Psi)
=\langle\Psi,\mathcal L\Psi\rangle
=\frac1{Nm}\sum_{\{T,T'\}}\|\delta_{T,T'}\Psi\|^2.$$

The sum is over unoriented raw edges. Define spatial variation by

$$\mathcal S(\Psi)=\frac1{Nm}\sum_T
\Psi_T^\top L_{H_T}\Psi_T.$$

Then, for every $n\ge4$ and every such field,

$$\boxed{\mathcal S(\Psi)\le
4(3+\sqrt5)\,\mathcal E_{\mathrm{raw}}(\Psi).}$$

The constant is independent of the number of leaves. If
$\mathcal L\Psi=\lambda\Psi$, this gives
$\mathcal S(\Psi)/\|\Psi\|^2\le4(3+\sqrt5)\lambda$.
It is a constraint on raw slow modes, not a closure asserting that
they evolve by $L_{H_T}$.

### Proof and normalization

Along one pentagon, use orthogonal changes of feature coordinates to
make four transports identity. The last transport is a transposition.
Its $+1$ subspace has periodic boundary condition; its one-dimensional
$-1$ subspace has antiperiodic boundary condition on the five-cycle.
The latter cycle Laplacian has smallest eigenvalue

$$\alpha=2-2\cos(\pi/5)=\frac{3-\sqrt5}{2}.$$

Writing $\Psi^-_T$ for that transported antisymmetric component, the
pentagon edge form is at least
$\alpha\sum_{T\in p}\|\Psi^-_T\|^2$, while its summed loop
defects are $4\sum_{T\in p}\|\Psi^-_T\|^2$. Consequently

$$\sum_{T\in p}\|(I-P_{p,T})\Psi_T\|^2
\le\frac4\alpha\sum_{\{T,T'\}\in p}
\|\delta_{T,T'}\Psi\|^2.$$

Sum this inequality over pentagons. The left side is
$2Nm\,\mathcal S$. Each raw edge is contained in at most four
pentagons: the corresponding internal edge has at most four adjacent
internal edges. Thus the right side is at most
$(16/\alpha)Nm\,\mathcal E_{\mathrm{raw}}$. Division gives the
claimed constant $8/\alpha=4(3+\sqrt5)$.

For a particular finite state space, replace four by the maximum face
incidence $r_{\max}$. Its bound is
$\mathcal S\le r_{\max}(3+\sqrt5)\mathcal E_{\mathrm{raw}}$.
At four leaves, $r_{\max}=1$, and the lowest antisymmetric mode
saturates this sharper bound exactly.

This also gives a nonzero lower bound on the raw sector with
$\sum_e\Psi_T(e)=0$ separately at every $T$:

$$\lambda_{\mathrm{vertical}}\ge
\frac{\min_T\lambda_1(L_{H_T})}
{r_{\max}(3+\sqrt5)}.$$

The sector is exactly invariant because event maps are permutations.
The bound need not be sharp or uniform in $n$; the local spatial gap
can itself shrink. The complementary fiber-constant sector is exactly
the original unmarked tree chain.

## Its static inverse still has tree geometry

There is also an exact intrinsic description of the inverse response.
Write $d_v=\deg_{I_T}v$. The elementary variance identity gives

$$\phi^\top L_{H_T}\phi
=\min_{\chi}\sum_{v\in I_T}d_v
\sum_{e\ni v}(\phi_e-\chi_v)^2.$$

Thus $L_{H_T}$ is the Schur complement of a subdivided internal tree:
connect every edge midpoint to each endpoint $v$ with conductance $d_v$,
then eliminate the original internal vertices. Those conductances are
fixed by the loop identity, not selected to fit a physical force.

For two feature midpoints, effective resistance consequently is

$$\boxed{R_{H_T}(e,f)=\sum_{v\text{ on their internal route}}
\frac2{d_v},\qquad
\frac23d_{H_T}(e,f)\le R_{H_T}(e,f)\le d_{H_T}(e,f).}$$

Only vertices of degree two or three lie between consecutive route
midpoints. The response is therefore tree-like: resistance grows
linearly with separation up to fixed factors. A hypothetical source
coupled through this inverse would not thereby acquire ordinary
three-dimensional Coulomb behavior. We have not introduced that source
coupling into the model.

## Full frame bookkeeping does not supply a softer loop sector

At fixed $T$, lifting each transposition to functions on all $m!$
feature frames makes $K_T$ twice the interchange-process generator on
$H_T$. By the [Caputo–Liggett–Richthammer theorem](https://arxiv.org/abs/0906.1238),
its gap is exactly $2\lambda_1(L_{H_T})$. Enlarging this diagnostic to
all frame permutations adds no eigenvalue below the single-feature gap.
This uses an established theorem; it is not a new spectral-gap result.
It says nothing analogous about the full *raw-history* frame-cover gap,
because the interchange operator is not that evolution generator.

## Complete finite calculations

All elementary pentagons and their actual transports were composed for
four through eight leaves. Their squared-defect matrices equal
$2L_{H_T}$ entry by entry with integer arithmetic at every tree.
The spectral calculation independently uses the full raw marked-cover
generator, restricted to the exact per-tree zero-sum sector.

| Leaves | Raw shapes | Pentagon faces | Unmarked raw gap | Lowest zero-sum raw eigenvalue |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 5 | 1 | 1.381966 | 0.381966 |
| 5 | 14 | 6 | 1.000000 | 0.286175 |
| 6 | 42 | 28 | 0.768041 | 0.227615 |
| 7 | 132 | 120 | 0.616593 | 0.188429 |
| 8 | 429 | 495 | 0.511509 | 0.160489 |

There are genuinely slower lineage-dependent observables than those of
the unmarked tree at these sizes. This is not an asymptotic scaling
claim or evidence for a persistent material object: the mark is passive.

To characterize these modes, project the lowest eigenpair onto readouts
of the form

$$\Psi_T(c)=q(c)-\frac1m\sum_{d\in E_T}q(d),$$

where $q$ depends only on the current clade's boundary interval. This
explains respectively 100%, 95.52%, 93.34%, 92.08%, and 91.26% of
each normalized mode's squared norm. This is an exact full-state-space
least-squares projection, not a trained predictor or a Markov closure.
The unexplained part at larger sizes records dependence on additional
tree context. The result does not establish asymptotic sufficiency of
the clade readout.

## Consequence for the gauge program

The useful advance here is a concrete bridge from actual rewrite
holonomy to intrinsic local geometry, plus a bound tying that geometry
to the original dynamics. Full permutation holonomy need not erase
locality in slowly varying observables.

But this is transport of geometric features, not yet an independent
internal degree of freedom at each spatial location. Its loop defects
and static response are determined by the tree. A further gauge-field
claim needs a demonstrable internal sector with its own invariant
consequences, not just a relabeling of this geometric transport. The
present calculation supplies a reference against which to distinguish
such a sector; it does not supply that sector or a molecule.

[Calculation](../tools/rewrite_holonomy_locality.py) ·
[Raw-loop witnesses and spectral results](../data/rewrite-holonomy-locality.json).
