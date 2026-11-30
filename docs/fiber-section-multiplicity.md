# Shared-section counts detect relative curvature and generate a quadratic count penalty

There is a concrete graph-level source of curvature-sensitive
multiplicity: count compatible sections of a specified coarse total
graph, or count sections decorated with short microscopic lifts. These
are different objects and give different answers. Neither count has
been installed as a physical probability or as an update rule.

On an explicit two-loop bundle, both individual reflection loops have
the same section counts for every relative alignment. Their **joint**
section count nevertheless changes from $3402$ to $2430$ when the
relative rotation changes from one to two fiber edges. The exact formula
approaches a quadratic mismatch penalty on long paths. No continuum
potential, gauge group label, or wave equation is inserted to obtain it.

The missing physical step is substantial: a rewrite-derived model must
explain why these section or lift configurations are actual microscopic
alternatives that the observer forgets. An unmarked bundle graph does
not acquire more physical states merely because it contains more walks.

The subsequent [joint connection–section calculation](fiber-section-annealed.md)
sharpens this caveat: summing all connections factorizes the enlarged
ensemble. Full-holonomy conditioning retains an exact cycle-space
correction, but retaining endpoint sections versus actual short paths
can reverse the relative counts of two base shapes. Fixed-connection
multiplicity is therefore not by itself an emergent interaction.

## What upstream defines, and what the thin construction cannot count

InfraGaugeTheory's [section implementation](https://github.com/WolframInstitute/InfraGaugeTheory/blob/edd9bdca46b7838d6b3e940e8ae8cde90b60ef2c/InfraGaugeTheory/Kernel/Sections.wl)
requires a smooth section to map base edges to edges of the **total**
graph. A [connection and its horizontal leaves](https://github.com/WolframInstitute/InfraGaugeTheory/blob/edd9bdca46b7838d6b3e940e8ae8cde90b60ef2c/InfraGaugeTheory/Kernel/Connections.wl)
use a selected horizontal lift structure. These notions need not coincide
when the total graph has additional transverse edges.

Our current homogeneous total graph is thin: over a base edge $u-v$,
its only transverse edges are $i\mapsto U_{uv}(i)$. A global smooth
section is therefore parallel. On a connected base its count is

$$N_0(U)=\left|\bigcap_{\gamma}\operatorname{Fix}(H_\gamma)\right|.$$

For a cycle fiber $C_p$ and full holonomy image $D_p$, this is zero:
a nonidentity rotation has no fixed fiber vertex. Multiplying the fixed
point counts of separate loops would be wrong because their required
fixed vertices may disagree.

Nor does pure [transport-preserving subdivision](infragauge-foundations.md)
give a curvature-dependent degeneracy. Factoring one transport across
$n$ new edges gives $|\operatorname{Aut}(F)|^{n-1}$ labeled choices,
independent of the transport. They form one orbit under fresh local
frames. A parallel section, when it exists, extends uniquely. Thus
neither gauge-copy counting nor this subdivision alone escapes the
[uniform-measure obstruction](fiber-unprepared-curvature-bound.md).

## Derive two distinct coarse observables from existing graph paths

Keep the same total bundle graph. For an oriented base edge $u\to v$,
consider total-graph paths with exactly one horizontal crossing of that
edge and at most $r$ vertical steps, before or after the crossing. No
other base edge is used. This is an explicit, bounded-resolution
observer choice, not a consequence of the old evolution law.

There are two ways to retain these paths:

1. **Endpoint sections:** retain only whether at least one such path
   exists. This defines transverse edges of a coarse graph, to which
   the upstream smooth-section definition applies.
2. **Decorated lifts:** retain each distinct microscopic path. A section
   then also chooses one such path for every base edge. This is more
   data than a section and must not be silently substituted for it.

Let $A$ be the cycle-fiber adjacency matrix. At radius one the two
edge kernels, before applying the connection permutation, are

$$\boxed{C_1=I+A,\qquad B_1=I+2A.}$$

The factor two is counted, not chosen: a vertical step can occur before
or after the horizontal crossing. Those two actual paths have the same
endpoints, so the endpoint observer counts them only once.

More generally, for $p>2r$,

$$C_r(i,j)=\mathbf1_{d_{C_p}(i,j)\le r},\qquad
B_r=\sum_{j=0}^{r}(j+1)A^j.$$

The $j+1$ factor is the possible position of the one horizontal step.
All vertical walks, including backtracks, are counted. Their row sums
are respectively $2r+1$ and $1+r2^{r+1}$. At radius zero both reduce to
the original thin transport.

For either kernel $K$, the exact global count is

$$\boxed{Z_K(U)=\sum_{s:V(B)\to V(F)}
\prod_{u\to v}K\big(U_{uv}s_u,s_v\big).}$$

For $C_r$ this counts compatible sections, with each factor zero or one.
For $B_r$ it counts sections together with their edge-path decorations.
Fiber automorphisms commute with $A$, so relabeling local frames and
the section variables leaves this tensor contraction unchanged. This
is a gauge-invariant integer, not an assigned Boltzmann factor.

## An exact two-loop calculation with full noncommuting image

Take a theta graph: two endpoints joined by three internally disjoint
paths of lengths $L_0,L_1,L_2$. Gauge-fix their total transports to

$$T_0=1,\qquad T_1=r_0,\qquad T_2=r_\delta,
\qquad r_a(x)=-x+a\pmod p.$$

For prime $p$ and $\delta\ne0$, the two reflection holonomies generate
all of $D_p$, because $r_0r_\delta$ is the nonzero rotation $z_{-\delta}$.
Both individual loop conjugacy classes are reflections, regardless of
$\delta$. Their relative product is the curvature information at issue.

Let $k_L(a)=(K^L)_{0,a}$ and let $S$ be the row sum of $K$. Summing the
internal section variables along each arm gives

$$Z_K(\delta)=\sum_{x,y\in\mathbb F_p}
k_{L_0}(y-x)\,k_{L_1}(y+x)\,k_{L_2}(y+x-\delta).$$

The change of variables $u=y-x,v=y+x$ is bijective because $p$ is odd.
Symmetry and convolution then give

$$\boxed{Z_K(\delta)=S^{L_0}k_{L_1+L_2}(\delta).}$$

In contrast, the two separate reflection-loop counts are
$S^{L_0+L_1}$ and $S^{L_0+L_2}$, independent of $\delta$.
Their product cannot recover the joint count. Shared endpoint and path
variables have to be glued before summation.

For $p=17$ and three length-three arms, the actual unweighted total
graph has 136 vertices and 289 edges. Counting its permitted paths and
contracting the resulting edge matrices gives:

| Relative shift | Radius-one endpoint sections | Radius-one decorated lifts |
| ---: | ---: | ---: |
| 1 | 3402 | 301500 |
| 2 | 2430 | 247500 |
| 6 | 27 | 8000 |
| 7 | 0 | 0 |

Each individual reflection loop has 729 endpoint sections, or 15625
decorated lifts, in every row. Radius-zero joint counts are all zero
although each individual thin loop has one parallel section.
The exact count also matches direct graph contraction on unequal arms
$(2,3,4)$; the result is not a symmetry assumption about equal paths.

## A conditional count law, not an observed dynamical distribution

Suppose, as an **additional model assumption**, that microscopic states
are connection–section pairs, or connection–decorated-lift pairs, and
that those pairs are counted uniformly within the stated two-reflection
family. Only under that assumption does forgetting the extra data give

$$\Pr(\delta=a\mid\delta\ne0)
=\frac{k_M(a)}{S^M-k_M(0)},\qquad M=L_1+L_2.$$

The full-image restriction excludes $\delta=0$. The remaining gauge
orbits identify $\delta$ and $-\delta$ and have equal multiplicity.
Indeed, the common centralizer of the two distinct reflections is
trivial. Thus the bias is not a count of fresh frame copies.

These are counts on a fixed labeled base. Quotienting symmetries of
the whole base–connection–section object is another operation, not
implicitly included here. The subsequent
[reconfiguration calculation](fiber-section-reconfiguration.md) evaluates
that quotient and shows that uniform section-orbit counting gives a
different conditional fraction.

At $M=6,r=1$, with no wraparound, the unit-distance fractions are

$$\Pr(d(\delta)=1)=
\begin{cases}
3/7,&\text{endpoint-section counting},\\
603/1598,&\text{decorated-lift counting}.
\end{cases}$$

These are approximately $0.428571$ and $0.377347$. They remain the same
at $p=65537$, whereas uniform nonzero distance classes would give
$1/32768$. This contrast is between **different explicitly specified
ensembles**, not a measured improvement in the old simulation. Radius
two changes the fractions again, to approximately $0.243045$ and
$0.267379$; the resolution and retained multiplicities matter.

## Quadratic mismatch cost from counting, and exact coarse composition

Normalize a kernel by its row sum and let $\nu$ be the variance of its
one-edge integer displacement. At radius one,

$$\nu_C=2/3,\qquad \nu_B=4/5.$$

For fixed radius, $M\to\infty$, $p/\sqrt M\to\infty$, and
$\delta=O(\sqrt M)$, the exact Fourier coefficient has the asymptotic

$$\frac{k_M(\delta)}{S^M}
\sim\frac{1}{\sqrt{2\pi\nu M}}
\exp\left(-\frac{\delta^2}{2\nu M}\right).$$

For example, the two normalized radius-one Fourier symbols are
$(1+2\cos\theta)/3$ and $(1+4\cos\theta)/5$. Each expands as
$1-\nu\theta^2/2+O(\theta^4)$ and has modulus strictly below one away
from zero. The small-angle saddle gives the displayed Gaussian; the
condition on $p$ removes significant wrapped images. Consequently

$$\boxed{-\log\frac{Z_K(\delta)}{Z_K(0)}
=\frac{\delta^2}{2\nu M}+o(1).}$$

Here $Z_K(0)$ is a mathematical reference count at a fixed based
connection, not a full-image state or a gauge-orbit probability assigned
to that excluded configuration. At $M=100$, the exact endpoint-section
log ratio for $\delta=8$ is $0.476980$, against the quadratic value
$0.48$. The corresponding decorated-lift comparison at $\delta=9$ is
$0.502574$ against $0.50625$.

This is an entropy-like logarithm of a count. It has not been identified
with physical energy, elapsed time, a quantum action, or a binding force.
The distance is in the supplied fiber, not Euclidean molecular space.

Eliminating a degree-two base vertex composes edge kernels exactly:
$K^{m_1}K^{m_2}=K^{m_1+m_2}$. It does not generally yield an unweighted
coarse adjacency. For example, $(I+A)^2$ retains multiple intermediate
choices that the Boolean radius-two relation discards. Subdividing an
edge and assigning the same detour budget to each new piece therefore
changes the count. A resolution-independent interpretation would need
an inherited additive microscopic budget or a derived scaling law.
Eliminating higher-degree vertices generally creates higher-arity
compatibility tensors rather than independent edge factors.

## Consequence and remaining physical obligation

There is now an explicit, gauge-invariant bridge from fiber adjacency
and shared-section compatibility to a relative-curvature-dependent
multiplicity. It survives a full noncommuting holonomy image and sees
information absent from individual loop classes. The quadratic form
arises from exact integer counting and a controlled long-path limit.

Promoting section labels to physical state variables would add
gauge-coupled degrees of freedom. Such gauge–matter models are already
an established subject; see [Fradkin and Shenker](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.19.3682).
The present calculation does not newly derive matter, Higgs physics,
or a fundamental gauge action. Its useful content here is the explicit
graph construction, shared-loop formula, and distinction between
section, path, and physical-state counting.

The next requirement is a raw rewrite construction whose actual states
or declared histories project onto these compatible configurations,
with correct multiplicities. Until that exists, changing update rates
to favor $Z_K(U)$ would merely install the desired bias. The existing
simulation and its probability law have deliberately been left unchanged.

The [exact calculation](../tools/fiber_section_multiplicity.py) builds
the total graphs and counts their restricted paths directly; the
[saved results](../data/fiber-section-multiplicity.json) also contain
the separate convolution calculation and finite-size log ratios.
