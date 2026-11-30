# What survives when connections and sections are both counted?

The [fixed-connection section count](fiber-section-multiplicity.md)
depends on relative curvature. That does not establish an interaction
in a model where the connection itself varies. Summing both variables
gives an exact factorization; imposing full dihedral holonomy then gives
a precisely identifiable cycle-space correction.

These are calculations in a **hypothetical enlarged ensemble**, not
changes to the original evolution. The original charge condition
$Q=F$ is not imposed here. Geometry, cycle fibers, detour radius, and
the choice to retain sections or decorated paths are supplied inputs.
No probability law for bare rewrites follows just from these counts.

## The unconstrained joint count factorizes exactly

Fix a connected, labeled base graph with $V$ vertices and $E$ edges,
and a cycle fiber of odd prime size $p$. Write

$$U_e(x)=s_ex+a_e\pmod p,\qquad s_e\in\{+1,-1\}.$$

Let $K(d)=K(-d)$ be a nonnegative integer displacement kernel on the
fiber, with row sum $S=\sum_dK(d)$. The graph-path construction at
radius one gives two distinct counts:

$$K_C(0)=K_C(1)=K_C(-1)=1,\quad S_C=3,$$

$$K_B(0)=1,\quad K_B(1)=K_B(-1)=2,\quad S_B=5.$$

$C$ retains section endpoints; $B$ retains each actual short path,
including whether its vertical step precedes or follows the horizontal
crossing. All other weights are zero, with $p\ge5$ in these examples.

For a section $\sigma$, introduce the covariant residual

$$d_e=\sigma_v-s_e\sigma_u-a_e.$$

For every choice of $(\sigma,s,d)$ there is exactly one connection,
$a_e=\sigma_v-s_e\sigma_u-d_e$. Consequently

$$\boxed{Z_{\mathrm{joint}}
=\sum_{\sigma,s,a}\prod_eK(\sigma_v-s_e\sigma_u-a_e)
=p^V(2S)^E.}$$

Under the additional assumption of uniform joint microscopic counting,
section vertices are independent uniform variables, edge signs are
independent uniform variables, and residuals are independent with
distribution $K(d)/S$. Path multiplicities are included for $B$.

The local frame translation $g_v(x)=x-\sigma_v$ sets the section to
zero and turns the connection into

$$U'_e(x)=s_ex-d_e.$$

Thus the small covariant displacement comes directly from the specified
compatibility relation. Its convolution can produce a Gaussian count,
but that is not an independently generated restoring force.

For any gauge-invariant sector restriction $\mathcal C$, the exact
remaining expression is

$$Z_{\mathcal C}=p^V\sum_{s,d}
\mathbf1_{\mathcal C}(s,-d)\prod_eK(d_e).$$

The indicator can introduce correlations. In particular, the product
law must not be applied to the original charge-constrained dynamics.

### Removing local frame copies does not restore a geometry dependence

After setting the section to zero, the remaining frames are reflections
$\tau_v=\pm1$ fixing zero. They act by

$$s_e\mapsto\tau_vs_e\tau_u,\qquad d_e\mapsto\tau_vd_e.$$

A fixed connection requires equal $\tau$ across each edge. Connectivity
leaves only the identity and the constant reflection as possible
contributors to the orbit count. The identity fixes $(2S)^E$ states.
For endpoint sections, the constant reflection fixes $2^E$ states:
arbitrary signs and zero residuals. For actual decorated paths, it also
fixes $2^E$: only the path with no vertical steps is fixed on each edge.
A zero-net-displacement walk with vertical steps is not a fixed path.

For the two graph-derived ensembles above, Burnside counting gives

$$\boxed{N_{\mathrm{local\ frame\ orbits}}
=\frac{(2S)^E+2^E}{2^V}.}$$

This depends only on $V,E$, not the arrangement of the edges. It is
not a quotient by base-graph automorphisms. Arbitrary weighted kernels
would require specifying how their decorations transform before using
this orbit formula. Uniform labeled states and uniform orbits also
remain different measures when stabilizers vary.

## Full holonomy becomes an exact signed-incidence problem

Let $\beta=E-V+1$ be the cycle rank. Vertex sign changes divide edge
sign assignments into $2^\beta$ classes. Choose representatives with
positive signs on a spanning tree, and denote a class by $\eta$.
The zero class has positive sign around every loop and cannot generate
the full nonabelian group $D_p$.

For a nonzero class define

$$ (D_\eta x)_e=x_v-s_ex_u,\qquad
Z_\eta=\sum_{x\in\mathbb F_p^V}\prod_eK((D_\eta x)_e).$$

Here $x$ is a **parallel point of the connection**, not the coarse
section $\sigma$ already set to zero. For $U'_e(x)=s_ex-d_e$, it
satisfies $D_\eta x=-d$.

A negative-sign loop makes $D_\eta$ injective over an odd field:
tree transport determines all $x$ from one root value, and a negative
loop forces $x_{\mathrm{root}}=-x_{\mathrm{root}}$, hence zero in the
homogeneous problem. Therefore $Z_\eta$ is exactly the weighted count
of residual assignments admitting a parallel point, with no multiple
counting.

For prime $p$, a holonomy subgroup containing a reflection is either
that order-two reflection subgroup or all of $D_p$. Two distinct
reflections generate a nonzero rotation, and every nonzero rotation
generates the prime-order rotation subgroup. A reflection subgroup
fixes one fiber vertex; full $D_p$ fixes none. Hence

$$\boxed{\Pr(\operatorname{Hol}=D_p)
=2^{-\beta}\sum_{\eta\ne0}
\left(1-\frac{Z_\eta}{S^E}\right).}$$

This formula holds on every connected base in the stated ensemble.
It is not specific to theta graphs. Composite fiber sizes need a
different subgroup classification.

### The dual calculation has dimension equal to cycle rank minus one

Set

$$\phi(k)=S^{-1}\sum_dK(d)e^{2\pi i kd/p}.$$

Fourier expansion of each edge kernel and summation over vertex values
give

$$\boxed{\frac{Z_\eta}{S^E}
=p^{-(\beta-1)}
\sum_{j\in\ker D_\eta^T}\prod_e\phi(j_e),\qquad\eta\ne0.}$$

Indeed, vertex summation annihilates every Fourier assignment except
$D_\eta^Tj=0$. Since $D_\eta$ has rank $V$, its transpose kernel has
dimension $E-V=\beta-1$. This replaces a $p^V$ vertex contraction by
a $p^{\beta-1}$ cycle-space sum **per nonzero sign class**. There are
still $2^\beta-1$ such classes, so it is not a generic efficient method
for dense, many-loop graphs.

This also connects directly to the signed incidence map in the
[section reachability calculation](fiber-section-reconfiguration.md).
Here the obstruction is over $\mathbb F_p$; the earlier local-move
classification was over the integers and retained a torsion factor.
They must not be identified without that change of coefficients.

For a single independent loop, $\beta=1$, the map is square and
invertible in its negative sign class. Thus $Z_\eta=S^E$ and the
full-image probability is zero, as it must be: one generator cannot
generate $D_p$.

## Two-loop geometry: the counting preference can reverse

Write $k_L=K^{*L}$ for cyclic convolution and
$\kappa_L=k_L(0)/S^L$. On a theta graph with arm lengths $L_0,L_1,L_2$,
the three nonzero sign classes give

$$\Pr_{\theta}(D_p)=\frac34-
\frac{\kappa_{L_0+L_1}+\kappa_{L_0+L_2}+\kappa_{L_1+L_2}}4.$$

On two loops of lengths $L_1,L_2$ sharing one vertex,

$$\Pr_{\infty}(D_p)=\frac34-
\frac{\kappa_{L_1}+\kappa_{L_2}+\kappa_{L_1+L_2}}4.$$

Compare a theta with three length-two arms to two triangles sharing
one vertex. Both have $V=5,E=6$. At $p=17$, exact enumeration gives:

| Microscopic alternatives | All local-frame orbits, either base | Full-image theta orbits | Full-image two-triangle orbits |
| --- | ---: | ---: | ---: |
| Endpoint sections | 1460 | 837 | 834 |
| Decorated short paths | 31252 | 18000 | 18892 |

Full-image states have trivial fiber stabilizer, so their reduced
counts divide by $2^V$ exactly. The respective full-image fractions of
the **labeled** ensembles are $31/54$ versus $139/243$, and $72/125$
versus $9446/15625$. Those fractions are not the full-orbit counts
divided by the all-orbit counts.

Endpoint counting slightly favors the theta; retaining the actual
short paths favors the two triangles. This is not observed geometry
selection. It demonstrates why the microscopic alternatives and their
measure must be derived before either shape preference is physical.

For a third independent loop, direct enumeration on $K_4$ agrees with
the general signed-incidence formula. At $p=17$ the full-image fractions
are $22/27$ for endpoints and $2601/3125$ for decorated paths, giving
2376 and 52020 local-frame orbits respectively. This comparison uses
direct vertex contractions and independently generated raw holonomies,
not just the two-loop return formulas.

## Loop observables and the role of the connecting path

In the unrestricted product ensemble, a simple loop with $L$ distinct
edges has exact holonomy distribution

$$\Pr(H_\gamma=(s,a))=\frac{k_L(a)}{2S^L}.$$

For the nontrivial two-dimensional dihedral character,
$\chi_k(s,a)/2=\mathbf1_{s=+1}\cos(2\pi ka/p)$, this gives

$$\boxed{\mathbb E[\chi_k(H_\gamma)/2]=\tfrac12\phi(k)^L.}$$

This is a perimeter dependence, not an area law or a physical string
tension. Gauge-invariant observables of individually based,
edge-disjoint loops are independent here. Full-image conditioning,
shared edges, or an observable explicitly involving a connecting path
change that statement.

For two disjoint loops connected by $R$ other edges, condition their
holonomies to be reflections $r_a,r_b$. If connector transport is
$T=(s,c)$, the relative based product is

$$r_aT^{-1}r_bT=z_\Delta,\qquad\Delta=a-sb+2sc.$$

Symmetry of the independent residuals gives

$$\mathbb E[\cos(2\pi k\Delta/p)\mid r_a,r_b\text{ are reflections}]
=\phi(k)^{L_1+L_2}\phi(2k)^R.$$

The conditioning means reflection types only, not fixed axes. In
particular the coincidence probability is

$$q_R=\frac{\sum_{a,b:\ a+2b=0\ (\mathrm{mod}\ p)}
k_{L_1+L_2}(a)k_R(b)}{S^{L_1+L_2+R}},$$

and full-image probability for this dumbbell graph is

$$\Pr(D_p)=\frac34-
\frac{\kappa_{L_1}+\kappa_{L_2}+q_R}{4}.$$

The connector is part of the measured observable. Its length dependence
does not establish an interaction energy or a force between the loops.

## A controlled long-path consequence

Keep $p$ and the coarse base fixed, and subdivide each coarse edge into
an increasingly long path carrying the same independent microscopic
kernel. For the two radius-one kernels, $K^L/S^L$ tends to the uniform
law on the finite cycle: $\phi(0)=1$ and $|\phi(k)|<1$ for every
nonzero Fourier mode. Coarse signs also remain independent uniform.

In a nonzero sign class the limiting uniform residual vector lies in
$\operatorname{im}D_\eta$ with probability $p^V/p^E=p^{1-\beta}$.
For $\beta\ge1$,

$$\boxed{\lim\Pr(\operatorname{Hol}=D_p)
=(1-2^{-\beta})(1-p^{1-\beta}).}$$

It is zero on trees as well. The normalized full-image fraction loses
its detailed path-shape dependence in this limit. This is a finite-fiber
mixing limit under the specified counting measure, not a continuum
spacetime or quantum limit. Different simultaneous limits of $p$ and
path lengths require separate analysis.

## What this rules out, and what remains to derive

Fixed-connection multiplicities alone do not establish collective
physics after connections are summed. In this ensemble, the
unrestricted sum factorizes; the full-holonomy condition contributes a
calculable global cycle constraint; and changing retained microscopic
data can reverse the apparent shape preference.

The next physical obligation is still a rewrite-level origin for the
extra section/path states and their counting or history measure. A
further force claim would require actual coupled evolution and an
observable response, not an assigned rate favoring the counts above.
The original simulation, its charge restriction, and its update rules
have not been modified.

The [exact enumeration](../tools/fiber_section_annealed.py) and
[saved counts](../data/fiber-section-annealed.json) record the two-loop
comparisons, signed-incidence contractions on $K_4$, loop histograms,
and separated-reflection return probabilities.
