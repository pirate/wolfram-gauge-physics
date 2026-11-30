# Finite-fiber population law and spatial organization

Continuing the original finite raw-link dynamics after additional equalities
appear gives sustained reactions. The new mathematical result is an exact
population reference, its dilute scaling limit, and reaction-rate averages
derived from the existing rules. These distinguish activity from binding.

Everything below concerns the supplied triangular two-torus, prime cycle
fibers, and the existing reversible rule bank. Neither the spatial dimension
nor a quantum or molecular dynamics has been derived. No energy, attraction,
source process, or replacement population dynamics is added.

## Exact count in the preserved sector

Let the fiber be the cycle graph $C_p$, with odd prime $p$. Its automorphisms
are the already derived $D_p$: $p$ rotations and $p$ reflections. Denote the
identity by $E$, reflections by $R$, and nonidentity rotations by $Z$; their
charges are $0,1,2$. On $F$ faces at total charge $Q=F$,

$$N_E=N_Z=K,\qquad N_R=F-2K.$$

Restrict to full based-loop image $D_p$ with at least one reflection face.
The original moves preserve this sector. A reaction retains a reflection;
the other rules preserve its presence. The loop image is preserved by the
word moves and their inverses. For the angular moves, an affected $R/Z$
pair already generates all of $D_p$, since $p$ is prime, and the forbidden
zero endpoint is not crossed. The allowed populations are
$0\le K<F/2$.

After rooted tree gauge, the torus has two handle variables and one
surface-product relation among its face holonomies. For a specified
ordered category field with $K=k$ and $N_R>0$, its canonical connection
count before full-image filtering is

$$4p\,p^{F-2k}(p-1)^k.$$

To see this, use central convolution of the face category sums with the
handle commutator count. The trivial and sign characters contribute
equally, since $N_R$ is even. Every two-dimensional dihedral character
vanishes on reflections, so these terms vanish. The category factors for
the remaining terms are $1,p,p-1$, and the handle prefactor is $2p$.
This uses the classical finite-group surface-counting framework, as in
[Snyder's account of Mednykh's formula](https://arxiv.org/abs/math/0703073),
not a new general character identity.

If $k>0$, a rotation and reflection already force full image. At $k=0$,
subtract the $p$ proper single-reflection subgroups, each admitting four
handle assignments. Thus, after removing the common $4p$ factor and
counting the possible category placements, the exact population weights are

$$\boxed{w_0=p^F-1,\qquad
w_k=\frac{F!}{k!^2(F-2k)!}\,p^{F-2k}(p-1)^k,
\quad 1\le k<F/2.}$$

Normalize by $\sum_jw_j$ to obtain $\pi(K=k)$. Restoring the non-root
vertex frames multiplies every weight by $(2p)^{V-1}$ and cancels from
probabilities. These are connection multiplicities, not an independently
chosen probability on face labels. Direct group-product and handle
convolution also gives the canonical counts in 20 small cases.

The uniform connection measure on this invariant sector is stationary
under the original state-independent schedule. This does **not** prove
irreducibility or that the seeded trajectories sample the entire sector.

## Density and fluctuations at fixed fiber size

For $x=k/F$, Stirling's formula gives the log weight per face, up to
terms vanishing with volume:

$$s_p(x)=-2x\log x-(1-2x)\log(1-2x)
+(1-2x)\log p+x\log(p-1).$$

Its second derivative is strictly negative:

$$s_p''(x)=-\frac2x-\frac4{1-2x}.$$

The unique maximizer and leading variance are therefore

$$\boxed{\frac KF\longrightarrow x_p
=\frac{\sqrt{p-1}}{p+2\sqrt{p-1}},\qquad
\frac{\operatorname{Var}_\pi K}{F}
\longrightarrow\frac{x_p(1-2x_p)}2.}$$

The first convergence is in probability under the stationary reference.
The variance follows by expanding $s_p$ quadratically around its interior
maximum; strict concavity suppresses the tails. The removed endpoint and
the $k=0$ subgroup correction do not affect this fixed-$p$ asymptotic.
In particular, the pair density is approximately $p^{-1/2}$ for large
$p$, not $p^{-1}$. This is a count-derived law, not a kinetic closure.

## A controlled few-defect limit

Take $F,p\to\infty$ with $F^2/p\to\zeta\in(0,\infty)$. For fixed $k$,

$$\frac{w_k}{p^F}
=\frac{(F)_{2k}}{(k!)^2}
\left(\frac{p-1}{p^2}\right)^k
\longrightarrow\frac{\zeta^k}{(k!)^2},$$

where $(F)_{2k}$ is a falling factorial; at $k=0$ the negligible
subgroup correction is understood. If $F^2(p-1)/p^2\le C$, these terms
are bounded by $C^k/(k!)^2$. This summable bound, also after multiplying
by any fixed power of $k$, justifies normalization and moment convergence.
Using the [modified Bessel series](https://dlmf.nist.gov/10.25.E2),

$$\boxed{\pi(K=k)\longrightarrow
\frac{\zeta^k}{(k!)^2I_0(2\sqrt\zeta)},\qquad
\mathbb E_\pi K\longrightarrow
\sqrt\zeta\,\frac{I_1(2\sqrt\zeta)}{I_0(2\sqrt\zeta)}.}$$

This is also the law of either of two independent Poisson counts with
mean $\sqrt\zeta$, conditioned on the counts being equal. It does not
associate a particular $E$ with a particular $Z$ or bind them in space.
Conditional on their counts, their positions are uniform disjoint subsets.
After rescaling the supplied torus, the dilute limit gives uniform point
sets conditional on equal populations.

Thus $p\gg F^2$ empties the reference of defects, whereas $p$ of order
$F^2$ retains a finite, nonzero expected number. For example, at target
$\zeta=4$, the limiting mean is $1.72705$. Exact finite means for
$(F,p)=(32,257),(128,4099),(512,65537)$ are $1.52678,1.67321,1.71348$;
their population total-variation distances from the limit are
$0.07729,0.01936,0.00489$.

This determines a few-defect **stationary scaling**, not a dynamical
continuum limit. The growing encounter times and hidden fiber relations
cannot be discarded when choosing a time scaling.

## Reaction averages derived from the local rules

Let $R=F-2k$ and $(a)_3=a(a-1)(a-2)$. The stationary conditional forward
and backward rates are

$$\boxed{\bar\lambda_+(k)=72F\frac{p-1}{p^2}
\frac{(R)_3}{(F)_3},\qquad
\bar\lambda_-(k)=72F\frac{k^2R}{(F)_3}.}$$

At $k=0$, multiply the forward expression by $p^F/(p^F-1)$; the
backward rate is zero. At the upper endpoint $R=2$, the forward rate
vanishes.

There are $3F$ rooted fans. A uniformly placed fan is $RRR$ with
probability $(R)_3/(F)_3$. Conditional on this pattern, its three
commonly based reflection labels are uniform before full-image filtering.
One way to establish the latter is to collapse the contractible fan:
the exterior still has a reflection, making the residual central
convolution constant on the required reflection product. The same
surface count therefore gives equal completions for every local triple.
The reaction guard $(a=b)\operatorname{xor}(b=c)$ has probability
$2(p-1)/p^2$, and supplies twelve changing channels. This gives
$\bar\lambda_+$. The removed proper-image states at $k=0$ have no such
changing channels, so filtering changes only the denominator.

A fan has one of each category with probability $6k^2R/(F)_3$.
Every such fan supplies four changing backward channels, independently
of its actual nonidentity rotation. This gives $\bar\lambda_-$.

The weights and rates satisfy the exact balance identity

$$w_k\bar\lambda_+(k)=w_{k+1}\bar\lambda_-(k+1).$$

This is stationary flux balance. It is **not** permission to replace
the raw dynamics by a birth-death chain for $K$: actual rates at the same
$K$ can differ with positions and hidden holonomies. The earlier
[constraint counterexamples](fiber-two-constraints.md) still apply.
In particular, formally rescaling these conditional means at
$p\sim F^2/\zeta$ suggests rates $72\zeta$ and $72k^2$ on time $F$;
that projected chain is not a proved limit of the original process.
The [encounter recurrence calculation](fiber-encounter-recurrence.md)
now makes one obstruction explicit: in the stopped newborn pair phase,
$T/F\to0$ in probability although $\mathbb E(T/F)\to1/72$.
Matching a mean lifetime would miss the rare excursions carrying it.

## A dynamical bound without population closure

The original schedule pairs each non-involutive move with its inverse
at the same rate; reaction and identity-exchange maps are involutions.
Its generator $G$ is therefore self-adjoint under the stationary
connection reference $\pi$. Set $f=K-\mathbb E_\pi K$,
$v=\operatorname{Var}_\pi K$, and
$a=\mathbb E_\pi\bar\lambda_+(K)$.
Only reactions change $K$, by one, so its Dirichlet form is exactly

$$\langle f,-Gf\rangle_\pi
=\tfrac12\mathbb E_\pi[\lambda_++\lambda_-]=a.$$

Write the stationary autocovariance as a spectral mixture,
$C_K(t)=\langle f,e^{tG}f\rangle_\pi
=v\int e^{-\lambda t}\,d\mu(\lambda)$,
where $\mu$ is a probability measure on nonnegative eigenvalues.
Its mean eigenvalue is $a/v$. Jensen's inequality gives

$$\boxed{\frac{C_K(t)}v\ge e^{-at/v},\qquad
\int_0^\infty\frac{C_K(t)}v\,dt\ge\frac va.}$$

This holds without irreducibility. A zero-eigenvalue component can make
the integral infinite; the inequality does not assert exponential decay.

In the few-defect scaling, put
$m_\zeta=\sqrt\zeta I_1(2\sqrt\zeta)/I_0(2\sqrt\zeta)$.
The limiting count law has $\mathbb E K^2=\zeta$, since shifting the
index in $\sum k^2\zeta^k/(k!)^2$ gives $\zeta I_0(2\sqrt\zeta)$.
The exact conditional rates and moment convergence then give

$$v\longrightarrow\zeta-m_\zeta^2,
\qquad Fa\longrightarrow72\zeta,
\qquad
\boxed{\frac{v/a}{F}\longrightarrow
\frac{\zeta-m_\zeta^2}{72\zeta}>0.}$$

Thus the stationary count correlation cannot relax on a time scale
smaller than order $F$ in this regime. This is a genuine constraint on
the full raw dynamics, not a consequence of assuming the projected
birth-death chain. It supplies a lower time scale, not an upper bound,
mixing theorem, or proof that time $F$ is sufficient.

## Spatial reference and unstopped evolution

The ordered-field count depends on populations, not positions. At fixed
$K=k$, the exact exchangeable expectations on the honeycomb dual are

$$\mathbb E[C_{EZ}\mid k]=\frac{3k^2}{F-1},\qquad
\mathbb E[C_{EE}+C_{ZZ}\mid k]=\frac{3k(k-1)}{F-1}.$$

For $s_f=q_f-1$ and any unit-modulus mode with $\sum_f\phi_f=0$,

$$\mathbb E\left[\left|\sum_fs_f\phi_f\right|^2\middle|k\right]
=\frac{2kF}{F-1}.$$

These follow by sampling the disjoint $E/Z$ positions without replacement.
They provide count-matched references, avoiding a spurious correlation
signal merely because a run contains more defects.

The finite experiments retain every original event, including newly
enabled reactions. Each condition has 32 trials, $\alpha=1$, and runs
to time 32. Initial states are uniform on the saved rank-four seeded
affine plane, conditioned only on its intended $Z$ being nonidentity;
other finite equalities are retained. This is uniform on that conditioned
plane, **not** a draw from the stationary sector. Four separate
globally clean-background controls remain at $F=32,128$. The clean
$F=512$ calculation was stopped during rare-event initialization; it
contributes no completed condition.

The following late measurements average the checkpoints $t=8,16,32$
within each trial. Errors are one standard error across trials; this
is not a continuous-time average. Contact ratios divide the mean observed
count by its count-matched reference mean.

| $F,p$ | Late mean $K$ | Exact stationary mean | $E/Z$ contact ratio |
| --- | ---: | ---: | ---: |
| $32,67$ | $3.042\pm0.121$ | $2.912$ | $1.070\pm0.109$ |
| $32,257$ | $1.635\pm0.111$ | $1.527$ | $1.266\pm0.188$ |
| $128,67$ | $12.125\pm0.192$ | $12.288$ | $1.006\pm0.052$ |
| $128,257$ | $6.760\pm0.173$ | $6.860$ | $0.878\pm0.068$ |
| $512,67$ | $48.958\pm0.421$ | $49.763$ | $1.023\pm0.020$ |
| $512,257$ | $28.729\pm0.424$ | $28.123$ | $1.061\pm0.049$ |

At $F=512$, the mean total reaction counts are $17,986.9$ and $6,390.0$.
The stationary rate formulas predict $18,136.6$ and $6,449.7$ reactions
over 32 time units. These comparisons include a seeded transient and
do not establish equilibration.

Reaction-center overlap between windows $[0,8)$ and $[16,32)$ is also
near the independent-uniform reference. At $F=512$, its normalized
values are $1.00055\pm0.00147$ and $1.00129\pm0.00589$. This probes
persistence at fixed locations, not moving objects or every kind of
spatial correlation.

There is a deviation worth retaining: the $F=32,p=257$ late charge-mode
power ratio is $0.860\pm0.043$; the clean control gives $0.890\pm0.043$.
The two ensembles share random seeds, so this is not independent
replication. Larger-volume ratios are closer to one. Finite sampling,
transients, hidden sectors, and real finite-volume correlations remain
possible explanations. It must not be silently summarized as perfect
agreement, nor labeled binding from this measurement alone.

## Consequence for the search

The finite model supplies its own continuing reactions and an exact
few-defect scaling. The present measurements do not show robust
positional enrichment beyond the exchangeable reference. The useful
next question is dynamical: do history-conditioned fiber relations
produce long-lived, localized correlations that survive comparisons
with the [nonbinding encounter baseline](fiber-dilute-encounter.md)?
Neither a long lifetime nor a high event count suffices.

The [stationary fiber-memory calculation](fiber-stationary-memory.md)
now removes the burn-in ambiguity and separates position memory from
hidden-holonomy memory. The full raw dynamics retains correlations
longer than even the position-retaining conditional projection.

Derivations and measurements:
[finite raw evolution](../tools/fiber_finite_organization.py),
[exact counts and reference calculation](../tools/fiber_finite_reference.py),
[uniform seeded runs](../data/fiber-finite-organization-uniform.json),
[clean-background controls](../data/fiber-finite-organization.json),
[count, flux, and spatial summaries](../data/fiber-finite-reference.json).
