# Collective shape memory survives complete internal-node turnover

There is now a dynamical result in the actual reassociation process,
not just in a passive lineage label or a static geometric probe.
The sum of root-to-leaf depths retains memory on a diverging timescale,
while every original non-root internal node can have been replaced.
The claim follows from exact generator and counting formulas and is
also visible in direct raw-tree evolution.

This is collective persistence of **one global geometric observable**.
It does not establish that the whole shape remains unchanged, that a
localized object survives, or that the model produces physical particles.
The root and boundary leaves remain fixed under this rule family.

The follow-up [boundary metric memory calculation](rewrite-metric-memory.md)
now strengthens this scalar statement to control average squared
distortion of all scaled boundary distances, including a comparison
with independently drawn trees on the same ordered boundary.

## The unchanged rule and the observable

Use every local reassociation
$((A B)C)\leftrightarrow(A(B C))$ at rate one per valid match. For an
$n$-leaf tree there are always $n-2$ matches. Thus the positive generator
on the complete state graph is

$$L=(n-2)I-A_{\mathrm{rewrite}},\qquad G=-L.$$

The stationary distribution is uniform over the $C_{n-1}$ rooted
ordered binary trees, with $C_j=\binom{2j}{j}/(j+1)$. No energy,
restoring force, or rate favoring particular shapes has been introduced.

Let

$$S(T)=\sum_{\text{boundary leaves }i}\operatorname{depth}_T(i).$$

Equivalently, sum the number of descendant leaves over all internal
nodes, including the root. This is an intrinsic rooted-tree observable
and is unchanged by arbitrary internal vertex renaming.

In a forward local event, write $a,b,c$ for the leaf counts of $A,B,C$.
Leaves in $A$ move one edge closer to the root, leaves in $C$ one edge
farther away, and the other depths stay fixed. Therefore

$$\boxed{\Delta S=c-a.}$$

This increment is calculated from the actual event. It is not a
separately imposed reduced equation of motion.

## Exact stationary moments and the Dirichlet form

Define

$$b_n=\frac{4^{n-1}}{C_{n-1}}.$$

For $n\ge4$, direct Catalan counting gives

$$\mu_n=\mathbb E S=b_n-n,$$

$$\boxed{V_n=\operatorname{Var}S
=\frac{10n^3-3n^2-n}{3}-\frac{n+1}{2}b_n-b_n^2,}$$

and, for the rate-one generator,

$$\boxed{\mathcal E_n=\langle S,LS\rangle_\pi
=\frac{(n+3)b_n-6n^2+2n}{4}.}$$

The Dirichlet form is half the stationary sum of squared increments
over **all** directed events. It is not a proposed physical energy.

Here is one derivation. Let
$T(z)=\sum_{n\ge1}C_{n-1}z^n=(1-\sqrt{1-4z})/2$, and write
$D=z\,d/dz$. Let $P,Q$ sum $S,S^2$ over trees respectively, and let
$E$ sum the unnormalized Dirichlet contributions. Splitting at the root
and using $S=S_A+S_B+n$ gives

$$P=2TP+D(T^2),$$

$$Q=2TQ+2P^2+4D(TP)+D^2(T^2).$$

For the event contribution, sum $(c-a)^2$ over the three subtrees.
The two rotation directions and the factor one-half in the Dirichlet
form give

$$E=2TE+2T\big(TD^2T-(DT)^2\big).$$

With $s=\sqrt{1-4z}$, the resulting generating functions are

$$Q=-\frac{s}{8}+\frac18+\frac1{8s}+\frac1{2s^2}
-\frac5{8s^3}-\frac5{8s^4}+\frac5{8s^5},$$

$$E=\frac{s}{16}-\frac3{16}+\frac1{8s}+\frac1{8s^2}
-\frac3{16s^3}+\frac1{16s^4}.$$

Extracting coefficients and dividing by $C_{n-1}$ yields the formulas
above. Full state enumeration through nine leaves independently gives
the same rational means, variances, and event sums.

## A diverging memory scale without a protected patch

The leading terms are

$$V_n\sim\left(\frac{10}{3}-\pi\right)n^3,
\qquad \mathcal E_n\sim\frac{\sqrt\pi}{4}n^{5/2}.$$

Let $f=S-\mu_n$ and define its normalized stationary autocorrelation

$$R_n(t)=\frac{\langle f,e^{-tL}f\rangle_\pi}{V_n}.$$

Reversibility expresses this as a positive weighted sum of decaying
exponentials. The weighted mean eigenvalue is
$r_n=\mathcal E_n/V_n$. Convexity of $e^{-t\lambda}$ therefore gives

$$\boxed{R_n(t)\ge e^{-r_nt}\quad\text{for every }t\ge0.}$$

Consequently

$$\boxed{\tau_S=\int_0^\infty R_n(t)\,dt
\ge\frac{V_n}{\mathcal E_n}
\sim c\sqrt n,\qquad
c=\frac{4(10/3-\pi)}{\sqrt\pi}=0.432712377\ldots.}$$

The full relaxation time $1/\lambda_1(L)$ is at least this large as
well. This is a lower bound, not a proof that either time is asymptotic
to $c\sqrt n$, or that the scalar $S$ describes the slowest mode.

The same statement can be phrased directly in terms of shape changes:

$$\boxed{\frac{\mathbb E[(S_t-S_0)^2]}{V_n}
=2(1-R_n(t))\le2(1-e^{-r_nt})\le2r_nt.}$$

Thus on any stationary time sequence $t_n=o(\sqrt n)$, the change in
$S$ vanishes relative to its equilibrium fluctuation scale. This is
a result about actual raw evolution, not motion of observer marks.

## Meanwhile, the original internal nodes disappear

Every surviving original non-root internal node has one parent edge.
The rotation at that edge deletes that node and produces a fresh one,
at rate one. Other rotations preserve the node's identity. The set
of surviving original nodes therefore has the exact generator of
independent rate-one deaths, regardless of the evolving tree shape.

If $N_{\mathrm{old}}(t)$ is their number, then

$$N_{\mathrm{old}}(t)\sim\operatorname{Binomial}(n-2,e^{-t}),$$

$$\boxed{\Pr(N_{\mathrm{old}}(t)=0)=(1-e^{-t})^{n-2}.}$$

This law holds from any initial tree. Reappearance of the same clade
does not resurrect a deleted node. For $n\ge3$, deleting every original
non-root internal node also entails consuming every original ternary
relationship: each deleted node's outgoing relationship is consumed,
and the root relationship must have changed to remove or move its
original internal child. Root and leaf vertices themselves persist.

Combining the turnover law with the stationary shape bound gives, for
any $\delta>0$,

$$\boxed{\Pr\left(N_{\mathrm{old}}(t)=0,
\ |S_t-S_0|\le\delta\sqrt{V_n}\right)
\ge1-(n-2)e^{-t}
-\frac{2(1-e^{-r_nt})}{\delta^2}.}$$

At $t_n=(1+\epsilon)\log n$, with fixed $\epsilon>0$, the right side
tends to one. Hence, with probability tending to one, every initial
non-root internal node has been replaced while the depth sum remains
close on its natural fluctuation scale.

This is a precise distinction between microscopic survival and
collective memory. It does not say that every microscopic correlation,
every distance, or the complete geometry is retained.

## Direct stationary evolution

The experiments start from exact uniform Catalan trees using
[Rémy's growth construction](https://www.numdam.org/item/ITA_1985__19_2_179_0/).
It is used only for initialization, not as the subsequent physical rule.
At each growth step choose an existing vertex uniformly, insert a new
parent and leaf, and choose the child orientation fairly. Deleting the
last inserted leaf reverses the construction uniquely on birth-labelled
trees. Every unlabelled ordered shape has the same number of such
leaf labelings, giving the uniform shape distribution.

After initialization, every permitted reassociation remains enabled.
The total event rate is $n-2$, so the number of events up to a specified
time is sampled as Poisson with mean $(n-2)t$, followed by that many
uniform match choices. The mutable implementation follows the raw
replacement exactly; reusing storage for a fresh node does not preserve
its original-node identity flag.

The runs below use $t=2\log n$. Autocorrelation is estimated via the
stationary identity $R=1-\mathbb E[(S_t-S_0)^2]/(2V_n)$, using the
exact variance. Errors are one standard error over independent runs.

| Leaves | Independent runs | All original non-root internal nodes replaced | Depth-sum autocorrelation |
| ---: | ---: | ---: | ---: |
| 128 | 1024 | 99.32% | $0.461\pm0.028$ |
| 512 | 1024 | 99.90% | $0.650\pm0.018$ |
| 2048 | 1024 | 100% | $0.777\pm0.011$ |
| 8192 | 512 | 100% | $0.868\pm0.010$ |
| 32768 | 256 | 100% | $0.932\pm0.006$ |

These runs contain 289,721,991 actual reassociation events. The reported
100% values are finite-sample frequencies, not a claim that turnover is
certain at finite time. At the largest size the exact correlation lower
bound is $0.76544$; the observed mean-square-change estimate is
$0.13556\pm0.01276$ times the stationary variance.

The saved data also retain the direct centered-product correlation
estimator. It is noisier: at the largest size it gives
$1.028\pm0.091$, consistent with the difference-based estimate within
sampling uncertainty. It is not clipped to one or interpreted as a
physical correlation exceeding one. The initial depth-sum sample mean
there is 2.41 standard errors above its exact mean; this fluctuation is
retained in the record.

Small complete generators provide a separate dynamical check. From
four through nine leaves, the normalized integrated correlation times
are approximately $0.500,0.655,0.816,0.981,1.148,1.317$, while the full
relaxation times are $0.724,1.000,1.302,1.622,1.955,2.299$. These small
sizes do not establish an asymptotic exponent.

## Relation to known mixing results and the remaining gap

This is a classical rotation/triangulation-flip chain. Its slow mixing
is a substantial existing research subject, not a new discovery of this
repository. The [2026 transport-flow result](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ICALP.2026.12)
gives a $\widetilde O(n^2)$ relaxation and mixing upper bound for the
lazy, one-proposal-per-step chain and discusses the conjectured
$\Theta(n^{3/2})$ relaxation scale.

For our leaf-count convention, the lazy transition matrix is
$P=I-L/[2(n-2)]$. Thus its relaxation time is exactly $2(n-2)$ times
ours. The bound above gives an order-$n^{3/2}$ lower bound in those
units. It does **not** improve the cited state of the art or resolve
the conjecture. The useful addition to this program is the explicit
observable calculation and its joint guarantee with raw-node turnover.

Nor is there a closed one-variable dynamics for $S$. Already at four
leaves, $(((ab)c)d)$ and $((a(bc))d)$ both have $S=9$, but their
instantaneous drifts are respectively $-1$ and $0$. A continuum
stochastic equation for this statistic would require a separate limit
and treatment of the unresolved geometry.

The result is a controlled example of collective geometric persistence
under microscopic replacement. It remains a global fluctuation on a
supplied rooted-tree rule family—not a localized moving structure,
emergent three-dimensional spacetime, quantum field, or molecule.
Further work should distinguish such collective modes from persistent
local structure rather than simply run larger versions of this known
flip chain.

The [exact formulas and raw evolution](../tools/rewrite_collective_memory.py)
and [saved run endpoints, seeds, and finite-generator results](../data/rewrite-collective-memory.json)
record the evidence. The original fixed-mesh gauge dynamics and its
rules were not changed.
