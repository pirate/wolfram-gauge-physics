# An exact boundary branching law, and what it forgets

For the selected boundary-transparent growth family, the six boundary
return types have an exact autonomous stochastic evolution. Their
generator, mean equation, and fluctuations can be calculated from the
49 microscopic rules without fitting or a mean-field approximation.
The same closure fails for the full 152-rule catalogue.

There is also a caution for the gauge program: this exactly predictive
coarse observable can identify graphs of different genus. Closure of
an observer's dynamics is not equivalence of the underlying geometries,
and it does not establish gauge redundancy.

## Model and six types

Retain the pure-growth experiment from the
[growth classification](rewrite-growth-classification.md): one growth
clock of rate one per relationship, with uniform selection among the
49 rules having the original external cyclic return. There are no
reassociation or inverse events here. This is an explicitly restricted
rule family, not an emergently selected physical law.

For each relationship, cut its three ports and read the outside return
permutation $\eta$. Number the types in this order:

$$\big[\mathrm{id},\ (a\ b),\ (x\ a),\ (x\ a\ b),
\ (x\ b\ a),\ (x\ b)\big].$$

Let $N_i$ count relationships of type $i$, with indices $0$ through $5$,
and let $E=\sum_iN_i$.

Boundary-transparent growth has two useful properties. First, it does
not change the cyclic return connections at any surviving outside
relationship. Second, the types of the three new relationships depend
only on the old relationship's $\eta$ and the chosen output rule.
The surrounding ribbon paths can be replaced by their three-port
return permutation for this calculation, regardless of their lengths.

Explicitly, pair the fresh ports inside the output patch. At an old
boundary port, use $\eta$ to return to another boundary port, then
continue around the new triple's cyclic order. First returns to each
new relationship's three ports determine its context type. This is
sewing of actual port permutations, not an invented local equation.

Consequently, the count process is a six-type branching process. A
type-$i$ relationship is replaced by three offspring with an exactly
enumerated joint type distribution. Offspring types within an event
need not be independent.

## Exact generator and mean equation

Let $c^{(i,r)}\in\mathbb N^6$ be the offspring count vector for parent
type $i$ and rule $r$, with $\sum_j c_j^{(i,r)}=3$. For any function
$f$ of the counts,

$$\boxed{(\mathcal Gf)(N)=\sum_{i=0}^5\frac{N_i}{49}
\sum_{r=1}^{49}\left[f(N-e_i+c^{(i,r)})-f(N)\right].}$$

This is the full projected jump law, not just its first moment.
All offspring distributions and their rule multiplicities are saved.
Define $M_{ji}=49^{-1}\sum_r(c_j^{(i,r)}-\delta_{ji})$. Counting gives

$$\boxed{M=\frac1{49}
\begin{pmatrix}
26&6&12&30&0&12\\
22&26&18&22&22&18\\
25&17&19&25&19&23\\
0&0&0&-4&0&0\\
0&32&26&0&38&26\\
25&17&23&25&19&19
\end{pmatrix}.}$$

Columns specify the parent type. Every column sums to two, as every
event adds two relationships. In the declared continuous-time clock,

$$\boxed{\frac{d}{dt}\mathbb EN(t)=M\,\mathbb EN(t).}$$

At fixed population sizes, growth takes $E$ to $E+2$. Writing
$m_E=\mathbb EN$ at that size, the exact recursion instead is

$$m_{E+2}=\left(I+\frac ME\right)m_E.$$

For second moments, put $B_E=\mathbb E(NN^\top)$ and
$Q_i=49^{-1}\sum_r\delta^{(i,r)}\delta^{(i,r)\top}$, where
$\delta^{(i,r)}=c^{(i,r)}-e_i$. Then

$$\boxed{B_{E+2}=B_E+\frac{MB_E+B_EM^\top}{E}
+\frac1E\sum_i(m_E)_iQ_i.}$$

This gives finite-size uncertainty as well as the mean. The calculation
belongs to established multitype branching/balanced-urn mathematics;
see [Janson](https://arxiv.org/abs/1602.06203) for the general moment
framework. The model-specific step here is deriving a valid projection
and its coefficients from raw ribbon rewrites.

## A derived limiting composition

The eigenvalues of $M$ are

$$2,\quad\frac{19+\sqrt{145}}{49},\quad
\frac{19-\sqrt{145}}{49},\quad
-\frac4{49}\ \text{(multiplicity three)}.$$

The normalized eigenvector for eigenvalue two is

$$\boxed{p=\frac1{25908}(2221,5616,5259,0,7553,5259)^\top.}$$

For a fixed finite initial state, the mean recursion gives
$m_E/E\to p$. The actual random fractions also converge in mean square,
not just as a ratio of means:

$$\boxed{\mathbb E\|N/E-p\|^2=O(E^{-1}).}$$

One direct justification is to set $Z_E=N-Ep$. Its conditional drift
per event is $MZ_E/E$, with bounded martingale increments. On the
zero-sum subspace, the largest real eigenvalue is
$(19+\sqrt{145})/49<1$. Products of the drift matrices between sizes
$s$ and $E$ are bounded by $C(E/s)^{a/2}$ for any fixed $a$ strictly
between that eigenvalue and one. Summing the squared martingale
contributions gives $C\sum_{s\le E}(E/s)^a=O(E)$; the finite initial
term is smaller. Division by $E^2$ yields the claim.

Thus a reproducible bulk composition follows from the selected
microscopic process. It is not a physical field equation, and the
vector does not distinguish the initial genus.

## Raw-history comparison without fitting

Replay the earlier planar and genus-one control runs using exactly the
same random calls, rule ordering, and seeds, but carry only a type for
each relationship. All saved six-type counts agree pathwise at every
checkpoint through 2,048 relationships: 65,472 growth events across
64 runs. This is a projection of those existing trajectories, not an
independent replication of them.

The finite-size moment recursions were also evaluated before comparing
their predictions with the recorded sample means. At 2,048 relationships,
the planar prediction for the $(a\ b)$ fraction is $0.21670$, with
predicted standard error $0.00179$ for 32 runs; the observed mean is
$0.21173$. This is a 2.77-standard-error fluctuation, retained rather
than fitted away. The pathwise equality and the algebraic projection
do not rely on every finite sample mean being close to expectation.

## Conserved genus can become invisible to a local removal probe

The sewing table shows that a one-relationship growth move can lower
genus only at type $3$, namely $\eta=(x\ a\ b)$. Let $K=N_3$.
In the transparent family, no other type creates type 3. Among the 49
rules acting on a type-3 parent, 45 produce exactly one type-3 child
and four produce none. Hence

$$\boxed{K(t)\sim\operatorname{Binomial}(K(0),e^{-4t/49}).}$$

This is an exact pure-death count law in the stated clock, despite
continued growth elsewhere. For the genus-one theta seed, $K(0)=2$,
and the mean time until no such single-relationship removal site remains
is $\frac{49}{4}(1+\frac12)=147/8$.

At an even fixed size $E$, the exact mean from that seed is

$$\mathbb EK_E=
\frac{2\Gamma(E/2-2/49)}{\Gamma(1-2/49)\Gamma(E/2)}
\sim\frac{2}{\Gamma(1-2/49)}(E/2)^{-2/49}.$$

The preserved handle can therefore remain after every local descriptor
that permits a single catalogue move to remove it has disappeared.
This establishes blindness of that particular local probe, not an
unbounded error-correction distance, a quantum memory, or a particle.
Several moves, other rule families, or larger-support probes may still
detect or alter the handle.

The [coupled reassociation calculation](rewrite-boundary-reassociation.md)
now exhibits this explicitly: three rotations restore a single-site
removal probe in the saved hidden-handle state, and a subsequent
nontransparent growth perturbation can remove the handle. The pure-death
law above applies only to the selected pure-growth dynamics. The probe's
evaluation uses outside boundary connectivity; "local" refers to the
support of the intervention, not to a bounded-radius measurement.

## Exact closure does not make different geometries gauge copies

There is a finite witness, not merely an asymptotic argument. After
three legal transparent growth events from each theta seed, two
eight-relationship graphs have the identical count vector

$$N=(0,2,0,0,2,4),$$

but their genera are zero and one. The explicit triples and both raw
histories are saved. The count process predicts exactly the same future
count laws from those two states; their global topologies nevertheless
remain different forever under this rule family.

Thus predictive closure for these observations is compatible with loss
of a conserved invariant. It does not establish that the two raw states
are physically equivalent or related by a gauge redundancy. An observer
that retains genus has more information than this six-count observer.

## The full growth catalogue does not have this closure

For the 152-rule ensemble, a nontransparent replacement can reconnect
outside ribbon paths and change types at relationships that were not
replaced. The offspring-only construction is then insufficient.

More strongly, the following two genus-zero states have the same
$N=(0,1,1,0,2,0)$ but different exact count jump rates:

$$S_A=\{(0,0,1),(1,2,3),(2,4,5),(4,3,5)\},$$

$$S_B=\{(0,0,1),(1,2,3),(2,4,5),(5,4,3)\}.$$

For the count increment $\Delta N=(0,0,0,0,-2,4)$, the total rates
are respectively zero and $2/152=1/76$, with a unit growth clock per
relationship. Every location and every connected rule was counted.
Even augmenting the six counts by genus does not repair this example.

This counterexample rules out applying the derived branching equation
to the unrestricted growth data. It identifies missing correlations
between boundary connections, rather than authorizing an averaged
closure as an exact law.

## Next gap

The restricted growth model now has a derived coarse generator and
precise information-loss boundaries. It still lacks the coupled
reassociation and internal transport needed for the gauge program.
The next step is to derive their boundary-context contributions and
determine which additional joint observables are necessary. Bulk
composition and hidden topology are not yet an interacting matter
sector or molecular binding.

[Offspring calculation, moment recursions, and raw comparison](../tools/rewrite_boundary_branching.py) ·
[Matrices, complete offspring distributions, and counterexample histories](../data/rewrite-boundary-branching.json).
