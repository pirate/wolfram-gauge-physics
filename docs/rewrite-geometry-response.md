# Local rewrite geometry has an exact two-channel boundary response

The [lineage construction](rewrite-lineage-holonomy.md) supplies event
transport but cannot preserve a rich fixed fiber geometry. Here we keep
the actual changing relationships and calculate their transport defect,
their effect on boundary distances, and a static boundary-response
operator. All three changes have rank two.

This is an exact geometric observable of the selected reassociation
rule. The Laplacian and harmonic probe do not drive the rewrites.
No electrical force, quantum wavefunction, physical action, or time
calibration is added or claimed.

## Which geometry is being measured?

Retain **all** raw tree vertices: boundary leaves, the distinguished
root, and non-root internal nodes. There are $2n-1$ vertices and
$2n-2$ parent–child edges. An ordered ternary relation $(x,y,z)$ supplies
the parent–child pairs $x-y,x-z$; we do not replace it by a triangle.
The unweighted adjacency $A_T$ and Laplacian $L_T=D_T-A_T$ forget child
port order as matrices, while the boundary leaf addresses remain fixed.

Extend event lineage transport to all these vertices: leaves and the
root stay fixed; surviving internal nodes retain their identity; the
unique removed internal node maps to the unique fresh node. Let $P_e$
be its permutation matrix from source to target coordinates. Define

$$\boxed{N_e=P_e^T L_{T'}P_e-L_T.}$$

Under independent changes of internal coordinate frames, this matrix
is conjugated in the source frame. Its rank and eigenvalues therefore
do not depend on arbitrary internal node names. We call it a
**transport defect of the graph quadratic form**, not a derived
continuum nonmetricity tensor.

## The microscopic update is rank two, with a constant norm

Consider the forward local event $((A B)C)\to(A(B C))$. Let $x$ be
the surviving top node and identify the removed node $y$ with its fresh
replacement by lineage. Let $a,b,c$ be the roots of the three untouched
subtrees. After this identification, the middle edge $x-y$ and the
attachment to $b$ are unchanged. The event only replaces

$$y-a,\ x-c\quad\text{by}\quad x-a,\ y-c.$$

Set $v=e_x-e_y$ and $w=e_a-e_c$. Every full-tree vertex keeps its
degree. Directly expanding the four changed edge incidences gives

$$\boxed{N_e=-(vw^T+wv^T).}$$

The inverse direction changes the sign, in the corresponding source
coordinates. Since $v,w$ have disjoint supports and squared norm two,
the only nonzero eigenvalues of $N_e$ are $+2,-2$. Consequently

$$\operatorname{rank}N_e=2,\qquad N_e\mathbf1=0,\qquad
\boxed{\|N_e\|_F^2=8.}$$

This holds for every event, regardless of subtree sizes or surrounding
context. Summing this squared norm along a history gives eight times
the event count. It does not by itself define a geometry-sensitive
energy or a restoring force.

### Discarding boundary attachments changes the answer

If only internal nodes are retained and their **induced** graph
Laplacian is used, the attachment to $a$ or $c$ disappears when that
subtree is a leaf. Let $r$ count how many of $A,C$ are themselves
internal subtrees. The same local expansion gives

$$\|N_e^{\mathrm{internal}}\|_F^2=
\begin{cases}0,&r=0,\\6,&r=1,\\8,&r=2.\end{cases}$$

These are not conflicting measurements of one scalar energy: the
operators retain different relationships. In particular an internal-only
observer can report zero change while the boundary geometry changes.
Nor is the induced internal Laplacian the same as the principal internal
block of the full Laplacian, whose diagonal retains boundary degrees.

## A local edit can change quadratically many boundary distances

Partition the boundary leaves into the three local subtrees $A,B,C$
and the outside leaves $D$. Write their sizes as $a,b,c,d$; $d=0$ is
allowed when the event is at the root. Define boundary vectors

$$f=\mathbf1_A-\mathbf1_C,\qquad
g=\mathbf1_B-\mathbf1_D.$$

For the forward rotation, the leaf-to-leaf distance matrix changes by

$$\boxed{\Delta\mathcal D=fg^T+gf^T.}$$

Distances increase by one on $A\times B$ and $C\times D$, decrease
by one on $A\times D$ and $C\times B$, and are unchanged elsewhere.
This follows by tracing the unique path across $x-y$ before and after
the reattachment. The inverse event reverses the signs.

There are exactly

$$\boxed{(a+c)(b+d)}$$

changed unordered leaf pairs. This reaches $\lfloor n^2/4\rfloor$ for
permitted choices of subtree sizes, even though only two attachments
are changed. The distance update is still rank two and

$$\|\Delta\mathcal D\|_F^2=2(a+c)(b+d).$$

A large number of changed pairwise distances therefore does not imply
a large number of independent update channels. Nor is it evidence of
instantaneous communication or entanglement: a global distance function
can change after a local edit without a physical signal being defined.

## An exact static boundary probe

Let $B$ now denote the full boundary vertex set and $I$ the internal
vertices. For prescribed scalar boundary values $u$, minimize the graph
quadratic form over the internal values. The internal solution and the
resulting boundary operator are

$$\phi_I=-L_{II}^{-1}L_{IB}u,$$

$$\boxed{\Lambda_T=L_{BB}-L_{BI}L_{II}^{-1}L_{IB}.}$$

The inverse exists because the graph is connected and its boundary is
nonempty. This is the standard Schur-complement or Kron reduction; see
[Dörfler and Bullo](https://arxiv.org/abs/1102.2950). We use it as a
precisely specified geometric diagnostic. The analogy with a unit
resistor network does not mean the rewrite system contains electric
charge or obeys an electrical evolution law.

Define the harmonic extension matrix

$$H=\begin{pmatrix}I_B\\-L_{II}^{-1}L_{IB}\end{pmatrix}.$$

In source lineage coordinates write the event update as
$N_e=UCU^T$, with $U=(v,w)$ and

$$C=\begin{pmatrix}0&-1\\-1&0\end{pmatrix}$$

for the forward event, and the opposite sign for its inverse. Then

$$\boxed{\Lambda_{T'}-\Lambda_T
=R^T\left(C^{-1}+U_I^TL_{II}^{-1}U_I\right)^{-1}R,
\qquad R=U^TH.}$$

Only a two-by-two matrix is inverted in this update formula, once the
source harmonic response is available. To derive it, write an arbitrary
extension as $Hu+(0,z)^T$. The old quadratic form splits into
$u^T\Lambda_Tu+z^TL_{II}z$. Add
$(Ru+U_I^Tz)^TC(Ru+U_I^Tz)$ and minimize over $z$.
Completing the square gives the displayed expression.

Thus eliminating all internal variables does not enlarge the rank of
the perturbation. The boundary functions in $R$ can be globally
supported, so this is not a claim that all boundary values can be
updated in constant computational time. Computing or maintaining the
harmonic extension can itself require global work.

### The boundary change is genuinely two-dimensional and indefinite

On a tree with unit edges, the effective resistance between two leaves
equals their path distance. For the centering projection
$J=I_B-\mathbf1\mathbf1^T/n$, the inverse of $\Lambda$ on the zero-sum
subspace is represented by

$$\Lambda^+=-\tfrac12J\mathcal D J.$$

Because $A,B,C$ are all nonempty, $Jf,Jg$ are linearly independent.
The difference of these inverse response operators has rank two.
Inversion on the zero-sum subspace preserves the rank of their
difference, so $\Lambda_{T'}-\Lambda_T$ has rank exactly two.

It is neither positive nor negative semidefinite: there are both
increasing and decreasing pair distances, whereas a semidefinite
conductance change would order all corresponding effective resistances
in one direction. Thus one response direction increases and another
decreases. No monotone relaxation potential follows from this change.

## The smallest visible example

For $((ab)c)\to(a(bc))$, the graph induced on internal nodes is an
unchanged two-vertex edge after lineage matching. Its transport defect
is zero. But the exact leaf responses are

$$\Lambda_{((ab)c)}=\frac15
\begin{pmatrix}3&-2&-1\\-2&3&-1\\-1&-1&2\end{pmatrix},$$

$$\Lambda_{(a(bc))}=\frac15
\begin{pmatrix}2&-1&-1\\-1&3&-2\\-1&-2&3\end{pmatrix}.$$

Their difference is

$$\frac15\begin{pmatrix}-1&1&0\\1&0&-1\\0&-1&1\end{pmatrix},$$

with nonzero eigenvalues $\pm\sqrt3/5$. These matrices keep the same
boundary addresses throughout; arbitrary internal renaming cannot
remove the response difference. The missing information in the
internal-only graph was the attachment of the boundary subtrees.

## Closed histories separate lineage memory from boundary geometry

For a sequence of events, let $P_{0\to j}$ be the cumulative lineage
transport before event $j$. The covariant defects telescope:

$$\boxed{\sum_jP_{0\to j}^TN_jP_{0\to j}
=P_{0\to\mathrm{end}}^TL_{\mathrm{end}}
P_{0\to\mathrm{end}}-L_0.}$$

On a pentagon, the raw final tree equals the initial tree while two
internal lineages are exchanged. The right side need not vanish: it
compares the final attachments to the **initial lineage labels**.
The elementary pentagon witnesses have squared norm 16. A commuting
square has identity lineage transport and zero accumulated defect.

In contrast, all internal labels are eliminated in $\Lambda$. Both
loops return to exactly the same boundary operator, with

$$\sum_j(\Lambda_{j+1}-\Lambda_j)=0.$$

The nonzero lineage defect around a closed history is therefore not a
residual boundary force or a changed bare state. It records where the
tracked internal lineages ended up. This distinction also prevents
mistaking internal relabeling holonomy for an independently generated
physical field.

## What the finite calculation establishes

The calculation explores all states with three through seven leaves:
$2,5,14,42,132$ states and $2,10,42,168,660$ directed events. For every
event it evaluates the actual graph change, boundary distances, and
boundary response. The two-channel response formula is compared using
exact rational arithmetic, not fitted to the output.

Every full defect has squared norm eight; every boundary response
change has rank two; and the maximum number of changed leaf pairs is
$\lfloor n^2/4\rfloor$ in each size. In these complete finite examples,
all boundary response matrices are distinct across raw tree shapes.
The full boundary operator is therefore not yet a demonstrated
low-information effective state, even though its updates have low rank.

This gives a concrete way to probe geometry that actually belongs to
the relational state, including its boundary attachments. It also
identifies two pitfalls: a local update can look nonlocal in a global
observable, and a convenient local squared change need not provide a
nontrivial dynamical action. The next physical step still requires a
derived persistent regime and evolution law, not assigning these
diagnostic matrices the names of physical fields.

The [collective-memory follow-up](rewrite-collective-memory.md) now
analyzes actual time evolution: the depth-sum memory timescale diverges
while all original non-root internal nodes can be replaced. This is a
global geometric mode, not a localized persistent object.

The [exact calculation](../tools/rewrite_geometry_response.py) and
[saved matrices and event witnesses](../data/rewrite-geometry-response.json)
record these results. No original gauge update, viewer, or CI setting
was changed.
