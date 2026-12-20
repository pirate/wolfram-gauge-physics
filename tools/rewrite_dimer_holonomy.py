"""A binary connection from actual alternatives at a shared parent.

In any paired state, take two rows (p,a,b),(p,c,d) sharing their parent
p. Call this pair a dimer. Its own flip produces (q,b,c),(q,d,a).
Contract the parent: the same cyclic order a,b,c,d has two resolutions
into consecutive pairs. The flip interchanges them. These are distinct
resolutions on boundary occurrences even when an unmarked patch has a
symmetry. Every boundary dart switches child slot. An outside flip or
growth keeping p keeps both of its parent ends, possibly on new rows.
The internal flip replaces p with a unique new shared parent. This is an
unambiguous continuation of the dimer through ALL three flip kinds and
the growth catalogue, without a particle ID or any change to the rule.

Join dimers by the child atoms they share. For each choice at one end
of a link there is precisely one choice at the other end which blocks
the child flip: unequal child slots. This bijection is the transport.
With the current resolution called zero at each site the transport adds

    a(e) = [the two child slots agree]   (mod 2).

The same formula applies to a loop, with the two incidences compared
in the same frame. Equal slots necessarily occur on different rows.
The product around a closed walk W is a swap iff sum_W a is odd. This
is exactly the obstruction to choosing resolutions that block the whole
walk. A change of local reference adds a coboundary. Physically flipping
one dimer ALSO changes the available events, so physical resolutions
are distinguishable. Only the names of the two options are arbitrary.

At every visit the slots around a contracted site alternate 1,2,1,2.
The loop sum counts passages between opposite darts modulo two: add
one per edge, then the two slot bits at each visit. This eliminates
every local choice of reference. This binary obstruction is different
from the mod-three port offsets of the original trivalent graph.

Gauss law in the mixed state
----------------------------
Keep ALL rows outside dimers. After contracting the shared parents the
ribbon has degree four at dimers and three at all other rows. Cap its
faces. Let W be any simple separating loop of dimers, including a simple
loop edge or a two-edge circle. Count each link on W for which a raw
child flip can occur right now. Then

    #enabled on W = #unpaired rows strictly inside W    (mod 2).

At each vertex on W, one unused leg lies on the inside iff the boundary
passes straight across that vertex. Otherwise zero or two do. Counting
the ends of all edges on the inside gives an even sum. The only other
odd contributions are trivalent interior rows. This proves the equation
on either side, at any size, without inferring a surface metric. It also
works for disjoint dimer loops bounding a region, summing all boundaries.
An odd interior thus forces a possible interaction for EVERY choice of
local resolutions. The equation does not count physical electric charge.

In the original ribbon let Z be the mod-two chain of all edges except
shared parents. Its boundary consists exactly of the unpaired rows.
Growth creates zero or two additional unpaired rows. A flip preserves
their number: every surviving parent dart keeps its type, and the new
diagonal has as many parent ends as the old one. This gives a local
parity balance. The difference of successive chains is confined to the
replacement disk under the boundary identification, with boundary at
the changed sources. No parity can change inside a fixed untouched
separating loop by events strictly in its interior.

Topological protection in the fully paired case
-----------------------------------------------
Suppose every parent is shared with a parent. The uncontracted child
edges form a mod-two cycle Z, with degree two at each row. Contraction
of the disjoint parent edges sends Z to the sum of all edges on a
four-valent ribbon. On its capped oriented surface,

    sum_W a = intersection(W,Z) mod 2.

For a simple cycle W split the all-edge chain as W plus its complement.
Self-intersection is zero. W crosses the complement exactly at opposite
passages, also for a loop or a pair of parallel edges. Simple cycles
generate the cycle space. Equivalently each face has zero loop sum,
and the dual edges of currently enabled child flips form a closed
mod-two chain representing Z. A nonzero class forces ongoing activity:
the instantaneous number of enabled child flips is at least the minimum
dual length of that homology class, regardless of the resolutions.

All completed flips preserve this class. Off the replacement disk every
surviving dart retains its parent or child type. Old and new chains thus
agree outside and their difference bounds in the disk. The same holds
for each of the ten transparent growths creating another dimer. These
moves preserve full pairing. The other 39 growths leave this sector:
the global conservation argument then ceases to apply. The two-resolution
transport still exists on the dimer subgraph, which can gain or lose
loops. The two seeds below are declared fully paired controls. The
mixed-state calculation in rewrite_dimer_record starts at the project's
usual seed and uses all three kinds of flip.

uv run --with numpy --with scipy --with sympy --with networkx python tools/rewrite_dimer_holonomy.py
"""
import json
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from random import Random

from rewrite_completed_transport import flips
from rewrite_growth_classification import substitute
from rewrite_shared_incidence import ribbon


def dimer_links(state):
    parents = Counter(row[0] for row in state)
    ends = defaultdict(list)
    for p, a, b in state:
        if parents[p] == 2:
            ends[a].append((p, 1))
            ends[b].append((p, 2))
    return {e: (p, q, int(i == j)) for e, pair in ends.items() if len(pair) == 2
            for (p, i), (q, j) in [pair]}


def nontrivial(links):
    """Try to propagate a choice blocking every link, one component at a time."""
    adj = defaultdict(list)
    for u, v, a in links.values():
        adj[u].append((v, a))
        adj[v].append((u, a))
    phase = {}
    for root in adj:
        if root in phase:
            continue
        phase[root] = 0
        todo = [root]
        while todo:
            v = todo.pop()
            for w, a in adj[v]:
                if w not in phase:
                    phase[w] = phase[v] ^ a
                    todo.append(w)
                elif phase[w] != phase[v] ^ a:
                    return True
    return False


def inside_counts(state, boundary):
    """Cut a simple dimer loop and read its two sides independently.

    Dual connectivity off the loop decides separation. Using only the
    three incident faces of each unpaired row avoids choosing a drawing
    or substituting a graph-distance ball for a topological interior.
    """
    surface = ribbon(state)
    owner = {d: i for i, face in enumerate(surface['boundary_dart_cycles']) for d in face}
    sides = defaultdict(list)
    for d, f in owner.items():
        v, p = divmod(d, 3)
        sides[state[v][p]].append(f)
    # A contracted parent edge disappears from the dual. Deleting its
    # two darts from the face cycles preserves the remaining face IDs.
    parents = Counter(row[0] for row in state)
    dual = {f: set() for f in owner.values()}
    for e, (f, g) in sides.items():
        if parents[e] == 2 or e in boundary:
            continue
        dual[f].add(g)
        dual[g].add(f)
    side = {}
    for f in dual:
        if f in side:
            continue
        side[f] = f
        todo = [f]
        while todo:
            for g in dual[todo.pop()]:
                if g not in side:
                    side[g] = f
                    todo.append(g)
    roots = set(side.values())
    if len(roots) == 1:
        return None
    assert len(roots) == 2
    counts = Counter()
    for v, (p, _, _) in enumerate(state):
        if parents[p] == 1:
            component, = {side[owner[3*v+i]] for i in range(3)}
            counts[component] += 1
    return sorted(counts[root] for root in roots)


def face_boundary(state):
    """Independently ask if the child chain bounds a union of faces.

    The row reduction below uses one bit per edge. A repeated edge on
    one face cancels, including when the entire ribbon has just one face.
    """
    columns = {e: i for i, e in enumerate(sorted({e for row in state for e in row}))}
    basis = {}

    def reduce_chain(word):
        while word and word.bit_length() in basis:
            word ^= basis[word.bit_length()]
        return word

    for face in ribbon(state)['boundary_dart_cycles']:
        word = 0
        for dart in face:
            v, i = divmod(dart, 3)
            word ^= 1 << columns[state[v][i]]
        if remainder := reduce_chain(word):
            basis[remainder.bit_length()] = remainder
    return not reduce_chain(sum(1 << columns[e] for e in {x for _, a, b in state for x in (a, b)}))


def check(state, expected):
    links = dimer_links(state)
    assert len(links) == len(state)
    assert nontrivial(links) == expected == (not face_boundary(state))
    enabled = {e for e, (_, _, a) in links.items() if a}
    assert enabled == {e['removed_atom'] for e in flips(state) if e['kind'] == 'child_child'}
    return len(enabled)


def run():
    bank = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    growths = [i for i, e in enumerate(bank) if e['boundary_transparent']
               and len({row[0] for row in e['rhs']}) == 2]
    assert len(growths) == 10
    rng = Random(374)
    results = []
    for seed, expected in [(((0, 1, 2), (0, 2, 1)), False),
                           (((0, 1, 2), (0, 1, 2)), True)]:
        state = seed
        check(state, expected)
        for i, v in product(growths, (0, 1)):
            initial = substitute(seed, v, bank[i]['rhs'])
            check(initial, expected)
            for event in flips(initial):
                check(event['target'], expected)
        for _ in range(22):
            state = substitute(state, rng.randrange(len(state)), bank[rng.choice(growths)]['rhs'])
            check(state, expected)
        counts = Counter()
        for _ in range(100):
            state = rng.choice(list(flips(state)))['target']
            counts[check(state, expected)] += 1
        results.append({'seed': seed, 'nontrivial': expected, 'rows': len(state),
                        'enabled_child_flips_histogram': dict(sorted(counts.items()))})
    return {'fully_paired_growths': growths, 'histories': results}


if __name__ == '__main__':
    result = run()
    Path('data/rewrite-dimer-holonomy.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result))
