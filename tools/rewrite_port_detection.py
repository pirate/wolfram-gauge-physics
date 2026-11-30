"""Shortest graph cycles detecting two overlapping disk flips.

The boundary response of the three-row tree assigns a shift to each of its
five terminals. An exterior excursion from terminal a to b contributes the
difference of their shifts. Closing that excursion by the unique interior
tree path gives a concrete witness whenever the shifts differ.

Let L be the shortest detecting closed walk, and S the shortest such witness
with a single exterior excursion. A shortest detecting walk is simple: at
a repeated vertex its two subwalks have additive residues, so one shorter
subwalk would detect the change. Pick an excursion of nonzero residue.
Closing it along the interior tree costs at most two edges. If the original
cycle had another excursion, omitting it saves at least one edge. Hence
L <= S <= L+1. If every excursion between distinct terminals costs at least
two edges, S=L. A direct wire between two terminals can cost only one.

For an exact-length calculation the exterior can be replaced by its ten
pair distances (infinity for disconnected pairs). A simple cycle uses each
boundary dart at most once, hence at most two excursions. Enumerate one
or two exterior pairs and join their ends by tree paths. Each selected
itinerary with nonzero total shift lifts to a detecting closed walk even
if shortest exterior paths overlap. Conversely replacing excursions of
an optimal cycle by shortest paths cannot increase length or change its
residue. The two minima therefore agree.

Expand every exterior vertex into a triangle once per round, with the
existing transparent rule, and keep the three interior rows fixed. For
distinct terminals with genuine exterior endpoints let d be their initial
exterior distance excluding the two attaching edges. Expansion changes d
to 2*d+1: a path through n old edges must traverse n+1 triangles, including
the endpoint triangles. A shortest simple path uses distinct entry and
exit ports at each visit, and lifting a shortest old path attains the bound.
This also covers d=0 at two distinct ports of one vertex. Induction gives
an excursion length 1+2**k*(1+d) after k rounds. Minimizing this plus the
interior tree distance over unequal shifts gives the exact detection length.

In the reachable example in family(), two unequal-shift terminals lie on
the same interior vertex and attach to the same original exterior vertex.
They attain d=0 and interior length zero. Thus L(k)=1+2**k at every depth,
on 3+3*3**k relationships. Every old edge on a cycle stays on a cycle
after triangle expansion, and every fresh edge belongs to its triangle.
The bridgeless starting graph therefore stays bridgeless at every depth.
The minimum detection radius also grows. Measure distance to the three
source relationships. Inside their radius-r ball, exterior vertices lie in
the union of radius-(r-1) exterior balls around the attaching vertices.
If the shortest excursion between ANY two terminals has m edges, those
exterior balls cannot touch or be adjacent when 2*r-1 < m-2. Every
detecting cycle needs a terminal-to-terminal excursion. This gives radius
at least floor(m/2), including the trivial lower bound when m=1 (a wire).
Conversely a length-L detecting cycle that touches the patch is contained
in radius floor(L/2). Here m=L=1+2**k, so the bounds coincide. These are
intrinsic distances in the source graph for the specified loop measurement.
"""
import json
from collections import Counter, defaultdict, deque
from itertools import permutations
from math import inf
from pathlib import Path

import networkx as nx

from rewrite_growth_classification import substitute
from rewrite_port_composition import flips, join, response


def distances(adjacency, start):
    result = {start: 0}
    queue = deque([start])
    while queue:
        node = queue.popleft()
        for other in adjacency[node]:
            if other not in result:
                result[other] = result[node]+1
                queue.append(other)
    return result


def shortest_from_boundary(shifts, interior, exterior):
    """Return the exact minimum length, or infinity when all loops agree."""
    best = inf
    for a, b in permutations(shifts, 2):
        if shifts[a] != shifts[b]:
            best = min(best, exterior[a, b] + interior[b, a])
    for a, b, c, d in permutations(shifts, 4):
        if (shifts[a] - shifts[b] + shifts[c] - shifts[d]) % 3:
            # A zero-shift excursion can still shorten the return path, so
            # all exterior distances belong in this minimum.
            length = exterior[a, b] + interior[b, c] + exterior[c, d] + interior[d, a]
            best = min(best, length)
    return best


def detection(state, first, second):
    middle = first['target']
    old_rows = set(first['consumed_vertices'])
    old_survivors = [v for v in range(len(state)) if v not in old_rows]
    produced = {len(middle)-2, len(middle)-1}
    consumed = set(second['consumed_vertices'])
    third, = consumed-produced
    retained, = produced-consumed
    old_rows.add(old_survivors[third])
    survivors = [v for v in range(len(middle)) if v not in consumed]
    final_rows = produced | {survivors.index(retained)}
    diagonals = {first['removed_atom'], second['removed_atom']}
    zero, shifts, _, _ = response(state, old_rows, diagonals, second['target'], final_rows,
        {first['fresh_atom'],second['fresh_atom']}, [first['dart_map'],second['dart_map']])

    ends, graph, interior, exterior = (defaultdict(list) for _ in range(4))
    for v, row in enumerate(state):
        for p, atom in enumerate(row):
            ends[atom].append((v, p))
    for atom, (a, b) in ends.items():
        # Dart coefficients at the two ends of an oriented edge have opposite
        # signs. This also handles a loop edge and a wire between two terminals.
        delta = (shifts.get(a, 0)-shifts.get(b, 0)) % 3
        graph[a[0]].append((b[0], delta, atom, 1))
        graph[b[0]].append((a[0], -delta, atom, -1))
        if atom in diagonals:
            interior[a[0]].append(b[0])
            interior[b[0]].append(a[0])
        else:
            x = a if a in shifts else a[0]
            y = b if b in shifts else b[0]
            exterior[x].append(y)
            exterior[y].append(x)

    pairs = []
    interior_lengths, exterior_lengths = {}, {}
    minimum_exterior = None
    for a in sorted(shifts):
        outside = distances(exterior, a)
        inside = distances(interior, a[0])
        for b in sorted(shifts):
            exterior_lengths[a,b] = outside.get(b, inf)
            interior_lengths[a,b] = inside[b[0]]
            if a >= b or b not in outside:
                continue
            if minimum_exterior is None or outside[b] < minimum_exterior:
                minimum_exterior = outside[b]
            if shifts[a] != shifts[b]:
                pairs.append({'terminals': [a,b], 'exterior_length': outside[b],
                              'interior_length': inside[b[0]]})
    assert zero == (not pairs)
    boundary_minimum = shortest_from_boundary(shifts, interior_lengths, exterior_lengths)
    if zero:
        assert boundary_minimum == inf
        return None, [], None, minimum_exterior
    single = min(p['exterior_length']+p['interior_length'] for p in pairs)

    # Every cycle with nonzero shift visits a patch vertex. Starting only at
    # these three vertices suffices for the global minimum in the cyclic cover.
    best = None
    for root in sorted(old_rows):
        start = (root, 0)
        parents, queue = {start: None}, deque([start])
        while queue:
            current = queue.popleft()
            v, residue = current
            if v == root and residue:
                walk = []
                while current != start:
                    current, atom, sign = parents[current]
                    walk.append((atom, sign))
                if best is None or len(walk) < best['length']:
                    best = {'length': len(walk), 'root': root, 'residue': residue,
                            'oriented_atom_walk': list(reversed(walk))}
                break
            for w, increment, atom, sign in graph[v]:
                target = w, (residue+increment) % 3
                if target not in parents:
                    parents[target] = current, atom, sign
                    queue.append(target)
    assert best['length'] == boundary_minimum
    assert best['length'] <= single <= best['length']+1
    return best, pairs, single, minimum_exterior


def family(source):
    # Growth on both seed rows by the indicated catalogue output gives the
    # initial graph. Reordering its rows only fixes the three protected indices.
    patch = tuple(map(tuple, source['patches'][6]['rhs']))
    seed = ((0,1,2),(1,2,0))
    state = join(patch, patch)
    assert state == substitute(substitute(seed,0,patch),0,patch)
    state = tuple(state[v] for v in (0,1,5,2,3,4))
    triangle = ((0,3,4),(3,1,5),(4,5,2))
    assert any(tuple(map(tuple, r['rhs'])) == triangle for r in source['patches'])
    records = []
    for k in range(6):
        first = next(e for e in flips(state) if e['removed_atom'] == 0)
        second = next(e for e in flips(first['target']) if e['removed_atom'] == 3)
        assert first['kind'] == second['kind'] == 'neutral'
        best, pairs, single, minimum_exterior = detection(state, first, second)
        if k == 0:
            base_pairs = pairs
            assert any(p['exterior_length'] == 2 and p['interior_length'] == 0 for p in pairs)
        predicted = min(1+2**k*(p['exterior_length']-1)+p['interior_length'] for p in base_pairs)
        assert predicted == best['length'] == single == 1+2**k
        # Check bridgelessness on the actual multigraph: parallel edges count
        # separately in this grammar, including in the initial six-row graph.
        ends = defaultdict(list)
        for v,row in enumerate(state):
            for atom in row:
                ends[atom].append(v)
        graph = nx.MultiGraph()
        graph.add_edges_from(ends.values())
        assert nx.is_connected(graph) and not list(nx.bridges(graph))
        assert len(state) == 3+3*3**k
        assert minimum_exterior == best['length']
        records.append({'round': k, 'relationships': len(state), 'shortest_detecting_cycle': best,
                        'shortest_exterior_excursion': minimum_exterior,
                        'minimum_detection_radius': minimum_exterior//2})
        if k < 5:
            # Descending order keeps every unexpanded old row at its original
            # index while substitute appends three fresh output occurrences.
            for vertex in reversed(range(3,len(state))):
                state = substitute(state, vertex, triangle)
    return {'growth_patch_index': 6, 'fixed_interior_rows_before_reordering': [0,1,5],
            'removed_atoms': [0,3], 'initial_terminal_pairs': base_pairs,
            'shortest_detecting_cycle_length_after_k_rounds': '1 + 2^k',
            'minimum_detection_radius_after_k_rounds': 'floor((1 + 2^k)/2)',
            'relationships_after_k_rounds': '3 + 3*3^k', 'records': records}


def run():
    source = json.loads(Path('data/rewrite-patch-composition.json').read_text())
    patches = [tuple(map(tuple, r['rhs'])) for r in source['patches']]
    histogram, gaps, invisible = Counter(), Counter(), 0
    gap_witness = None
    for c in source['cross_patch_events']:
        i,j = c['source_patch_indices']
        state = join(patches[i], patches[j])
        first = {'consumed_vertices': c['consumed_rows'], 'target': tuple(map(tuple,c['target'])),
                 'removed_atom': c['removed_interface_atom'], 'fresh_atom': c['fresh_atom'],
                 'dart_map': {tuple(a):tuple(b) for a,b in c['surviving_dart_map']}}
        for second in flips(first['target']):
            if len({4,5}.intersection(second['consumed_vertices'])) != 1:
                continue
            best, pairs, single, _ = detection(state, first, second)
            if best is None:
                invisible += 1
                continue
            histogram[best['length']] += 1
            gap = single-best['length']
            gaps[gap] += 1
            if gap and gap_witness is None:
                gap_witness = {'source_patch_indices': [i,j], 'source': state,
                    'removed_atoms': [first['removed_atom'],second['removed_atom']],
                    'shortest_detecting_cycle': best, 'single_excursion_length': single,
                    'terminal_pairs': pairs}
    result = {'one_shared_occurrence_histories': sum(histogram.values())+invisible,
              'all_cycles_unchanged': invisible, 'shortest_detecting_cycle_lengths': dict(sorted(histogram.items())),
              'single_excursion_minus_optimum': dict(sorted(gaps.items())),
              'gap_witness': gap_witness, 'triangle_expansion': family(source)}
    Path('data/rewrite-port-detection.json').write_text(json.dumps(result,indent=2)+'\n')
    print(histogram, gaps, [(r['relationships'],r['shortest_detecting_cycle']['length'])
                           for r in result['triangle_expansion']['records']])


if __name__ == '__main__':
    run()
