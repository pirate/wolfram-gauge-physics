"""Compose the cyclic-port measurements across two overlapping flips.

When the second flip consumes one output of the first, their two old diagonals
span a three-vertex tree. The two new diagonals also span a tree with the same
five boundary darts. Leave any further paired boundary darts in the exterior
as wires. On each tree integrate q-p from a root along the internal edges to
obtain phi. A boundary dart at slot p then has colour p-phi modulo three.
The root only fixes a common additive constant.

For any transported graph cycle, let j_d be its outward coefficient on each
old boundary dart. Its holonomy increment is sum_d (old_colour-new_colour)*j_d
modulo three. This follows by summing -p*j over the tree's darts and using
zero divergence at each vertex. The surviving-dart maps identify the terminals
through both events. The exterior terms are the same on both sides.

Permitted boundary currents sum to zero on each exterior component. Conversely,
any such currents extend: route opposite sources and sinks along spanning trees
in the exterior and then in the connected interior. Thus the increment vanishes
on every graph cycle exactly when the colour difference is constant separately
on the terminals of each exterior component. This applies to larger sewn
graphs too. The finite census below uses the previous six-relationship family.

The exhaustive local calculation covers both slots of the old central row
in order and the attached slot of each leaf. These give 54 ordered patterns,
of which 32 permit both flips. Every permitted pattern has three residue
classes of sizes 2,2,1. Cancellation therefore requires a component attached
solely to the singleton terminal. Its attaching edge is a bridge. On any
connected bridge-free paired graph, some transported cycle detects every
such two-event history. Presence of a bridge alone is only necessary.
"""
import json
from collections import Counter, defaultdict
from itertools import permutations, product
from pathlib import Path

from rewrite_completed_transport import flips
from rewrite_patch_composition import join


def tree_colours(state, vertices, internal):
    ends = defaultdict(list)
    boundary = []
    for v in sorted(vertices):
        for p, atom in enumerate(state[v]):
            if atom in internal:
                ends[atom].append((v, p))
            else:
                boundary.append((v, p))
    links = defaultdict(list)
    for (v, p), (w, q) in ends.values():
        links[v].append((w, q-p))
        links[w].append((v, p-q))
    root = min(vertices)
    potentials, todo = {root: 0}, [root]
    while todo:
        v = todo.pop()
        for w, offset in links[v]:
            if w not in potentials:
                potentials[w] = (potentials[v]+offset) % 3
                todo.append(w)
    assert set(potentials) == vertices and len(ends) == len(vertices)-1
    return {d: (d[1]-potentials[d[0]]) % 3 for d in boundary}


def exterior_components(state, vertices, boundary):
    # A wire joining two terminals of the patch has no exterior row. Giving
    # each terminal its own node until sewing preserves this constraint.
    ends = defaultdict(list)
    for v, row in enumerate(state):
        for p, atom in enumerate(row):
            if (v, p) in boundary:
                ends[atom].append((v, p))
            elif v not in vertices:
                ends[atom].append(v)
    adjacent = defaultdict(list)
    for a, b in ends.values():
        adjacent[a].append(b)
        adjacent[b].append(a)
    seen, blocks = set(), []
    for start in sorted(boundary):
        if start in seen:
            continue
        todo, terminals = [start], []
        seen.add(start)
        while todo:
            node = todo.pop()
            if node in boundary:
                terminals.append(node)
            for other in adjacent[node]:
                if other not in seen:
                    seen.add(other)
                    todo.append(other)
        blocks.append(sorted(terminals))
    return blocks


def response(state, vertices, internal, target, new_vertices, new_internal, maps):
    old = tree_colours(state, vertices, internal)
    new = tree_colours(target, new_vertices, new_internal)
    shifts, images = {}, {}
    for dart, colour in old.items():
        image = dart
        for mapping in maps:
            image = mapping[image]
        assert state[dart[0]][dart[1]] == target[image[0]][image[1]]
        shifts[dart] = (colour-new[image]) % 3
        images[dart] = image
    assert set(images.values()) == set(new)
    # Fix a common reference because a tree potential can be shifted freely.
    offset = shifts[min(shifts)]
    shifts = {dart: (x-offset) % 3 for dart, x in shifts.items()}
    blocks = exterior_components(state, vertices, old)
    invisible = all(len({shifts[d] for d in block}) == 1 for block in blocks)
    return invisible, shifts, blocks, images


def flip_summary(state):
    return dict(sorted(Counter(e['kind'] for e in flips(state)).items()))


def local_patterns():
    """Classify every ordered three-row tree before sewing its five terminals."""
    records = []
    for centre in permutations(range(3), 2):
        for leaves in product(range(3), repeat=2):
            rows = [[None]*3 for _ in range(3)]
            for leaf, (p, q) in enumerate(zip(centre, leaves), 1):
                rows[0][p] = rows[leaf][q] = 4+leaf
            labels = iter(range(5))
            inside = tuple(tuple(next(labels) if a is None else a for a in row) for row in rows)
            # A disjoint copy closes the five terminals into a connected exterior
            # for the existing flip enumerator. Both requested flips use only
            # interior rows, so their availability is independent of this sewing.
            outside = tuple(tuple(a if a < 5 else a+2 for a in row) for row in inside)
            source = inside + outside
            record = {'central_slots': centre, 'leaf_slots': leaves, 'kinds': []}
            records.append(record)
            for first in flips(source):
                if first['removed_atom'] != 5:
                    continue
                for second in flips(first['target']):
                    if second['removed_atom'] != 6:
                        continue
                    survivors = [v for v in range(6) if v not in second['consumed_vertices']]
                    retained, = {4, 5}.difference(second['consumed_vertices'])
                    zero, shifts, blocks, _ = response(source, {0,1,2}, {5,6}, second['target'],
                        {survivors.index(retained),4,5}, {first['fresh_atom'],second['fresh_atom']},
                        [first['dart_map'], second['dart_map']])
                    assert len(blocks) == 1 and not zero
                    assert sorted(Counter(shifts.values()).values()) == [1,2,2]
                    assert not record['kinds']
                    record.update(kinds=[first['kind'], second['kind']],
                                  colour_difference_mod_3=[shifts[d] for d in sorted(shifts)])
    assert len(records) == 54 and sum(bool(r['kinds']) for r in records) == 32
    return records


def run():
    saved = json.loads(Path('data/rewrite-patch-composition.json').read_text())
    patches = [tuple(map(tuple, p['rhs'])) for p in saved['patches']]
    counts, overlap_counts, witnesses = Counter(), Counter(), {}
    checked = 0
    for contact in saved['cross_patch_events']:
        i, j = contact['source_patch_indices']
        state = join(patches[i], patches[j])
        middle = tuple(map(tuple, contact['target']))
        old_rows = set(contact['consumed_rows'])
        remaining = [v for v in range(len(state)) if v not in old_rows]
        produced = set(range(len(remaining), len(middle)))
        old_edge, first_new = contact['removed_interface_atom'], contact['fresh_atom']
        first_map = {tuple(a): tuple(b) for a, b in contact['surviving_dart_map']}
        first_zero = response(state, old_rows, {old_edge}, middle, produced,
                              {first_new}, [first_map])[0]
        for event in flips(middle):
            consumed = set(event['consumed_vertices'])
            overlap = len(consumed & produced)
            overlap_counts[overlap] += 1
            if overlap != 1:
                continue
            # The surviving old row pulled into the second flip supplies the
            # third vertex. The first output it leaves alone belongs in the
            # final patch along with the two outputs of the second flip.
            checked += 1
            third = remaining[next(iter(consumed-produced))]
            survivors = [v for v in range(len(middle)) if v not in consumed]
            target = event['target']
            new_rows = {survivors.index(next(iter(produced-consumed))), len(target)-2, len(target)-1}
            zero, shifts, blocks, images = response(
                state, old_rows | {third}, {old_edge, event['removed_atom']},
                target, new_rows, {first_new, event['fresh_atom']}, [first_map, event['dart_map']])
            assert len(shifts) == 5
            counts['all_cycles_unchanged' if zero else 'some_cycle_changed'] += 1
            if not zero:
                continue
            assert len(blocks) >= 3 and any(len(b) == 1 for b in blocks)
            counts['constant_on_all_terminals' if not any(shifts.values()) else 'requires_exterior'] += 1
            if first_zero:
                continue
            counts['two_nonzero_increments_cancel'] += 1
            # A different number of enabled raw matches is observable in any
            # naming of the final graph and gives a direct dynamical witness.
            initial_matches, final_matches = flip_summary(state), flip_summary(target)
            if initial_matches == final_matches:
                continue
            counts['cancellation_with_changed_match_counts'] += 1
            key = 'neutral' if contact['kind'] == event['kind'] == 'neutral' else 'other'
            if key not in witnesses:
                witnesses[key] = {
                    'source_patch_indices': [i, j], 'source': state, 'middle': middle,
                    'target': target, 'removed_atoms': [old_edge, event['removed_atom']],
                    'consumed_rows': [sorted(old_rows), sorted(consumed)],
                    'kinds': [contact['kind'], event['kind']], 'boundary_darts': sorted(shifts),
                    'boundary_images': [images[d] for d in sorted(shifts)],
                    'colour_difference_mod_3': [shifts[d] for d in sorted(shifts)],
                    'exterior_components': blocks, 'source_matches': initial_matches,
                    'target_matches': final_matches}
    result = {'initial_contacts': len(saved['cross_patch_events']),
              'next_events_by_number_of_consumed_first_outputs': dict(sorted(overlap_counts.items())),
              'one_shared_occurrence_histories': checked, 'counts': dict(counts),
              'local_patterns': local_patterns(), 'witnesses': witnesses}
    path = Path('data/rewrite-port-composition.json')
    path.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({k: v for k, v in result.items() if k not in ('witnesses','local_patterns')}))


if __name__ == '__main__':
    run()
