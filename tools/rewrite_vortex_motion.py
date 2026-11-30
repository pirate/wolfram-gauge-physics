"""Can a pair retain a local signed trajectory through complete replacement?

The twenty-relationship preparation was found among graphs grown with the
boundary-transparent rules. Search the real disk flips for an existence
witness, preferring deletion of an original atom. Independently sample the
unmodified unit-match process from that same preparation. The search weights
are never used to estimate a probability.

A step qualifies if there is exactly one winding of each sign and either
both keep their transported face or exactly one changes to a face sharing
a surviving edge with its old face. Adjacency supplied solely by the fresh
diagonal is excluded. This is a face-resolved, event-by-event criterion.
A sign's persistence between the two endpoints of an individual rewrite
would require finer time information than the rule provides.

uv run --with numpy --with scipy --with sympy --with networkx python tools/rewrite_vortex_motion.py
"""
import json
from collections import Counter
from math import expm1, log
from pathlib import Path
from random import Random

from rewrite_completed_transport import flips, patch_sectors
from rewrite_face_curvature import transported_face_labels
from rewrite_face_vortices import distance, vertex_phases, vortices
from rewrite_growth_classification import substitute


def displacement(event, winding, owner):
    state = event['target']
    new_winding, new_owner, adjacency = vortices(state)
    population = sum(x for x in new_winding if x > 0)
    if population != 1:
        return ('annihilation' if population == 0 else 'more_winding'), None
    labels = transported_face_labels(owner, event, new_owner)
    changes = [(sign, labels[winding.index(sign)], new_winding.index(sign)) for sign in (1, -1)
               if labels[winding.index(sign)] != new_winding.index(sign)]
    if len(changes) == 2:
        return 'both_signs_move', None
    moved = 0
    if changes:
        moved, old, new = changes[0]
        # Require an identifiable material edge between the faces. It survives
        # this event, even if both of its endpoint occurrences were rewritten.
        old_boundary = {state[v][p] for (v, p), f in new_owner.items() if f == old}
        new_boundary = {state[v][p] for (v, p), f in new_owner.items() if f == new}
        if not (old_boundary & new_boundary) - {event['fresh_atom']}:
            return 'no_shared_surviving_edge', None
    return moved, (new_winding, new_owner, adjacency, labels)


def domain_walls(state, winding):
    """Each of the three phase boundaries carries the entire signed winding.

    Around a face the cyclic word of phases is closed. The net number of
    crossings k -> k+1 minus k+1 -> k is the same for every k: entries and
    exits balance at each residue. Summing all three gives 3*winding(f).
    Orient each unlike-phase bond's dual edge by the positive crossing. Each
    class is an integral flow with divergence exactly winding. For an isolated
    unit pair each class must contain a directed path between the two signs.
    Paths from different classes use disjoint edges. Their total length is
    at least three times the dual distance. With several vortices, flow
    decomposition gives the same bound with minimum total matching distance
    between positive and negative units. Cycles can contribute extra length.
    """
    _, twin, owner, _, phase = vertex_phases(state)
    adjacency = [[set() for _ in winding] for _ in range(3)]
    balance = [[0]*len(winding) for _ in range(3)]
    lengths = [0, 0, 0]
    for dart, opposite in twin.items():
        k = phase[dart[0]]
        if (phase[opposite[0]]-k) % 3 == 1:
            f, g = owner[dart], owner[opposite]
            adjacency[k][f].add(g)
            balance[k][f] += 1
            balance[k][g] -= 1
            lengths[k] += 1
    assert all(divergence == winding for divergence in balance)
    pair = winding.index(1), winding.index(-1)
    return {'unlike_phase_edges': sum(lengths), 'edges_by_phase_boundary': lengths,
            'shortest_directed_paths': [distance(graph, *pair) for graph in adjacency]}


def witness(initial, seed):
    rng = Random(seed)
    state = initial
    original = {a for row in state for a in row}
    winding, owner, adj = vortices(state)
    faces = list(range(len(winding)))
    rows = [True]*len(state)
    removed, readings, moves, separation = [], [], Counter(), Counter()
    initial_reading = [winding.index(s) for s in (1, -1)]
    old_distance = distance(adj, *initial_reading)
    distance_changes = []
    walls = domain_walls(state, winding)
    first_walls = walls
    last = rows_gone = None
    while original:
        # Competition between moves is deliberately biased in this existence
        # search. The independent trials below draw uniformly from all darts.
        events = list(flips(state))
        rng.shuffle(events)
        events.sort(key=lambda e: e['removed_atom'] not in original)
        for event in events:
            if event['removed_atom'] == last:
                continue
            moved, result = displacement(event, winding, owner)
            if result is not None:
                break
        else:
            raise ValueError('no continuation from this state in the witness search')
        old_signs = [winding.index(s) for s in (1, -1)]
        winding, owner, adj, labels = result
        faces = [labels[f] for f in faces]
        signs = [winding.index(s) for s in (1, -1)]
        readings.append([faces.index(f) for f in signs])
        # Changing adjacency alone can alter separation. Measure first on the
        # new graph with both old signs transported, then with their new faces.
        geometry_distance = distance(adj, *(labels[f] for f in old_signs))
        new_distance = distance(adj, *signs)
        after_walls = domain_walls(event['target'], winding)
        assert all(new_distance <= d <= n for d, n in zip(after_walls['shortest_directed_paths'],
                                                           after_walls['edges_by_phase_boundary']))
        if old_distance != geometry_distance or geometry_distance != new_distance:
            distance_changes.append({'flip': len(removed)+1, 'before': old_distance,
                                     'after_geometry_change': geometry_distance, 'after_sign_readout': new_distance,
                                     'domain_walls_before': walls, 'domain_walls_after': after_walls})
        walls = after_walls
        separation[new_distance] += 1
        old_distance = new_distance
        moves[moved] += 1
        rows = [tag for v, tag in enumerate(rows) if v not in event['consumed_vertices']] + [False, False]
        removed.append(event['removed_atom'])
        if rows_gone is None and not any(rows):
            rows_gone = len(removed)
        original.discard(event['removed_atom'])
        last, state = event['fresh_atom'], event['target']
    assert rows_gone is not None
    return {'tie_break_seed': seed, 'flips': len(removed), 'removed_atoms': removed,
            'all_original_rows_consumed_at_flip': rows_gone,
            'moves_by_sign_zero_means_stationary': dict(sorted(moves.items())),
            'dual_distance_counts': dict(sorted(separation.items())), 'distance_changes': distance_changes,
            'initial_domain_walls': first_walls, 'final_domain_walls': walls,
            'signed_faces_in_initial_labeling': [initial_reading]+readings}


def ordinary_trial(initial, seed):
    rng = Random(seed)
    state = initial
    original = {a for row in state for a in row}
    starting_atoms = len(original)
    winding, owner, _ = vortices(state)
    accepted = 0
    # Every atom occurs at two darts and admits at most one match. Uniform
    # proposals and rejection of blocked atoms sample the embedded jump chain;
    # absolute time is unnecessary for a first-passage probability.
    for _ in range(4096):
        v, p = divmod(rng.randrange(3*len(state)), 3)
        atom = state[v][p]
        event = next(flips(state, atom=atom), None)
        if event is None:
            continue
        moved, result = displacement(event, winding, owner)
        if result is None:
            return moved, accepted, starting_atoms-len(original)
        accepted += 1
        winding, owner, _, _ = result
        state = event['target']
        original.discard(atom)
        if not original:
            return 'complete_replacement', accepted, starting_atoms
    return 'censored', accepted, starting_atoms-len(original)


def run():
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    history = [(1, 101), (3, 76), (0, 15), (2, 137), (1, 101), (3, 149), (2, 149), (9, 141), (3, 149)]
    initial = ((0, 1, 2), (1, 2, 0))
    for site, rule in history:
        assert catalogue[rule]['boundary_transparent']
        initial = substitute(initial, site, catalogue[rule]['rhs'])
    n = 8192
    exits, replacements, steps = Counter(), Counter(), Counter()
    for seed in range(8593000, 8593000+n):
        outcome, accepted, erased = ordinary_trial(initial, seed)
        exits[outcome] += 1
        replacements[erased] += 1
        steps[accepted] += 1
    ordinary = {'trials': n, 'first_seed': 8593000, 'exit_counts': dict(sorted(exits.items())),
                'original_atoms_erased': dict(sorted(replacements.items())),
                'trackable_flips_before_exit': dict(sorted(steps.items()))}
    if exits['complete_replacement'] == exits['censored'] == 0:
        # Exact one-sided binomial upper limit for zero successes. Equality
        # with the infinite-horizon outcome needs all trials to have exited.
        ordinary['one_sided_95_percent_upper_probability'] = -expm1(log(0.05)/n)
    return {'initial_growth': history, 'initial': initial, 'ordinary_unit_match_process': ordinary,
            'complete_replacement_witness': witness(initial, 11)}


if __name__ == '__main__':
    assert max(map(len, patch_sectors().values())) <= 2
    data = run()
    Path('data/rewrite-vortex-motion.json').write_text(json.dumps(data, indent=2)+'\n')
    print(data['complete_replacement_witness']['flips'], data['ordinary_unit_match_process']['exit_counts'])
