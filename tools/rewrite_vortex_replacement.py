"""First passage to complete primitive replacement during a single vortex pair.

Three triangular growth substitutions produce the preparation. For the last
patch keep the same cyclic geometry while changing which ports mark its
parents. From each start, exhaust disk flips up to the first loss of exactly
one +1 and one -1 winding. Killing the path there makes a later rebirth
irrelevant. Renaming an atom can never count as replacement.

Let m be the atom count and S the proposal-count matrix on states with a
nonempty subset of original atoms (or rows) still present. Proposals on
blocked atoms leave both state and subset unchanged. Let b count proposals
that erase the last original primitive and still have one pair. The eventual
probability solves m u = S u + b; exits losing the pair have value zero.
Iterating from zero and one with OUTWARD integer rounding encloses the
probability, including the infinite tail. Every atom has the same proposal
rate and at most one eligible flip, as in the unit-match process. Erasing
every original atom also erases every original row, since deleting an atom
consumes both rows meeting it. These are probabilities for the specified
preparations, not for the growth bank as a whole.

uv run --with numpy --with scipy --with sympy --with networkx python tools/rewrite_vortex_replacement.py
"""
import json
from array import array
from collections import Counter, deque
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
from typing import NamedTuple

import numpy as np
from scipy.sparse import csr_matrix

from rewrite_completed_transport import flips, patch_sectors
from rewrite_face_curvature import ribbon_key, rooted_orders, transported_face_labels
from rewrite_face_vortices import distance, vortices
from rewrite_growth_classification import substitute


class Move(NamedTuple):
    target: int
    removed: int
    rows: tuple
    atoms: tuple
    changed_signs: int


@lru_cache(maxsize=65536)
def ordering(state):
    # A tied rooting differs by an automorphism. Retain one explicit map as
    # well as its canonical state so passive tags travel with their primitives.
    return min(rooted_orders(state))


@lru_cache(maxsize=65536)
def winding_data(state):
    winding, owner, _ = vortices(state)
    population = sum(x for x in winding if x > 0)
    if population != 1:
        return population, (), ()
    by_dart = tuple(tuple(winding[owner[v,p]] for p in range(3)) for v in range(len(state)))
    signed = tuple(tuple(d for d, f in owner.items() if winding[f] == sign) for sign in (1, -1))
    return population, by_dart, signed


def excursion(initial):
    states = [ordering(initial)[0]]
    index = {states[0]: 0}
    moves, exits = [], []
    for state in states:
        row, killed = [], Counter()
        for event in flips(state):
            target, order = ordering(event['target'])
            population, target_winding, _ = winding_data(target)
            if population != 1:
                killed[population] += 1
                continue
            if target not in index:
                index[target] = len(states)
                states.append(target)
            # Bits name target slots; zero denotes a newly produced primitive.
            # Raw targets put surviving rows in source order before the two outputs.
            origins = [v for v in range(len(state)) if v not in event['consumed_vertices']] + [-1, -1]
            rows = tuple(0 if origins[v] < 0 else 1 << origins[v] for v in order)
            atoms = {a: b for u, v in enumerate(order) for a, b in zip(target[u], event['target'][v])}
            atom_bits = tuple(0 if atoms[a] == event['fresh_atom'] else 1 << atoms[a] for a in range(len(atoms)))
            # At least three boundary darts carry a winding face, while only
            # the two diagonal darts vanish. A surviving dart identifies it.
            to_canonical = {v: u for u, v in enumerate(order)}
            changed = 0
            for sign, darts in zip((1, -1), winding_data(state)[2]):
                old = next(d for d in darts if d in event['dart_map'])
                v, p = event['dart_map'][old]
                changed += target_winding[to_canonical[v]][p] != sign
            row.append(Move(index[target], event['removed_atom'], rows, atom_bits, changed))
        moves.append(row)
        exits.append(killed)
    # Reversibility makes the untagged live component connected both ways.
    assert all(any(r.target == i for r in moves[e.target]) for i, row in enumerate(moves) for e in row)
    return states, index, moves, exits


def transport(mask, target_bits):
    return sum(1 << i for i, bit in enumerate(target_bits) if mask & bit)


def probability(moves, exits, starts, field, m):
    n = len(getattr(moves[0][0], field))
    stride = 1 << n
    # Only a small fraction of all state/subset pairs occur. A packed index
    # lets the BFS retain all reachable tagged states and their multiplicities.
    lookup = array('i', [-1]) * (len(moves)*stride)
    keys = array('I')
    def intern(key):
        if lookup[key] < 0:
            lookup[key] = len(keys)
            keys.append(key)
        return lookup[key]
    roots = [intern(i*stride + stride-1) for i in starts]
    targets, multiplicities, offsets, successes = array('i'), array('q'), array('i', [0]), array('q')
    for i, key in enumerate(keys):
        state, mask = divmod(key, stride)
        success = 0
        for event in moves[state]:
            new = transport(mask, getattr(event, field))
            if new:
                targets.append(intern(event.target*stride+new))
                multiplicities.append(1)
            else:
                success += 1
        idle = m - len(moves[state]) - sum(exits[state].values())
        assert idle >= 0
        if idle:
            targets.append(i)
            multiplicities.append(idle)
        offsets.append(len(targets))
        successes.append(success)
    del lookup
    size = len(keys)
    matrix = csr_matrix((np.asarray(multiplicities), np.asarray(targets), np.asarray(offsets)), shape=(size, size))
    # Integer bounds include every rounding error. The largest numerator is
    # m*scale+m-1, including the upward rounding offset, even at the first step.
    scale = 1 << 56
    assert m*(scale+1) < np.iinfo(np.int64).max
    boundary = np.asarray(successes)*scale
    low, high = np.zeros(size, dtype=np.int64), np.full(size, scale, dtype=np.int64)
    iterations = 0
    while max(high[roots]-low[roots]) > 256:
        low = (matrix @ low + boundary)//m
        high = (matrix @ high + boundary + m-1)//m
        iterations += 1
    return {'number_of_starts': len(starts), 'tagged_states_reachable_from_any_start': size,
            'iterations': iterations, 'bounds': [
        [str(Fraction(int(v[i]), scale)) for v in (low, high)] for i in roots]}


def replaceable_primitives(moves, field, maximum_changed):
    """Exact simultaneous turnover in each recurrent component of allowed moves.

    First solve single-tag reachability. If a tag survives a step into a
    replaceable slot, its source slot is replaceable too. Conversely the
    least fixed point only marks slots with an actual finite path to deletion.

    These individual possibilities can be realized together. After deleting
    one tag, return to the original untagged state along allowed reverse
    edges. Permanently protected tags must still occupy protected slots:
    arriving in a replaceable slot would give them a path to deletion.
    Their transport is injective, so they fill all the protected slots on
    return. Every remaining original tag outside these slots can therefore
    be deleted by another excursion. Induction erases all replaceable tags.
    """
    allowed = [[e for e in row if e.changed_signs <= maximum_changed] for row in moves]
    masks = [0]*len(moves)
    for i, row in enumerate(allowed):
        for e in row:
            assert any(r.target == i for r in allowed[e.target])
            carry = getattr(e, field)
            masks[i] |= ((1 << len(carry))-1) ^ sum(carry)
    while True:
        changed = False
        for i, row in enumerate(allowed):
            previous = masks[i]
            for e in row:
                masks[i] |= sum(bit for j, bit in enumerate(getattr(e, field)) if masks[e.target] & (1 << j))
            changed |= previous != masks[i]
        if not changed:
            return masks


def turnover_by_face_transport(moves, start_indices):
    report = {}
    for maximum_changed in (0, 1, 2):
        histogram = {}
        by_start = {}
        for field in ('atoms', 'rows'):
            masks = replaceable_primitives(moves, field, maximum_changed)
            counts = Counter(mask.bit_count() for mask in masks)
            histogram[field] = dict(sorted(counts.items()))
            by_start[field] = [masks[i].bit_count() for i in start_indices]
        report[maximum_changed] = {'all_states_by_maximum_replaceable': dict(histogram),
                                   'maximum_replaceable_from_starts': by_start}
    return report


def shortest_replacement(moves, start, n, forbid_inverse=False):
    # Every still-original atom needs a separate deletion. Search by the
    # number of other deletions; exhausting each smaller allowance proves
    # minimality without trying all paths up to the eventual witness length.
    @lru_cache(None)
    def search(state, mask, allowance, last_fresh):
        if not mask:
            return ()
        for event in moves[state]:
            if event.removed == last_fresh:
                continue
            cost = int(not (mask & (1 << event.removed)))
            if cost <= allowance:
                # Flipping the new diagonal immediately undoes the preceding
                # disk flip. Keep that atom in target coordinates when requested.
                fresh = event.atoms.index(0) if forbid_inverse else -1
                path = search(event.target, transport(mask, event.atoms), allowance-cost, fresh)
                if path is not None:
                    return (event.removed,) + path
        return None
    for allowance in range(n+1):
        path = search(start, (1 << n)-1, allowance, -1)
        if path is not None:
            return path
    raise ValueError(f'no replacement path found through {2*n} flips')


def return_path(moves, start, end):
    parents, pending = {start: None}, deque([start])
    while end not in parents:
        i = pending.popleft()
        for e in moves[i]:
            if e.target not in parents:
                parents[e.target] = i, e.removed
                pending.append(e.target)
    path = []
    while parents[end] is not None:
        end, atom = parents[end]
        path.append(atom)
    return tuple(reversed(path))


def replay(state, choices):
    # Replay on raw growing names so replacement is visible without relying
    # on a canonical numbering or a representative of a symmetry class.
    original = {a for row in state for a in row}
    tags = list(range(len(state)))
    winding, owner, _ = vortices(state)
    labels = list(range(len(winding)))
    history = []
    for choice in choices:
        canonical, order = ordering(state)
        names = {c: a for i, v in enumerate(order) for c, a in zip(canonical[i], state[v])}
        event, = flips(state, atom=names[choice])
        tags = [t for i, t in enumerate(tags) if i not in event['consumed_vertices']] + [None, None]
        original.discard(event['removed_atom'])
        state = event['target']
        winding, target_owner, adjacency = vortices(state)
        assert sum(x for x in winding if x > 0) == 1
        mapped = transported_face_labels(owner, event, target_owner)
        labels = [mapped[f] for f in labels]
        signs = [winding.index(s) for s in (1, -1)]
        history.append({'removed_atom': event['removed_atom'], 'fresh_atom': event['fresh_atom'],
                        'surviving_original_atoms': len(original), 'surviving_original_rows': sum(t is not None for t in tags),
                        'signed_faces_in_initial_labeling': [labels.index(f) for f in signs],
                        'dual_distance': distance(adjacency, *signs)})
        owner = target_owner
    return state, history


def run():
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    state = ((0, 1, 2), (1, 2, 0))
    rule = ((0, 3, 4), (3, 1, 5), (4, 5, 2))
    for v in (0, 1):
        state = substitute(state, v, rule)
    base = substitute(state, 4, rule)
    # Rotate the last two triples independently, keeping each inherited
    # external child in a child slot. These four RHSs occur in the catalogue.
    variants = {}
    for r in catalogue:
        rhs = tuple(map(tuple, r['rhs']))
        if r['boundary_transparent'] and rhs[0] == rule[0] and all(
                any(other in (row, row[1:]+row[:1], row[2:]+row[:2]) for other in rhs[1:]) for row in rule[1:]):
            initial = substitute(state, 4, rhs)
            assert ribbon_key(initial) == ribbon_key(base) and winding_data(initial)[0] == 1
            variants[rhs] = initial
    assert len({ordering(v)[0] for v in variants.values()}) == len(variants) == 4 and rule in variants
    results = []
    while variants:
        first = next(iter(variants.values()))
        states, index, moves, exits = excursion(first)
        patches = [r for r, s in variants.items() if ordering(s)[0] in index]
        starts = [index[ordering(variants[r])[0]] for r in patches]
        m = len(set(a for row in first for a in row))
        bounds = {key: probability(moves, exits, starts, key, m) for key in ('rows', 'atoms')}
        turnover = turnover_by_face_transport(moves, starts)
        for j, r in enumerate(patches):
            initial = variants.pop(r)
            start = starts[j]
            assert Fraction(bounds['atoms']['bounds'][j][0]) > 0
            path = shortest_replacement(moves, start, m)
            end = start
            for atom in path:
                end = next(e.target for e in moves[end] if e.removed == atom)
            back = return_path(moves, end, start)
            final, history = replay(initial, path+back)
            assert ordering(final)[0] == ordering(initial)[0]
            assert history[len(path)-1]['surviving_original_rows'] == history[len(path)-1]['surviving_original_atoms'] == 0
            direct = shortest_replacement(moves, start, m, forbid_inverse=True)
            _, nonbacktracking = replay(initial, direct)
            assert nonbacktracking[-1]['surviving_original_atoms'] == 0
            assert all(a['fresh_atom'] != b['removed_atom'] for a, b in zip(nonbacktracking, nonbacktracking[1:]))
            record = {'last_growth_rule': r, 'initial': initial, 'one_pair_states': len(states),
                      'exit_positive_winding': dict(sorted(sum(exits, Counter()).items())),
                      'first_jump_counts_by_number_of_signs_moving': dict(sorted(Counter(
                          e.changed_signs for e in moves[start]).items())),
                      'one_pair_directed_matches_by_number_of_signs_moving': dict(sorted(Counter(
                          e.changed_signs for row in moves for e in row).items())),
                      'minimum_flips_without_immediate_inverse': len(direct),
                      'nonbacktracking_removed_atoms': [e['removed_atom'] for e in nonbacktracking],
                      'turnover_by_maximum_signs_moving_per_flip': {
                          k: {'all_states_by_maximum_replaceable': v['all_states_by_maximum_replaceable'],
                              'maximum_replaceable_from_preparation': {f: x[j] for f, x in
                                                   v['maximum_replaceable_from_starts'].items()}}
                          for k, v in turnover.items()},
                      'first_passage': {f: {**{k:v for k,v in row.items() if k != 'bounds'},
                                            'bounds': row['bounds'][j]} for f, row in bounds.items()},
                      'minimum_flips_replacing_all_atoms': len(path), 'return_cycle': history}
            results.append(record)
            print(r, len(states), len(path), float(Fraction(bounds['atoms']['bounds'][j][0])), flush=True)
    # Two other growth histories found in the size-eight search give finite
    # controls for primitive turnover. Each successive integer denotes a raw
    # removed atom; [site, rule] denotes a growth substitution at that row.
    controls = []
    histories = [
        [[0, 100], 4, 5, 7, 8, [2, 23], 0, 11, 14, 6, [3, 92], 12],
        [[1, 106], 5, 1, 7, 4, [3, 70], 3, 8, 13, 11, [1, 135]],
    ]
    for history in histories:
        state = ((0, 1, 2), (1, 2, 0))
        for step in history:
            if isinstance(step, int):
                event, = flips(state, atom=step)
                state = event['target']
            else:
                site, k = step
                state = substitute(state, site, catalogue[k]['rhs'])
        states, _, moves, _ = excursion(state)
        assert winding_data(state)[0] == 1
        _, order = ordering(state)
        rows = replaceable_primitives(moves, 'rows', 2)[0]
        protected = [order[v] for v in range(len(state)) if not rows & (1 << v)]
        controls.append({'growth_and_flip_history': history, 'one_pair_states': len(states),
                         'initial': state, 'permanently_surviving_initial_rows_during_pair': protected})
    return {'seed': ((0, 1, 2), (1, 2, 0)), 'growth_sites': [0, 1, 4], 'first_two_rules': [rule, rule],
            'preparations': results, 'other_growth_histories': controls}


if __name__ == '__main__':
    assert max(map(len, patch_sectors().values())) <= 2
    result = run()
    Path('data/rewrite-vortex-replacement.json').write_text(json.dumps(result, indent=2)+'\n')
