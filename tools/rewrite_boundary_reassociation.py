#!/usr/bin/env python3
"""Exact four-port collision term for growth plus reassociation.

No pair-independence assumption: every channel retains its outside return
permutation, as determined by the actual ribbon state.
"""
import itertools
import json
from collections import Counter, defaultdict
from pathlib import Path

from rewrite_boundary_branching import TYPES, INDEX, counts
from rewrite_growth_classification import substitute, context_permutation
from rewrite_shared_incidence import canonical, ribbon


LEFT = ((0, 4, 3), (4, 1, 2))
RIGHT = ((0, 1, 4), (4, 2, 3))
CONTEXTS = tuple(itertools.permutations(range(4)))


def patch_types(patch, context):
    occurrences = defaultdict(list)
    for i, edge in enumerate(patch):
        for j, v in enumerate(edge):
            occurrences[v].append(3*i+j)
    effective = {}
    for v, ds in occurrences.items():
        if v < 4:
            effective[ds[0]] = occurrences[context[v]][0]
        else:
            a, b = ds
            effective[a], effective[b] = b, a
    face = {d: 3*(e//3)+(e%3+1)%3 for d, e in effective.items()}
    result = []
    for i in range(2):
        boundary = {3*i+j: j for j in range(3)}
        phi = []
        for start in boundary:
            cursor = face[start]
            while cursor not in boundary:
                cursor = face[cursor]
            phi.append(boundary[cursor])
        result.append(INDEX[tuple((j-1)%3 for j in phi)])
    return tuple(result)


def raw_rotations(state):
    fresh = 1+max(v for edge in state for v in edge)
    for i, outer in enumerate(state):
        for j, inner in enumerate(state):
            if i == j:
                continue
            for direction in (1, 2):
                if outer[direction] != inner[0]:
                    continue
                x = outer[0]
                if direction == 1:
                    a, b, c = inner[1], inner[2], outer[2]
                    new = ((x, a, fresh), (fresh, b, c))
                    boundary = (3*i, 3*j+1, 3*j+2, 3*i+2)
                else:
                    a, b, c = outer[1], inner[1], inner[2]
                    new = ((x, fresh, c), (fresh, a, b))
                    boundary = (3*i, 3*i+1, 3*j+1, 3*j+2)
                target = tuple(edge for k, edge in enumerate(state) if k not in (i, j))+new
                yield i, j, direction, boundary, target


def outside_return(state, boundary):
    occurrences = defaultdict(list)
    for i, edge in enumerate(state):
        for j, v in enumerate(edge):
            occurrences[v].append(3*i+j)
    alpha = {}
    for a, b in occurrences.values():
        alpha[a], alpha[b] = b, a
    positions = {dart: j for j, dart in enumerate(boundary)}
    result = []
    for start in boundary:
        cursor = alpha[start]
        while cursor not in positions:
            cursor = alpha[3*(cursor//3)+(cursor%3+1)%3]
        result.append(positions[cursor])
    return tuple(result)


def delta_counts(old, new):
    return tuple(new.count(i)-old.count(i) for i in range(6))


def generator_record(state, table):
    initial = counts(state)
    jumps, channels, witnesses = Counter(), Counter(), []
    for i, j, direction, boundary, target in raw_rotations(state):
        context = outside_return(state, boundary)
        channel = table[direction, context]
        actual = tuple(a-b for a, b in zip(counts(target), initial))
        assert actual == tuple(channel['count_increment'])
        assert ribbon(target)['orientable_thickening_genus'] == ribbon(state)['orientable_thickening_genus']
        jumps[actual] += 1
        channels[direction, context] += 1
        witnesses.append({'consumed_occurrences': [i, j], 'direction': direction,
                          'outside_return': context, 'count_increment': actual, 'target': target})
    drift = [sum(delta[k]*rate for delta, rate in jumps.items()) for k in range(6)]
    return {'initial_counts': initial, 'jumps': jumps, 'channels': channels,
            'drift': drift, 'event_witnesses': witnesses}


def run():
    table = {}
    for context in CONTEXTS:
        left, right = patch_types(LEFT, context), patch_types(RIGHT, context)
        for direction, before, after in ((1, left, right), (2, right, left)):
            table[direction, context] = {'direction': direction, 'outside_return': context,
                                         'old_types': before, 'new_types': after,
                                         'count_increment': delta_counts(before, after)}
    pair_groups = defaultdict(list)
    for row in table.values():
        pair_groups[row['direction'], row['old_types']].append(row)
    pair_failure = next(([a, b] for group in pair_groups.values() for a in group for b in group
                         if a['count_increment'] != b['count_increment']), None)
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())
    rules = [r['rhs'] for r in catalogue['connected_rules']]
    seeds = [((0, 1, 2), (1, 0, 2)), ((0, 1, 2), (1, 2, 0))]
    states = sorted({canonical(substitute(seed, i, rule)) for seed in seeds for i in range(2) for rule in rules})
    grouped, nonclosure, total_events = {}, None, 0
    for state in states:
        record = generator_record(state, table)
        total_events += len(record['event_witnesses'])
        key = (record['initial_counts'], ribbon(state)['orientable_thickening_genus'])
        if key in grouped and nonclosure is None:
            other, previous = grouped[key]
            if previous['jumps'] != record['jumps']:
                delta = next(d for d in sorted(set(previous['jumps']) | set(record['jumps']))
                             if previous['jumps'][d] != record['jumps'][d])
                nonclosure = {'states': [other, state], 'identical_counts': key[0], 'same_genus': key[1],
                              'distinguishing_increment': delta,
                              'rates': [previous['jumps'][delta], record['jumps'][delta]],
                              'raw_drift_vectors': [previous['drift'], record['drift']]}
        else:
            grouped.setdefault(key, (state, record))
    old = json.loads(Path('data/rewrite-boundary-branching.json').read_text())
    hidden = tuple(tuple(edge) for edge in old['transparent_hidden_genus_witness']['states'][1])
    hidden_record = generator_record(hidden, table)
    restored = [w for w in hidden_record['event_witnesses'] if w['count_increment'][3] > 0]
    susceptibility = None
    if restored:
        intermediate = restored[0]['target']
        site = next(i for i in range(len(intermediate)) if context_permutation(intermediate, i) == TYPES[3])
        reversing = next(r['rhs'] for r in catalogue['connected_rules'] if r['boundary_signature'] == [[0, 2, 1]])
        final = substitute(intermediate, site, reversing)
        assert ribbon(final)['orientable_thickening_genus'] == 0
        susceptibility = {'initial': hidden, 'reassociation': restored[0],
                          'second_growth_occurrence': site, 'second_growth_rhs': reversing, 'final': final,
                          'genera': [1, 1, 0],
                          'scope': 'The second move is an explicit nontransparent perturbation from the full growth catalogue, not part of the 49-rule control.'}
    result = {'scope': 'Exact two-relationship reassociation channels on resolved degree-two ribbon graphs; '
                       'growth contribution remains the separately derived transparent-rule generator.',
              'six_type_order': TYPES, 'channels': list(table.values()),
              'ordered_pair_type_nonclosure': pair_failure,
              'finite_raw_census': {'states': len(states), 'raw_events': total_events,
                                   'all_count_increments_equal_boundary_channel': True},
              'six_count_nonclosure_under_reassociation': nonclosure,
              'two_move_handle_removal_witness': susceptibility,
              'hidden_handle_probe_response': {'state': hidden, 'initial_counts': hidden_record['initial_counts'],
                                              'genus': ribbon(hidden)['orientable_thickening_genus'],
                                              'reassociation_drift': hidden_record['drift'],
                                              'events_restoring_local_handle_removal_probe': restored,
                                              'all_raw_events': hidden_record['event_witnesses']}}
    Path('data/rewrite-boundary-reassociation.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: result[k] for k in ('ordered_pair_type_nonclosure', 'finite_raw_census',
                                            'six_count_nonclosure_under_reassociation',
                                            'hidden_handle_probe_response')}, indent=2))


if __name__ == '__main__':
    run()
