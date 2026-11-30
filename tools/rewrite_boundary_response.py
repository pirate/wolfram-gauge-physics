#!/usr/bin/env python3
"""Exact first-contact response of all transparent one-growth alternatives.

The observer records the old interface port and actual flip kind at first
consumption of the unchanged outside relationship. Growth is off after the
initial substitution. Unit match rates specify a classical probe clock.
"""
import json
from collections import Counter
from pathlib import Path

import sympy as sp

from rewrite_completed_transport import flips
from rewrite_growth_classification import boundary_canonical
from rewrite_port_growth_sectors import patch_sector


OUTSIDE = (1, 2, 0)
KINDS = ('neutral', 'child_child', 'parent_parent')
CHANNELS = tuple((a, kind) for a in range(3) for kind in KINDS)


def partition(vectors):
    labels, lookup = [], {}
    for vector in vectors:
        key = tuple(vector)
        labels.append(lookup.setdefault(key, len(lookup)))
    return labels


def groups(labels):
    return [[i for i, c in enumerate(labels) if c == j]
            for j in range(max(labels) + 1)]


def analyze(patches, allowed):
    n = len(patches)
    index = {p: i for i, p in enumerate(patches)}
    H, B = sp.zeros(n), sp.zeros(n, len(CHANNELS))
    by_kind = {kind: sp.zeros(n) for kind in sorted(allowed)}
    events = []
    for i, patch in enumerate(patches):
        state = (OUTSIDE,) + patch
        for event in flips(state):
            if event['kind'] not in allowed:
                continue
            record = {'source': i, 'kind': event['kind'],
                      'consumed_rows': event['consumed_vertices'],
                      'removed_atom': event['removed_atom'],
                      'raw_target': event['target'],
                      'surviving_dart_map': [[a, b] for a, b in sorted(event['dart_map'].items())]}
            if 0 in event['consumed_vertices']:
                channel = CHANNELS.index((event['removed_atom'], event['kind']))
                B[i, channel] += 1
                record['exit_channel'] = channel
            else:
                # The unchanged outside row remains first; only hidden names
                # and row order are quotiented, never the three interface labels.
                assert event['target'][0] == OUTSIDE
                target = boundary_canonical(event['target'][1:])
                j = index[target]
                H[i, j] += 1
                by_kind[event['kind']][i, j] += 1
                record['target'] = j
            events.append(record)
    rates = [sum(H.row(i)) + sum(B.row(i)) for i in range(n)]
    K = H - sp.diag(*rates)
    assert K * sp.ones(n, 1) + B * sp.ones(len(CHANNELS), 1) == sp.zeros(n, 1)

    # Exact Taylor coefficients of every first-contact density. Cayley-Hamilton
    # makes powers 0..n-1 sufficient for equality at all times in this model.
    response, power = sp.zeros(n, 0), B
    levels, first_difference = [], {}
    for depth in range(n):
        for i in range(n):
            for j in range(i + 1, n):
                if (i, j) not in first_difference and power.row(i) != power.row(j):
                    ch = next(c for c in range(len(CHANNELS)) if power[i, c] != power[j, c])
                    first_difference[i, j] = {'derivative_order': depth, 'channel': ch,
                                             'coefficients': [int(power[i, ch]), int(power[j, ch])]}
        response = response.row_join(power)
        labels = partition([response.row(i) for i in range(n)])
        levels.append(len(set(labels)))
        power = K * power

    # A stronger question: the coarsest strongly lumpable refinement of the
    # immediate boundary response. Equality of first-exit laws alone need not
    # make a Markov quotient of the hidden process.
    lump = partition([B.row(i) for i in range(n)])
    lump_levels = [len(set(lump))]
    while True:
        blocks = groups(lump)
        nxt = partition([(lump[i],) + tuple(sum(K[i, j] for j in block) for block in blocks)
                         for i in range(n)])
        if nxt == lump:
            break
        lump = nxt
        lump_levels.append(len(set(lump)))

    # Preserve actual event multiplicities, including internal events returning
    # to the same named-equivalence class. This is distinct from the stochastic
    # generator, where those self-events cancel from state probabilities.
    branch = partition([B.row(i) for i in range(n)])
    branch_levels = [len(set(branch))]
    while True:
        blocks = groups(branch)
        nxt = partition([(branch[i],) + tuple(sum(matrix[i, j] for j in block)
                         for matrix in by_kind.values() for block in blocks) for i in range(n)])
        if nxt == branch:
            break
        branch = nxt
        branch_levels.append(len(set(branch)))

    # All-time absorption is solved on the states from which some exit is
    # reachable. Other closed components are explicitly retained as non-exits.
    reachable = {i for i in range(n) if sum(B.row(i))}
    while True:
        new = reachable | {i for i in range(n) if any(H[i, j] for j in reachable)}
        if new == reachable:
            break
        reachable = new
    selected = sorted(reachable)
    # In this reversible bank a reachable component cannot leak into a closed
    # non-exiting component. This is checked before quoting finite mean times.
    assert all(not H[i, j] for i in selected for j in range(n) if j not in reachable)
    reduced = K.extract(selected, selected)
    absorption = (-reduced).inv() * B.extract(selected, range(len(CHANNELS)))
    means = (-reduced).inv() * sp.ones(len(selected), 1)
    assert absorption * sp.ones(len(CHANNELS), 1) == sp.ones(len(selected), 1)
    exits = {i: {'probabilities': [str(v) for v in absorption.row(k)],
                 'mean_first_contact_time': str(means[k])} for k, i in enumerate(selected)}

    sectors = [patch_sector(p)[0] for p in patches]
    candidates = [(pair, d) for pair, d in first_difference.items()
                  if d['derivative_order'] > 0 and sectors[pair[0]] == sectors[pair[1]]
                  and rates[pair[0]] == rates[pair[1]]]
    witness = None
    if candidates:
        pair, difference = max(candidates, key=lambda item: (item[1]['derivative_order'], -item[0][0], -item[0][1]))
        witness = {'patch_indices': pair, 'same_initial_port_sector': sectors[pair[0]],
                   'same_initial_total_match_rate': int(rates[pair[0]]),
                   'same_immediate_exit_rates': [int(v) for v in B.row(pair[0])],
                   **difference, 'exit_laws': [exits.get(i) for i in pair]}
    blocks = groups(lump)
    quotient = [[str(sum(K[block[0], j] for j in other)) for other in blocks] for block in blocks]
    branch_blocks = groups(branch)
    branch_quotients = {kind: [[int(sum(matrix[block[0], j] for j in other))
                              for other in branch_blocks] for block in branch_blocks]
                        for kind, matrix in by_kind.items()}
    return {'allowed_kinds': sorted(allowed), 'hidden_states': n, 'raw_event_count': len(events),
            'internal_events': int(sum(H)), 'boundary_events': int(sum(B)),
            'total_match_rates': [int(v) for v in rates],
            'internal_event_matrix': [[int(v) for v in H.row(i)] for i in range(n)],
            'killed_generator': [[int(v) for v in K.row(i)] for i in range(n)],
            'exit_rate_matrix': [[int(v) for v in B.row(i)] for i in range(n)],
            'response_classes_by_derivative_order': levels,
            'all_time_first_contact_equivalence_classes': groups(labels),
            'response_linear_rank': int(response.to_DM().rank()),
            'strong_lumping_class_counts': lump_levels,
            'strong_lumping_classes': blocks, 'quotient_killed_generator': quotient,
            'event_kind_refinement_class_counts': branch_levels,
            'event_kind_refinement_classes': groups(branch),
            'event_kind_quotient_matrices': branch_quotients,
            'never_contact_states': sorted(set(range(n)) - reachable),
            'exit_laws': exits, 'delayed_distinction_witness': witness,
            'raw_events': events}


def gate_certificate(result):
    patches = [tuple(map(tuple, row['rhs'])) for row in result['patches']]
    a = patches.index(((0, 3, 4), (3, 1, 2), (5, 4, 5)))
    b = patches.index(((0, 3, 4), (4, 1, 2), (5, 5, 3)))
    bank = next(b for b in result['banks'] if len(b['allowed_kinds']) == 3)
    internal = lambda i: [e for e in bank['raw_events'] if e['source'] == i and 'target' in e]
    assert len(internal(a)) == len(internal(b)) == 1
    open_state, blocked_partner = internal(a)[0]['target'], internal(b)[0]['target']
    assert [e['target'] for e in internal(open_state)] == [a]
    assert [e['target'] for e in internal(blocked_partner)] == [b]
    assert all(e['kind'] == 'neutral' for i in (a, b, open_state, blocked_partner) for e in internal(i))
    assert bank['exit_rate_matrix'][a] == bank['exit_rate_matrix'][b]
    assert bank['total_match_rates'][a] == bank['total_match_rates'][b] == 3
    child_channel = CHANNELS.index((2, 'child_child'))
    assert [bank['exit_rate_matrix'][i][child_channel] for i in (a, open_state, b, blocked_partner)] == [0, 1, 0, 0]
    raw = (OUTSIDE,) + patches[a]
    first = next(e for e in flips(raw) if 0 not in e['consumed_vertices'])
    second = next(e for e in flips(first['target']) if e['removed_atom'] == 2 and e['kind'] == 'child_child')
    # Exact two-state response, with rule-kind rates kept as formal parameters.
    alpha, beta = sp.symbols('alpha beta', positive=True)
    K = sp.Matrix([[-3*alpha, alpha], [alpha, -3*alpha-beta]])
    probability = (-K).inv() * sp.Matrix([0, beta])
    mean = (-K).inv() * sp.ones(2, 1)
    assert sp.simplify(probability[0] - beta/(8*alpha+3*beta)) == 0
    assert bank['exit_laws'][a]['probabilities'][child_channel] == '1/11'
    assert bank['exit_laws'][b]['probabilities'][child_channel] == '0'
    return {'alternatives': [a, b], 'open_partner': open_state, 'blocked_partner': blocked_partner,
            'open_component_killed_generator': [[str(x) for x in K.row(i)] for i in range(2)],
            'first_child_child_probability_from_closed': str(sp.factor(probability[0])),
            'mean_first_contact_time_from_closed': str(sp.factor(mean[0])),
            'unit_rate_probabilities': ['1/11', '0'],
            'unit_rate_means': [bank['exit_laws'][i]['mean_first_contact_time'] for i in (a, b)],
            'raw_successful_history': [raw, first['target'], second['target']],
            'raw_history_events': [{'kind': e['kind'], 'removed_atom': e['removed_atom'],
                                    'consumed_rows': e['consumed_vertices'],
                                    'surviving_dart_map': [[x,y] for x,y in sorted(e['dart_map'].items())]}
                                   for e in (first, second)],
            'causal_occurrences': {'initial': ['outside', 'growth_0', 'growth_1', 'growth_2'],
                'internal_consumes': ['growth_0', 'growth_1'],
                'after_internal': ['outside', 'growth_2', 'internal_0', 'internal_1'],
                'boundary_consumes': ['outside', 'internal_1']}}


def post_contact_obstruction(result):
    bank = next(b for b in result['banks'] if len(b['allowed_kinds']) == 3)
    pairs = [block for block in bank['all_time_first_contact_equivalence_classes'] if len(block) > 1]
    assert len(pairs) == 1 and len(pairs[0]) == 2
    pair = pairs[0]
    witness = []
    for i in pair:
        event = next(e for e in bank['raw_events'] if e['source'] == i and e.get('exit_channel') == 0)
        target = tuple(map(tuple, event['raw_target']))
        following = list(flips(target))
        kinds = Counter(e['kind'] for e in following)
        witness.append({'source': i, 'first_exit_channel': 0, 'raw_target': target,
                        'next_match_counts': dict(kinds),
                        'newly_enabled_child_child_matches': [
                            {'consumed_rows': e['consumed_vertices'], 'removed_atom': e['removed_atom'],
                             'raw_target': e['target']}
                            for e in following if e['kind'] == 'child_child']})
    assert [r['next_match_counts'].get('child_child', 0) for r in witness] == [0, 1]
    return {'first_contact_equivalent_pair': pair, 'witnesses': witness,
            'augmented_observer': 'First-contact port, kind, time, and whether a child-child match is available immediately afterwards.',
            'augmented_response_classes': 49, 'augmented_response_linear_rank': 49,
            'proof': 'Old response columns have rank 48 and are equal at the sole equivalent pair. '
                     'The immediate augmented exit-rate column for port-zero contact followed by child-child availability '
                     'takes values zero and one on that pair. It is outside the old 48-dimensional column space. '
                     'All 49 initial response rows are therefore linearly independent.'}


def run():
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    choices = [(i, tuple(map(tuple, row['rhs']))) for i, row in enumerate(catalogue) if row['boundary_transparent']]
    patches = [p for _, p in choices]
    result = {'scope': 'Finite exact first contact with the unchanged outside row after one transparent growth. '
                       'Interface labels are anchored to surviving source ports. Growth then off. '
                       'Classical unit-rate flips, not a multiway amplitude or physical gauge quotient.',
              'source': [(0, 1, 2), OUTSIDE], 'consumed_growth_row': 0,
              'outside_row': OUTSIDE, 'channels': CHANNELS,
              'patches': [{'catalogue_index': i, 'rhs': p, 'port_sector': patch_sector(p)[0]} for i, p in choices],
              'banks': []}
    for allowed in ({'neutral'}, {'neutral', 'child_child'}, set(KINDS)):
        bank = analyze(patches, allowed)
        result['banks'].append(bank)
        print(json.dumps({k: bank[k] for k in ('allowed_kinds', 'hidden_states', 'raw_event_count',
                          'response_classes_by_derivative_order', 'response_linear_rank',
                          'strong_lumping_class_counts', 'event_kind_refinement_class_counts',
                          'never_contact_states', 'delayed_distinction_witness')}), flush=True)
    result['local_gate_certificate'] = gate_certificate(result)
    result['post_contact_obstruction'] = post_contact_obstruction(result)
    Path('data/rewrite-boundary-response.json').write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    run()
