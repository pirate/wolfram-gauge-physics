#!/usr/bin/env python3
"""Exact composition and first-contact failure of two grown patch interfaces."""
import json
from collections import Counter
from pathlib import Path

import sympy as sp

from rewrite_completed_transport import flips
from rewrite_growth_classification import boundary_canonical, substitute


SEW = (1, 2, 0)


def join(left, right):
    names = {0: 1, 1: 2, 2: 0, 3: 6, 4: 7, 5: 8}
    return left + tuple(tuple(names[a] for a in row) for row in right)


def split(target, owners):
    result = []
    for owner in (0, 1):
        rows = tuple(row for row, v in zip(target, owners) if v == owner)
        assert len(rows) == 3
        if owner:
            inverse = {1: 0, 2: 1, 0: 2}
            rows = tuple(tuple(inverse.get(a, a) for a in row) for row in rows)
        result.append(boundary_canonical(rows))
    return tuple(result)


def cut(target, owners):
    ends = {}
    for v, row in enumerate(target):
        for p, atom in enumerate(row):
            ends.setdefault(atom, []).append((v, p))
    edges = [a for a, ds in ends.items() if owners[ds[0][0]] != owners[ds[1][0]]]
    return {'crossing_atoms': sorted(edges), 'size': len(edges),
            'boundary_parent_counts': [sum(p == 0 for a in edges for v, p in ends[a] if owners[v] == side)
                                       for side in (0, 1)]}


def pair_record(i, j, patches, index, expected_H):
    state = join(patches[i], patches[j])
    seed = ((0, 1, 2), (1, 2, 0))
    left_then_right = substitute(substitute(seed, 0, patches[i]), 0, patches[j])
    right_then_left = substitute(substitute(seed, 1, patches[j]), 0, patches[i])
    swap_fresh = {0: 0, 1: 1, 2: 2, 3: 6, 4: 7, 5: 8, 6: 3, 7: 4, 8: 5}
    identified_reverse = tuple(tuple(swap_fresh[a] for a in row)
                               for row in right_then_left[3:] + right_then_left[:3])
    assert state == left_then_right == identified_reverse
    internal = Counter()
    contacts = []
    for event in flips(state):
        u, v = event['consumed_vertices']
        owners = [int(k >= 3) for k in range(6) if k not in (u, v)]
        if (u < 3) == (v < 3):
            side = int(u >= 3)
            owners += [side, side]
            a, b = split(event['target'], owners)
            ii, jj = index[a], index[b]
            assert (jj == j) if side == 0 else (ii == i)
            internal[side, ii if side == 0 else jj] += 1
        else:
            assignments = [cut(event['target'], owners + [a, 1-a]) for a in (0, 1)]
            contacts.append({'source_patch_indices': [i, j], 'kind': event['kind'],
                             'removed_interface_atom': event['removed_atom'],
                             'consumed_rows': [u, v], 'target': event['target'],
                             'fresh_atom': event['fresh_atom'],
                             'surviving_dart_map': [[a, b] for a, b in sorted(event['dart_map'].items())],
                             'unchanged_row_owners': owners,
                             'cuts_for_both_one_descendant_per_patch_assignments': assignments})
    for side, source in ((0, i), (1, j)):
        assert {k: v for (s, k), v in internal.items() if s == side} == {
            k: v for k, v in enumerate(expected_H[source]) if v}
    # The only optional cross-patch match is the child-child seam at atom 2.
    slot = lambda patch, atom: next(p for row in patch for p, a in enumerate(row) if a == atom)
    match = int(slot(patches[i], 2) == slot(patches[j], 1))
    assert Counter((c['removed_interface_atom'], c['kind']) for c in contacts) == Counter({
        (0, 'neutral'): 1, (1, 'neutral'): 1,
        **({(2, 'child_child'): 1} if match else {})})
    return contacts, sum(internal.values()), match


def four_state_certificate(patches, index):
    # These are complete two-state components derived in the first-contact census.
    left = [index[((0, 3, 4), (3, 1, 2), (5, 4, 5))],
            index[((0, 1, 3), (3, 2, 4), (5, 4, 5))]]
    right = [index[((0, 3, 2), (3, 4, 1), (5, 5, 4))],
             index[((0, 3, 4), (4, 1, 2), (5, 5, 3))]]
    states = [(left[a], right[b]) for a in (0, 1) for b in (0, 1)]
    K = sp.zeros(4)
    exit_rates = sp.zeros(4, 3)
    for row, (i, j) in enumerate(states):
        raw = join(patches[i], patches[j])
        for event in flips(raw):
            u, v = event['consumed_vertices']
            if (u < 3) != (v < 3):
                exit_rates[row, event['removed_atom']] += 1
            else:
                owners = [int(k >= 3) for k in range(6) if k not in (u, v)] + [int(u >= 3)] * 2
                a, b = split(event['target'], owners)
                K[row, states.index((index[a], index[b]))] += 1
            K[row, row] -= 1
    probabilities = (-K).inv() * exit_rates
    means = (-K).inv() * sp.ones(4, 1)
    assert list(probabilities[:, 2]) == [sp.Rational(1, 4), sp.Rational(1, 8), sp.Rational(1, 8), sp.Rational(1, 4)]
    # General rates for internal toggles, baseline contacts, and optional contact.
    c, kappa, beta = sp.symbols('c kappa beta', positive=True)
    reduced = sp.Matrix([[-c-kappa, c], [c, -c-kappa-beta]])
    general_h = (-reduced).inv() * sp.Matrix([0, beta])
    general_m = (-reduced).inv() * sp.ones(2, 1)
    # A product identity must have no mixed discrete difference. The contact
    # availability table violates it before any stochastic clock is chosen.
    gate = [int(exit_rates[i, 2]) for i in range(4)]
    assert gate == [1, 0, 0, 1] and gate[0]-gate[1]-gate[2]+gate[3] == 2
    return {'states': states, 'left_component': left, 'right_component': right,
            'raw_states': [join(patches[i], patches[j]) for i, j in states],
            'killed_generator': [[int(x) for x in K.row(i)] for i in range(4)],
            'exit_rate_matrix': [[int(x) for x in exit_rates.row(i)] for i in range(4)],
            'first_contact_probabilities': [[str(x) for x in probabilities.row(i)] for i in range(4)],
            'mean_first_contact_times': [str(x) for x in means],
            'matching_gate': gate, 'gate_mixed_difference': 2,
            'general_reduced_generator_unmatched_then_matched': [[str(x) for x in reduced.row(i)] for i in range(2)],
            'general_optional_contact_probability': [str(sp.factor(x)) for x in general_h],
            'general_mean_contact_time': [str(sp.factor(x)) for x in general_m],
            'survival_conditioning': {'uniform_initial_matched_fraction': '1/2',
                'conditional_matched_fraction_ode': 'm_prime = c*(1-2*m) - beta*m*(1-m)',
                'unit_rate_limiting_matched_fraction': '(5-sqrt(17))/2',
                'unit_rate_limiting_sign_correlation': '4-sqrt(17)',
                'scope': 'Correlation after conditioning on no contact, not a force or quantum entanglement.'}}


def run():
    source = json.loads(Path('data/rewrite-boundary-response.json').read_text())
    patches = [tuple(map(tuple, p['rhs'])) for p in source['patches']]
    index = {p: i for i, p in enumerate(patches)}
    H = next(b for b in source['banks'] if len(b['allowed_kinds']) == 3)['internal_event_matrix']
    contacts, internal_total, gates = [], 0, Counter()
    for i in range(49):
        for j in range(49):
            records, count, gate = pair_record(i, j, patches, index, H)
            contacts.extend(records)
            internal_total += count
            gates[gate] += 1
    # The transparent triangle expansion gives a particularly direct failure
    # of retaining a three-port cut after contact.
    triangle = index[((0, 3, 4), (3, 1, 5), (4, 5, 2))]
    witness = next(e for e in contacts if e['source_patch_indices'] == [triangle, triangle]
                   and e['removed_interface_atom'] == 0)
    assert [c['size'] for c in witness['cuts_for_both_one_descendant_per_patch_assignments']] == [5, 5]
    profile = Counter(tuple(sorted(c['size'] for c in e['cuts_for_both_one_descendant_per_patch_assignments'])) for e in contacts)
    four = four_state_certificate(patches, index)
    earlier = next(b for b in source['banks'] if len(b['allowed_kinds']) == 3)
    right = four['right_component']
    assert right in earlier['all_time_first_contact_equivalence_classes']
    # Preserve exact occurrence ancestry without arbitrarily assigning either
    # newly produced row exclusively to the old left or right patch.
    causal_owners = witness['unchanged_row_owners'] + [2, 2]
    ends = {}
    for v, row in enumerate(witness['target']):
        for p, atom in enumerate(row):
            ends.setdefault(atom, []).append((v, p))
    interfaces = {name: [] for name in ('left_right', 'left_mixed', 'right_mixed')}
    names = {(0, 1): 'left_right', (0, 2): 'left_mixed', (1, 2): 'right_mixed'}
    for atom, ds in ends.items():
        owners = tuple(sorted(causal_owners[v] for v, _ in ds))
        if owners[0] != owners[1]:
            interfaces[names[owners]].append(atom)
    result = {'scope': 'Two actual disjoint one-site growths from the theta seed, followed by all compatible fixed-size flips. '
                       'Exact pre-contact composition over 49 by 49 possibilities. No assigned fiber group or physical interaction law.',
              'seed': [(0, 1, 2), (1, 2, 0)], 'right_local_to_shared_interface_atoms': SEW,
              'patches': source['patches'], 'pair_count': 49**2,
              'all_two_growth_orders_agree_up_to_fresh_names': True,
              'all_internal_events_agree_with_independent_patch_generators': True,
              'raw_internal_events_checked': internal_total,
              'raw_cross_patch_events_checked': len(contacts),
              'optional_contact_gate_counts': dict(gates),
              'post_contact_cut_profiles': [{'two_assignment_cut_sizes': k, 'events': v} for k, v in sorted(profile.items())],
              'four_state_interaction': four,
              'response_equivalence_not_preserved_by_sewing': {
                  'equivalent_in_previous_single_outside_probe': right,
                  'fixed_left_partner': four['left_component'][0],
                  'joint_initial_contact_rates': [3, 2],
                  'joint_optional_contact_probabilities': ['1/4', '1/8'],
                  'scope': 'First-contact response equivalence in one reference context is not a congruence under this actual gluing.'},
              'three_to_five_port_witness': {'initial_state': join(patches[triangle], patches[triangle]), **witness},
              'causal_block_description_after_witness': {
                  'row_owners_left_right_mixed': causal_owners, 'interfaces': interfaces,
                  'scope': 'An exact ancestry-based description of this event, not an extra raw state variable or derived spatial partition.'},
              'cross_patch_events': contacts}
    Path('data/rewrite-patch-composition.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({k: result[k] for k in ('pair_count', 'raw_internal_events_checked', 'raw_cross_patch_events_checked',
                        'optional_contact_gate_counts', 'post_contact_cut_profiles',
                        'response_equivalence_not_preserved_by_sewing')}, indent=2))


if __name__ == '__main__':
    run()
