#!/usr/bin/env python3
"""Parent-section activity, matching counts, and growth activation."""
import itertools
import json
import math
from collections import Counter
from pathlib import Path

from rewrite_boundary_reassociation import raw_rotations
from rewrite_growth_classification import substitute
from rewrite_port_growth_sectors import port_potential


def activity(state):
    occurrences = {}
    for v, row in enumerate(state):
        for p, atom in enumerate(row):
            occurrences.setdefault(atom, []).append((v, p))
    dimers, parent_loops, active = 0, 0, 0
    for ds in occurrences.values():
        assert len(ds) == 2
        parents = sum(p == 0 for _, p in ds)
        if parents == 2:
            assert ds[0][0] != ds[1][0]
            dimers += 1
        elif parents == 1:
            if ds[0][0] == ds[1][0]:
                parent_loops += 1
            else:
                active += 1
    assert active == len(state)-2*dimers-parent_loops
    assert active == len(list(raw_rotations(state)))
    return {'eligible_reassociations': active, 'mutual_parent_edges': dimers, 'parent_child_self_loops': parent_loops}


def matching_counts(state):
    occurrences = {}
    for v, row in enumerate(state):
        for atom in row:
            occurrences.setdefault(atom, []).append(v)
    edges = list(occurrences.values())
    assert all(v != w for v, w in edges)
    counts = Counter()
    for choices in itertools.product((0, 1), repeat=len(edges)):
        vertices = [v for e, chosen in zip(edges, choices) if chosen for v in e]
        if len(set(vertices)) == len(vertices):
            counts[len(vertices)//2] += 1
    return counts


def parent_fiber(state, loopless=True):
    counts, frozen, constant_flatness = Counter(), [], port_potential(state) is not None
    for rotations in itertools.product(range(3), repeat=len(state)):
        candidate = tuple(row[k:]+row[:k] for row, k in zip(state, rotations))
        data = activity(candidate)
        assert (port_potential(candidate) is not None) == constant_flatness
        counts[data['eligible_reassociations']] += 1
        if data['eligible_reassociations'] == 0:
            frozen.append({'cyclic_parent_choices': rotations, **data})
    result = {'reference_state': state, 'parent_assignments': 3**len(state),
              'reference_connection_flat': constant_flatness,
              'all_assignments_preserve_connection_flatness': True,
              'activity_histogram': dict(counts), 'inactive_assignments': frozen}
    if loopless:
        matchings = matching_counts(state)
        # Coefficients of sum_k m_k 3^(R-2k) (t-1)^k.
        polynomial = Counter()
        for k, m in matchings.items():
            for j in range(k+1):
                polynomial[j] += m*3**(len(state)-2*k)*math.comb(k, j)*(-1)**(k-j)
        assert all(counts[len(state)-2*j] == coefficient for j, coefficient in polynomial.items())
        assert len(frozen) == matchings[len(state)//2]
        result.update({'matching_counts_by_size': dict(matchings),
                       'mutual_parent_count_polynomial_coefficients': dict(polynomial)})
    return result


def run():
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    theta = ((0, 1, 2), (1, 2, 0))
    collective = json.loads(Path('data/rewrite-port-collective.json').read_text())
    k33 = tuple(tuple(r) for r in collective['K33_certificate']['state'])
    loop_state = ((0, 0, 2), (1, 1, 2))
    fibers = [parent_fiber(theta), parent_fiber(k33), parent_fiber(loop_state, loopless=False)]
    dormant = ((0, 1, 2), (0, 1, 2))
    counts, transparent_counts = Counter(), Counter()
    preserving_rules = []
    for index, row in enumerate(catalogue):
        target = substitute(dormant, 0, row['rhs'])
        record = activity(target)
        counts[record['eligible_reassociations']] += 1
        if row['boundary_transparent']:
            transparent_counts[record['eligible_reassociations']] += 1
        if record['eligible_reassociations'] == 0:
            assert record['mutual_parent_edges'] == len(target)//2
            preserving_rules.append(index)
    # Replay activity changes on all previous four-relationship states.
    previous = json.loads(Path('data/rewrite-growth-path-comparison.json').read_text())
    reassociation_changes, growth_changes, examples = Counter(), Counter(), {}
    for raw in previous['states']:
        state = tuple(tuple(r) for r in raw)
        old = activity(state)
        for event in raw_rotations(state):
            new = activity(event[-1])
            assert new['eligible_reassociations'] >= 1
            assert new['mutual_parent_edges'] == old['mutual_parent_edges']
            delta = new['eligible_reassociations']-old['eligible_reassociations']
            reassociation_changes[delta] += 1
            examples.setdefault(delta, {'source': state, 'outer': event[0], 'inner': event[1],
                'direction': event[2], 'target': event[-1], 'activity_before_after': [old, new]})
        drift_sum, transparent_drift_sum = 0, 0
        for v in range(len(state)):
            for row in catalogue:
                target = substitute(state, v, row['rhs'])
                new = activity(target)
                delta = new['eligible_reassociations']-old['eligible_reassociations']
                assert delta >= 0
                growth_changes[delta] += 1
                drift_sum += delta
                if row['boundary_transparent']:
                    transparent_drift_sum += delta
        assert drift_sum == 8*(24*len(state)+13*old['parent_child_self_loops'])
        assert transparent_drift_sum == 58*len(state)+31*old['parent_child_self_loops']
    result = {'scope': 'Parent-mark dynamics over a fixed cyclic-port connection. Uniform parent choices are a counting convention, not an evolved ensemble.',
              'parent_fibers': fibers, 'minimal_connection_equal_activity_different': [theta, dormant],
              'dimer_inactive_growth': {'source': dormant, 'full_catalogue_activity_counts': dict(counts),
                  'transparent_activity_counts': dict(transparent_counts), 'inactive_preserving_rule_indices': preserving_rules},
              'raw_reassociation_activity_changes': dict(reassociation_changes),
              'raw_growth_activity_changes': dict(growth_changes),
              'reassociation_change_examples': [examples[k] for k in sorted(examples)],
              'full_catalogue_activation_survival_from_dimer_inactive': '[38/(9+29 exp(2t))]^(R0/2)',
              'transparent_activation_survival_from_dimer_inactive': '[49/(10+39 exp(2t))]^(R0/2)',
              'clock_scope': 'Rate-one growth per relationship, uniform patches; any reassociation rate since no reassociation is available before activation.',
              'full_catalogue_growth_drifts': {'A': '(24 R + 13 L)/19', 'D': '9 R/38', 'L': '(5 R - 13 L)/19'},
              'transparent_growth_drifts': {'A': '(58 R + 31 L)/49', 'D': '10 R/49', 'L': '(20 R - 31 L)/49'},
              'pure_growth_asymptotic_expected_ratios': {
                  'full': {'D_over_R': '9/76', 'L_over_R': '5/51', 'A_over_R': '1289/1938'},
                  'transparent': {'D_over_R': '5/49', 'L_over_R': '20/129', 'A_over_R': '4051/6321'}},
              'activity_positive_absorbing': True}
    Path('data/rewrite-parent-section.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'fiber_histograms': [r['activity_histogram'] for r in fibers],
                      'growth_activation': result['dimer_inactive_growth'],
                      'reassociation_changes': dict(reassociation_changes), 'growth_changes': dict(growth_changes)}, indent=2))


if __name__ == '__main__':
    run()
