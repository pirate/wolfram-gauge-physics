#!/usr/bin/env python3
"""Single-edge dual intersections and persistent genus-one slope saturation.

An exact scientific calculation, with no chosen dynamics on the cycle vectors.
"""
import json
from collections import Counter
from pathlib import Path

import sympy as sp

from rewrite_boundary_reassociation import raw_rotations
from rewrite_growth_classification import substitute
from rewrite_homology_transport import growth_projection, integer_rows
from rewrite_protected_cohomology import capped_data
from rewrite_topology_changing_transport import intersection


def unoriented(vector):
    values = tuple(int(x) for x in vector)
    if not any(values):
        return None
    if next(x for x in values if x) < 0:
        values = tuple(-x for x in values)
    return values


def edge_certificate(state):
    d = capped_data(state)
    j = intersection(state)
    face_id = {dart: i for i, face in enumerate(d['faces']) for dart in face}
    flat, protected = [], []
    for atom in d['atoms']:
        tail, head = d['occurrences'][atom]
        if face_id[tail] != face_id[head]:
            continue
        covector = d['cap_representatives'][d['index'][atom], :]
        row = {'atom': atom, 'face': face_id[tail], 'covector': integer_rows(covector)[0],
               'protected': sum(1 if p == 0 else -1 for _, p in (tail, head)) != 0}
        flat.append(row)
        if row['protected']:
            protected.append(row)
    pair_counts = Counter()
    for i, a in enumerate(flat):
        da = d['occurrences'][a['atom']]
        face = d['faces'][a['face']]
        position = face.index(da[0])
        word = face[position:]+face[:position]
        inside = set(word[1:word.index(da[1])])
        for b in flat[i+1:]:
            db = d['occurrences'][b['atom']]
            chord = int(db[0] in inside)-int(db[1] in inside)
            pairing = (sp.Matrix([a['covector']])*j.inv()*sp.Matrix(b['covector']))[0]
            assert pairing == chord and abs(pairing) <= 1
            pair_counts[int(pairing)] += 1
    flat_lines = {v for r in flat if (v := unoriented(r['covector'])) is not None}
    protected_lines = {v for r in protected if (v := unoriented(r['covector'])) is not None}
    if j.rows == 2:
        assert len(flat_lines) <= 3
    return {'state': state, 'genus': j.rows//2, 'flat_edges': flat,
            'flat_line_count': len(flat_lines), 'protected_line_count': len(protected_lines),
            'protected_lines': [list(v) for v in sorted(protected_lines)],
            'dual_pairing_histogram': dict(pair_counts)}


def run():
    comparison = json.loads(Path('data/rewrite-growth-path-comparison.json').read_text())
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())
    rules = [r['rhs'] for r in catalogue['connected_rules'] if r['boundary_transparent']]
    initial = tuple(tuple(r) for r in comparison['noncommuting_unique_endpoint_witness']['endpoint'])
    sample_states = [tuple(tuple(r) for r in s) for s in comparison['states']]
    first_counts, witness, extra = Counter(), None, []
    for occurrence in range(len(initial)):
        for rule_index, rule in enumerate(rules):
            target = substitute(initial, occurrence, rule)
            cert = edge_certificate(target)
            first_counts[cert['protected_line_count']] += 1
            extra.append(target)
            if cert['protected_line_count'] == 3 and witness is None:
                collapse = growth_projection(initial, occurrence, rule)
                f = (capped_data(initial)['cap_projection']*sp.Matrix(collapse['homology_projection'])
                     * capped_data(target)['cap_section']).inv()
                witness = {'source': initial, 'occurrence': occurrence, 'rule_index': rule_index,
                           'rhs': rule, 'target_certificate': cert,
                           'forward_capped_transport': integer_rows(f),
                           'pulled_back_protected_lines': [list(v) for v in sorted({
                               unoriented(sp.Matrix([r['covector']])*f) for r in cert['flat_edges']
                               if r['protected'] and any(r['covector'])})]}
    print('Computed all 196 next growth events and a three-direction witness.', flush=True)
    locked = tuple(tuple(r) for r in witness['target_certificate']['state'])
    locked_lines = {tuple(v) for v in witness['target_certificate']['protected_lines']}
    growth_counts = Counter()
    # Enumerate the next 294 raw growth events, including actual pullbacks.
    for occurrence in range(len(locked)):
        for rule in rules:
            collapse = growth_projection(locked, occurrence, rule)
            target = collapse['target']
            cert = edge_certificate(target)
            f = (capped_data(locked)['cap_projection']*sp.Matrix(collapse['homology_projection'])
                 * capped_data(target)['cap_section']).inv()
            # At saturation even neutral individually flat edges have no fourth direction.
            transported = {v for r in cert['flat_edges']
                           if (v := unoriented(sp.Matrix([r['covector']])*f)) is not None}
            assert transported == locked_lines
            growth_counts[cert['protected_line_count']] += 1
            extra.append(target)
    print('Computed all 294 next growth events from the saturated witness.', flush=True)
    # Include constructed higher-genus states, outside the torus corollary.
    forest = json.loads(Path('data/rewrite-forest-holonomy.json').read_text())
    higher = [tuple(tuple(r) for r in item['state']) for item in forest['constructed_paired_word_family']]
    states = list(dict.fromkeys(sample_states+extra+higher))
    histogram, pairing_counts = Counter(), Counter()
    for state in states:
        cert = edge_certificate(state)
        histogram[cert['genus'], cert['flat_line_count'], cert['protected_line_count']] += 1
        pairing_counts.update(cert['dual_pairing_histogram'])
    result = {'scope': 'Exact checks of the dual-edge intersection formula; the all-size bound is proved in the note.',
              'unique_states_examined': len(states), 'state_histogram': [
                  {'genus': g, 'flat_lines': f, 'protected_lines': p, 'states': n}
                  for (g, f, p), n in sorted(histogram.items())],
              'dual_pairing_histogram': dict(pairing_counts),
              'growth_from_two_direction_state': {'raw_event_count': 196, 'protected_line_counts': dict(first_counts)},
              'three_direction_witness': witness,
              'growth_from_three_direction_witness': {'raw_event_count': 294,
                  'protected_line_counts': dict(growth_counts), 'all_flat_lines_pull_back_to_same_three': True},
              'universal_genus_one_comparison_bound': '|M[1,0]| <= 1 in the seed basis with ancestral covector (0,1)',
              'excluded_matrix_at_every_transparent_growth_depth': [[2, -3], [-3, 5]],
              'exclusion_scope': 'The displayed matrix is K squared. It cannot compare two seed histories to one endpoint under transparent growth and reassociation.'}
    Path('data/rewrite-ancestral-intersection.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: result[k] for k in ('unique_states_examined', 'dual_pairing_histogram',
                                           'growth_from_two_direction_state', 'growth_from_three_direction_witness')}, indent=2))


if __name__ == '__main__':
    run()
