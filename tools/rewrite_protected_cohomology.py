#!/usr/bin/env python3
"""Derive protected cohomology measurements and their response to growth."""
import json
import math
from collections import Counter, deque
from functools import lru_cache
from pathlib import Path

import sympy as sp
import networkx as nx

from rewrite_boundary_reassociation import raw_rotations
from rewrite_homology_transport import cycle_data, growth_projection, integer_rows, transport_cycles
from rewrite_shared_incidence import canonical


@lru_cache(None)
def capped_data(state):
    d = cycle_data(state)
    z = d['basis']
    faces, params = z.gauss_jordan_solve(d['face_matrix'])
    assert not params.rows
    reduced, pivots = faces.T.rref()
    free = [k for k in range(z.cols) if k not in pivots]
    projection = sp.zeros(len(free), z.cols)
    section = sp.zeros(z.cols, len(free))
    for row, k in enumerate(free):
        projection[row, k] = section[k, row] = 1
        for i, pivot in enumerate(pivots):
            projection[row, pivot] = -reduced[i, k]
    assert projection * faces == sp.zeros(len(free), faces.cols)
    assert projection * section == sp.eye(len(free))
    assert all(v.q == 1 for v in projection)
    d.update({'cap_projection': projection, 'cap_section': section,
              'cap_representatives': z * section})
    return d


def protected_measurements(state):
    d = capped_data(state)
    classes, nonclosed = [], []
    for atom in d['atoms']:
        darts = d['occurrences'][atom]
        imbalance = sum(1 if p == 0 else -1 for _, p in darts)
        if imbalance == 0:
            continue
        k = d['index'][atom]
        if d['face_matrix'][k, :] != sp.zeros(1, d['face_matrix'].cols):
            nonclosed.append(atom)
            continue
        covector = d['cap_representatives'][k, :]
        classes.append({'atom': atom, 'imbalance': imbalance,
                        'covector': integer_rows(covector)[0]})
    matrix = sp.Matrix([r['covector'] for r in classes]) if classes else sp.zeros(0, d['cap_projection'].rows)
    return {'classes': classes, 'span_rank': matrix.rank(),
            'quadratic_form': integer_rows(matrix.T * matrix),
            'protected_atoms_not_annihilating_boundaries': nonclosed}


def rank_from_components(state, include_active=False):
    """Rank = |M| - components(G without M) + components(G).

    M consists of protected edges with both darts on the same face.
    This computes the exact cohomology rank without a cycle basis.
    """
    occurrences = {}
    alpha = [0] * (3*len(state))
    for i, relation in enumerate(state):
        for p, atom in enumerate(relation):
            occurrences.setdefault(atom, []).append(3*i+p)
    for darts in occurrences.values():
        a, b = darts
        alpha[a], alpha[b] = b, a
    face_ids = [-1] * len(alpha)
    faces = 0
    for start in range(len(alpha)):
        if face_ids[start] != -1:
            continue
        d = start
        while face_ids[d] == -1:
            face_ids[d] = faces
            other = alpha[d]
            d = 3*(other//3)+(other%3+1)%3
        faces += 1
    selected = {a for a, ds in occurrences.items()
                if sum(1 if d%3 == 0 else -1 for d in ds) != 0
                and face_ids[ds[0]] == face_ids[ds[1]]}

    def components(removed):
        parent = list(range(len(state)))

        def root(v):
            while parent[v] != v:
                parent[v] = parent[parent[v]]
                v = parent[v]
            return v

        for atom, (a, b) in occurrences.items():
            if atom not in removed:
                parent[root(a//3)] = root(b//3)
        return len({root(v) for v in range(len(state))})

    total_components = components(set())
    remaining_components = components(selected)
    rank = len(selected)-remaining_components+total_components
    result = {'rank': rank, 'selected_edge_count': len(selected),
              'components_after_deletion': remaining_components,
              'genus': (2*total_components+len(state)//2-faces)//2}
    if include_active:
        graph = nx.Graph()
        graph.add_nodes_from(range(len(state)))
        multiplicity = Counter()
        for atom, (a, b) in occurrences.items():
            if atom not in selected:
                pair = tuple(sorted((a//3, b//3)))
                graph.add_edge(*pair)
                multiplicity[pair] += 1
        bridges = {tuple(sorted(pair)) for pair in nx.bridges(graph)}
        active = []
        for atom, (a, b) in occurrences.items():
            if sum(1 if d%3 == 0 else -1 for d in (a, b)) != 0 or face_ids[a] != face_ids[b]:
                continue
            pair = tuple(sorted((a//3, b//3)))
            if pair not in bridges or multiplicity[pair] > 1:
                active.append(atom)
        result['active_neutral_monofacial_edges'] = active
        result['instantaneous_rank_increase_rate'] = str(sp.Rational(11*len(active), 49))
    return result


def cap_rotation(state, event):
    before, after = capped_data(state), capped_data(event[-1])
    cycles, signs = transport_cycles(state, event, before['cap_representatives'])
    coordinates, params = after['basis'].gauss_jordan_solve(cycles)
    assert not params.rows
    matrix = after['cap_projection'] * coordinates
    old = protected_measurements(state)
    new = {r['atom']: sp.Matrix([r['covector']]) for r in protected_measurements(event[-1])['classes']}
    for row in old['classes']:
        a = row['atom']
        assert new[a] * matrix == signs['surviving_orientation_signs'][a] * sp.Matrix([row['covector']])
    assert matrix.T * sp.Matrix(protected_measurements(event[-1])['quadratic_form']) * matrix == sp.Matrix(old['quadratic_form'])
    return matrix


def run():
    seed = ((0, 1, 2), (1, 2, 0))
    base = capped_data(seed)
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())
    rules = [r['rhs'] for r in catalogue['connected_rules']
             if r['boundary_signature'] == [[0, 1, 2]]]
    records, histogram, forms = [], Counter(), Counter()
    local_copy_records, copy_counts = [], Counter()
    rotation_count = 0
    for occurrence in range(2):
        for rule_index, rule in enumerate(rules):
            grow = growth_projection(seed, occurrence, rule)
            target = tuple(tuple(r) for r in grow['target'])
            dest = capped_data(target)
            raw_projection = sp.Matrix(grow['homology_projection'])
            backward = base['cap_projection'] * raw_projection * dest['cap_section']
            assert abs(backward.det()) == 1
            forward = backward.inv()
            measurements = protected_measurements(target)
            assert rank_from_components(target)['rank'] == measurements['span_rank']
            in_base = [{**row, 'covector_in_seed_coordinates': integer_rows(sp.Matrix([row['covector']]) * forward)[0]}
                       for row in measurements['classes']]
            if occurrence == 0:
                def unoriented(vector):
                    values = tuple(int(v) for v in vector)
                    return min(values, tuple(-v for v in values))

                old_ports = {unoriented(base['cap_representatives'][base['index'][atom], :]): p
                             for p, atom in enumerate(seed[0])}
                copies = []
                for atom in set(dest['atoms'])-set(base['atoms']):
                    k = dest['index'][atom]
                    if any(dest['face_matrix'][k, :]):
                        continue
                    covector = dest['cap_representatives'][k, :] * forward
                    if not any(covector):
                        continue
                    port = old_ports[unoriented(covector)]
                    q = sum(1 if p == 0 else -1 for _, p in dest['occurrences'][atom])
                    copies.append({'source_port': port, 'new_imbalance': q})
                    copy_counts[port, q] += 1
                assert len(copies) <= 1
                local_copy_records.append({'transparent_rule_index': rule_index, 'copies': copies})
            histogram[measurements['span_rank']] += 1
            pulled_form = forward.T * sp.Matrix(measurements['quadratic_form']) * forward
            increment = pulled_form-sp.Matrix(protected_measurements(seed)['quadratic_form'])
            fresh_rows = [r for r in in_base if r['atom'] not in base['atoms']]
            fresh_form = sp.zeros(2)
            for row in fresh_rows:
                covector = sp.Matrix([row['covector_in_seed_coordinates']])
                fresh_form += covector.T * covector
            assert increment == fresh_form
            forms[tuple(int(v) for v in pulled_form)] += 1
            assert measurements['span_rank'] >= protected_measurements(seed)['span_rank']
            for event in raw_rotations(target):
                cap_rotation(target, event)
                rotation_count += 1
            records.append({'occurrence': occurrence, 'transparent_rule_index': rule_index,
                            'rhs': rule, 'target': target,
                            'forward_capped_transport': integer_rows(forward),
                            'protected_measurements': in_base,
                            'quadratic_form_in_seed_coordinates': integer_rows(pulled_form),
                            'quadratic_form_increment': integer_rows(increment),
                            'span_rank': measurements['span_rank']})
    result = {'scope': 'Protected nonzero-imbalance edges whose coordinate cochains annihilate all '
                       'ribbon boundary classes. Exact raw growth and reassociation calculations, '
                       'not a physical charge or energy assignment.',
              'seed': seed, 'initial_measurements': protected_measurements(seed),
              'one_growth_span_rank_counts': dict(sorted(histogram.items())),
              'one_growth_cases': len(records), 'outgoing_reassociation_cases': rotation_count,
              'one_growth_quadratic_forms': [{'matrix': [list(key[:2]), list(key[2:])], 'count': count}
                                             for key, count in sorted(forms.items())],
              'local_nonzero_monofacial_copy_counts': [
                  {'source_port': p, 'new_imbalance': q, 'rule_count': count}
                  for (p, q), count in sorted(copy_counts.items())],
              'rules_without_nonzero_copy': sum(not r['copies'] for r in local_copy_records),
              'local_copy_records': local_copy_records,
              'growth_records': records}
    neutral_birth = sp.Rational(copy_counts[0, 0]+copy_counts[1, 0], 49)
    killing = sp.Rational(copy_counts[0, 2]+copy_counts[1, -2], 49)
    assert copy_counts[1, 0] == copy_counts[2, 0]
    assert copy_counts[1, -2] == copy_counts[2, -2]
    mean = (neutral_birth+killing)/neutral_birth**2 * sp.log(1+neutral_birth/killing)-1/neutral_birth
    result['pure_growth_first_saturation'] = {
        'neutral_copy_rate_per_active_edge': str(neutral_birth),
        'protected_copy_rate_per_active_edge': str(killing),
        'initial_active_edges': 2,
        'survival_function': '(27 / (16 + 11 exp(27 t / 49)))^2',
        'mean_time_exact': str(mean), 'mean_time_numeric': float(mean),
        'claim_scope': 'Unit growth clock per relationship, uniform transparent rule choice, '
                       'no reassociation. Exact branching projection; not a fit.'}
    queue, visited = deque(), set()
    for record in records:
        state = tuple(tuple(r) for r in record['target'])
        key = canonical(state)
        if record['span_rank'] == 1 and key not in visited:
            visited.add(key)
            queue.append((state, record, []))
    inactive_witness = None
    while queue:
        state, growth_record, history = queue.popleft()
        diagnostic = rank_from_components(state, True)
        if not diagnostic['active_neutral_monofacial_edges']:
            inactive_witness = {'initial_growth': growth_record, 'reassociations': history,
                                'final_state': state, 'diagnostic': diagnostic}
            break
        for event in raw_rotations(state):
            key = canonical(event[-1])
            if key not in visited:
                visited.add(key)
                queue.append((event[-1], growth_record, history+[
                    {'outer': event[0], 'inner': event[1], 'direction': event[2], 'target': event[-1]}]))
    result['growth_inactive_witness'] = inactive_witness
    result['small_state_search_visited'] = len(visited)
    observations = Path('data/rewrite-cohomology-locking.json')
    if observations.exists():
        ensemble = next(e for e in json.loads(observations.read_text())['ensembles'] if e['gamma'] == 0)
        comparisons = []
        for time in (.5, 1, 2, 3):
            rows = ensemble['runs']
            lower = sum(r['locked'] and r['time_at_stop'] <= time for r in rows)
            unknown = sum(not r['locked'] and r['time_at_stop'] < time for r in rows)
            comparisons.append({'time': time, 'runs': len(rows), 'known_saturated': lower,
                                'censored_before_time': unknown,
                                'exact_cdf': 1-(27/(16+11*math.exp(27*time/49)))**2})
        result['pure_growth_observation_comparison'] = comparisons
        result['censored_state_susceptibilities'] = [
            {'gamma': e['gamma'], 'diagnostic': rank_from_components(e['first_censored_raw_state'], True)}
            for e in json.loads(observations.read_text())['ensembles'] if e['first_censored_raw_state'] is not None]
    Path('data/rewrite-protected-cohomology.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'span_rank_counts': result['one_growth_span_rank_counts'],
                      'outgoing_rotations': rotation_count,
                      'quadratic_forms': result['one_growth_quadratic_forms'],
                      'rank_two_example': next((r for r in records if r['span_rank'] == 2), None)}, indent=2))


if __name__ == '__main__':
    run()
