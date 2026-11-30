#!/usr/bin/env python3
"""Rank of neutral cycles inside capped ribbon homology, from dual connectivity."""
import json
from collections import Counter
from pathlib import Path

import sympy as sp

from rewrite_cycle_persistence import scan, apply
from rewrite_escape_growth import normalized
from rewrite_shared_incidence import ribbon, incidence
from rewrite_protected_cohomology import capped_data
from rewrite_completed_transport import flips, transport
from rewrite_homology_transport import return_isomorphisms, identify_cycles


def neutral_capped_rank(state):
    info = ribbon(state)
    face_of = {dart: i for i, face in enumerate(info['boundary_dart_cycles']) for dart in face}
    occurrences = {}
    for v, row in enumerate(state):
        for p, atom in enumerate(row):
            occurrences.setdefault(atom, []).append((v, p))
    roots = list(range(info['boundary_cycles']))
    def root(v):
        while roots[v] != v:
            roots[v] = roots[roots[v]]
            v = roots[v]
        return v
    for a, b in occurrences.values():
        if (a[1] == 0) == (b[1] == 0):
            roots[root(face_of[3 * a[0] + a[1]])] = root(face_of[3 * b[0] + b[1]])
    dual_components = len({root(i) for i in range(len(roots))})
    _, cores = scan(state)
    connected = incidence(state)['components']
    rank = len(cores) - dual_components + connected
    assert 0 <= rank <= info['orientable_thickening_genus']
    return {'neutral_cycle_count': len(cores), 'protected_dual_components': dual_components,
            'raw_connected_components': connected, 'neutral_image_rank': rank,
            'ribbon_genus': info['orientable_thickening_genus'],
            'capped_homology_rank': 2 * info['orientable_thickening_genus']}


def matrix_rank(state):
    d = capped_data(tuple(map(tuple, state)))
    _, cores = scan(state)
    columns = []
    for core in cores:
        z = sp.zeros(len(d['atoms']), 1)
        for v in core:
            atom = state[v][0]
            z[d['index'][atom]] = 1 if d['occurrences'][atom][0] == (v, 0) else -1
        assert d['incidence'] * z == sp.zeros(len(state), 1)
        coordinates = d['basis'].gauss_jordan_solve(z)[0]
        columns.append(d['cap_projection'] * coordinates)
    return sp.Matrix.hstack(*columns).rank() if columns else 0


def restoration_witness(initial):
    start, names = normalized(initial)
    queue, seen = [(start, [])], {start}
    for state, path in queue:
        if len(path) >= 6:
            continue
        events, _ = scan(state)
        for event in events:
            raw = list(state)
            fresh = max(a for row in state for a in row) + 1
            apply(raw, event, fresh)
            target, renaming = normalized(raw)
            rank = neutral_capped_rank(target)['neutral_image_rank']
            step = {'source': state, 'event': event, 'fresh_atom': fresh, 'raw_target': raw,
                    'target_atom_renaming': renaming, 'normalized_target': target, 'neutral_image_rank': rank}
            if rank:
                return {'initial_state': initial, 'initial_atom_renaming': names,
                        'shortest_event_count': len(path) + 1, 'steps': path + [step]}
            if target not in seen:
                seen.add(target)
                queue.append((target, path + [step]))
    return {'status': 'not_found_within_six', 'states': len(seen)}


def same_class_certificate(growth_witness, restoration):
    raw = tuple(map(tuple, restoration['initial_state']))
    state = tuple(map(tuple, restoration['steps'][0]['source']))
    names = {int(a): b for a, b in restoration['initial_atom_renaming'].items()}
    z = identify_cycles(raw, state, sp.Matrix(growth_witness['transported_cycle_representative']),
                        (names, tuple(range(len(state)))))
    records = []
    for step in restoration['steps']:
        kind, i, j, slot = step['event']
        removed = state[i][slot]
        desired = tuple(map(tuple, step['raw_target']))
        e = next(e for e in flips(state) if set(e['consumed_vertices']) == {i, j} and e['removed_atom'] == removed)
        iso = next(m for m in return_isomorphisms(e['target'], desired) if all(a == b for a, b in m[0].items()))
        z = identify_cycles(e['target'], desired, transport(state, e, z), iso)
        target = tuple(map(tuple, step['normalized_target']))
        names = {int(a): b for a, b in step['target_atom_renaming'].items()}
        z = identify_cycles(desired, target, z, (names, tuple(range(len(state)))))
        state = target
        records.append({'event_kind': kind, 'target_atom_order': capped_data(state)['atoms'],
                        'transported_cycle': list(map(int, z))})
    info = capped_data(state)
    transported_class = info['cap_projection'] * info['basis'].gauss_jordan_solve(z)[0]
    classes = []
    for core in scan(state)[1]:
        nz = sp.zeros(len(info['atoms']), 1)
        for v in core:
            atom = state[v][0]
            nz[info['index'][atom]] = 1 if info['occurrences'][atom][0] == (v, 0) else -1
        nc = info['cap_projection'] * info['basis'].gauss_jordan_solve(nz)[0]
        classes.append({'core': sorted(core), 'capped_class': list(map(int, nc)),
                        'same_transported_class_up_to_orientation': nc == transported_class or nc == -transported_class})
    assert any(c['same_transported_class_up_to_orientation'] for c in classes)
    return {'scope': 'The same transported topological class returns to neutral support; not a closed raw history, electric charge, or amplitude.',
            'steps': records, 'final_transported_class': list(map(int, transported_class)), 'final_neutral_core_classes': classes}


def run():
    source = json.loads(Path('data/rewrite-typical-cores.json').read_text())
    results = []
    for ensemble in source['ensembles']:
        records = [{'preparation_seed': c['preparation_seed'], **neutral_capped_rank(c['state'])}
                   for c in ensemble['contexts']]
        result = {'relationships': ensemble['relationships'], 'records': records,
                  'rank_counts': dict(Counter(r['neutral_image_rank'] for r in records)),
                  'neutral_cycle_counts': [r['neutral_cycle_count'] for r in records]}
        results.append(result)
        print(json.dumps({k: result[k] for k in ('relationships', 'rank_counts', 'neutral_cycle_counts')}), flush=True)
    witness = json.loads(Path('data/rewrite-growing-cycle-transport.json').read_text())['topology_witness']
    examples = []
    for state in (witness['source'], witness['target'], [(0,1,2),(2,0,3),(4,4,1),(5,3,5)]):
        result = neutral_capped_rank(state)
        assert result['neutral_image_rank'] == matrix_rank(state)
        examples.append({'state': state, **result, 'exact_matrix_rank': result['neutral_image_rank']})
    # All 98 seed growths, including those where a local neutral core dies.
    from rewrite_growth_classification import substitute
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    checked = 0
    for rule in catalogue:
        if not rule['boundary_transparent']:
            continue
        for occurrence in (0, 1):
            state = substitute(tuple(map(tuple, witness['source'])), occurrence, rule['rhs'])
            assert neutral_capped_rank(state)['neutral_image_rank'] == matrix_rank(state)
            checked += 1
    restoration = restoration_witness(witness['target'])
    Path('data/rewrite-neutral-topological-support.json').write_text(json.dumps({
        'scope': 'Intrinsic image rank of neutral-cycle homology in capped ribbon homology, not an energy or a physical gauge-group assignment.',
        'ensembles': results, 'examples': examples, 'exact_seed_growth_matrix_comparisons': checked,
        'restoration_witness': restoration,
        'same_class_certificate': same_class_certificate(witness, restoration)}, indent=2) + '\n')


if __name__ == '__main__':
    run()
