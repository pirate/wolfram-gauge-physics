#!/usr/bin/env python3
"""Neutral fragmentation law and a missing protected-edge flip witness."""
import json
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
from pathlib import Path

from rewrite_boundary_reassociation import raw_rotations
from rewrite_growth_classification import substitute
from rewrite_port_growth_sectors import port_potential
from rewrite_shared_incidence import ribbon
from rewrite_annular_growth import diagnose


def components(state):
    occurrences = {}
    for v, row in enumerate(state):
        for p, atom in enumerate(row):
            occurrences.setdefault(atom, []).append((v, p))
    parent = list(range(len(state)))
    def root(v):
        while parent[v] != v:
            parent[v] = parent[parent[v]]
            v = parent[v]
        return v
    neutral, dimers = [], 0
    for ends in occurrences.values():
        assert len(ends) == 2
        (v, p), (w, q) = ends
        if (p == 0)+(q == 0) == 1:
            neutral.append((v, w))
            parent[root(v)] = root(w)
        elif p == q == 0:
            dimers += 1
    labels = [root(v) for v in range(len(state))]
    sizes, edges = Counter(labels), Counter(root(v) for v, _ in neutral)
    groups = [[v for v, label in enumerate(labels) if label == r] for r in sizes]
    ranks = [edges[r]-n+1 for r, n in sizes.items()]
    assert all(k in (0, 1) for k in ranks)
    trees, annuli = ranks.count(0), ranks.count(1)
    assert trees == 2*dimers
    return {'labels': labels, 'groups': groups, 'sizes': sorted(sizes.values()),
            'trees': trees, 'annuli': annuli, 'count': len(groups), 'dimers': dimers}


def descendants(target, inherited):
    data = components(target)
    multiplicities = Counter()
    for group in data['groups']:
        origins = {inherited[v] for v in group}
        assert len(origins) == 1
        multiplicities[next(iter(origins))] += 1
    return data, multiplicities


def open_boundary(rows):
    occurrences = {}
    for v, row in enumerate(rows):
        for p, atom in enumerate(row):
            occurrences.setdefault(atom, []).append(3*v+p)
    alpha = {d: d for d in range(6)}
    a, b = occurrences[4]
    if a//3 == b//3:
        return None
    alpha[a], alpha[b] = b, a
    sigma = {3*v+p: 3*v+(p+1)%3 for v in range(2) for p in range(3)}
    boundary = {ds[0]: atom for atom, ds in occurrences.items() if atom != 4}
    seen, trace, cursor = set(), [], occurrences[0][0]
    while cursor not in seen:
        seen.add(cursor)
        if cursor in boundary:
            trace.append(boundary[cursor])
        cursor = sigma[alpha[cursor]]
    return tuple(trace) if len(seen) == 6 else None


def local_completion():
    all_outputs = {tuple(sorted((p[:3], p[3:]))) for p in set(permutations((0,1,2,3,4,4)))}
    sectors = []
    for count in range(3):
        for selected in combinations(range(4), count):
            parents = set(selected)
            outputs = []
            for rows in sorted(all_outputs):
                if any((p == 0) != (atom in parents) for row in rows for p, atom in enumerate(row) if atom < 4):
                    continue
                if open_boundary(rows) == (0,1,2,3):
                    outputs.append(rows)
            assert len(outputs) in (1, 2)
            sectors.append({'parent_boundary_atoms': selected, 'output_count': len(outputs), 'outputs': outputs})
    return sectors


def run():
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    source_rows = json.loads(Path('data/rewrite-growth-path-comparison.json').read_text())['states']
    growth_counts, rotation_count = Counter(), 0
    for raw in source_rows:
        state = tuple(map(tuple, raw))
        old = components(state)
        for event in raw_rotations(state):
            i, j = event[:2]
            assert old['labels'][i] == old['labels'][j]
            inherited = [c for v, c in enumerate(old['labels']) if v not in (i, j)]+[old['labels'][i]]*2
            new, multiplicities = descendants(event[-1], inherited)
            assert new['count'] == old['count'] and set(multiplicities.values()) == {1}
            rotation_count += 1
        for v in range(len(state)):
            inherited = old['labels'][:v]+old['labels'][v+1:]+[old['labels'][v]]*3
            for rule in catalogue:
                target = substitute(state, v, rule['rhs'])
                new, _ = descendants(target, inherited)
                dc, dd, dk = new['count']-old['count'], new['dimers']-old['dimers'], new['annuli']-old['annuli']
                assert dc >= 0 and dc == 2*dd+dk
                growth_counts[dc, dd, dk] += 1
    banks = []
    for name, rules in (('full', catalogue), ('transparent', [r for r in catalogue if r['boundary_transparent']])):
        counts = Counter(sum(n == 2 for n in Counter(row[0] for row in rule['rhs']).values()) for rule in rules)
        assert set(counts) == {0, 1}
        p = Fraction(counts[1], len(rules))
        banks.append({'bank': name, 'fresh_dimer_counts': dict(counts),
                      'fresh_dimer_probability': str(p),
                      'almost_sure_upper_bound_on_lim_sup_mean_component_size': str(1/p)})

    # Candidate rule, not added to the production growth/reassociation bank:
    # (x,a,z),(y,b,z) -> (x,w,b),(y,w,a), with w fresh.
    source = ((2,3,0),(3,2,1),(4,5,0),(5,4,1))
    target = ((2,6,5),(3,2,1),(4,6,3),(5,4,1))
    before, after = components(source), components(target)
    geometry = [ribbon(s) for s in (source, target)]
    assert before['sizes'] == [2, 2] and after['sizes'] == [4]
    assert geometry[0]['orientable_thickening_genus'] == geometry[1]['orientable_thickening_genus']
    assert geometry[0]['boundary_cycles'] == geometry[1]['boundary_cycles']
    assert port_potential(source) is None and port_potential(target) is not None
    witness = {'source': source, 'target': target,
               'consumed_occurrences': [0, 2], 'consumed_child_child_atom': 0, 'fresh_child_child_atom': 6,
               'component_sizes_before_after': [before['sizes'], after['sizes']],
               'annulus_count_before_after': [before['annuli'], after['annuli']],
               'ribbon_genus_before_after': [g['orientable_thickening_genus'] for g in geometry],
               'ribbon_boundary_cycles_before_after': [g['boundary_cycles'] for g in geometry],
               'port_connection_flat_before_after': [False, True],
               'parallel_port_potential_after': port_potential(target),
               'loop_diagnostics_before_after': [diagnose(source), diagnose(target)]}
    result = {'scope': 'Exact structural obstruction for the existing port-type-preserving rules; a separate candidate protected-edge flip removes the obstruction. No new dynamics or physical force assumed.',
              'reassociation_cases': rotation_count, 'growth_cases': sum(growth_counts.values()),
              'growth_component_changes': [{'component_increment': c, 'dimer_increment': d, 'annulus_increment': k, 'cases': n}
                                           for (c,d,k), n in sorted(growth_counts.items())],
              'growth_banks': banks, 'candidate_child_child_flip_witness': witness,
              'complete_two_vertex_disk_patch_sectors': local_completion()}
    Path('data/rewrite-component-coupling.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    run()
