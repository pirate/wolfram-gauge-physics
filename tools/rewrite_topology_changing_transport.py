#!/usr/bin/env python3
"""Cycle relations for the full declared growth catalogue, without padding."""
import json
from collections import Counter
from functools import lru_cache
from pathlib import Path

import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form

from rewrite_growth_classification import substitute, context_permutation
from rewrite_homology_transport import integer_rows
from rewrite_protected_cohomology import capped_data, rank_from_components


@lru_cache(None)
def intersection(state):
    d = capped_data(state)
    _, pivots = d['incidence'].rref()
    forest = [d['atoms'][i] for i in pivots]
    chords = [a for a in d['atoms'] if a not in forest]
    words = [[(i, p) for p in range(3)] for i in range(len(state))]
    for atom in forest:
        a, b = d['occurrences'][atom]
        ia = next(i for i, w in enumerate(words) if a in w)
        ib = next(i for i, w in enumerate(words) if b in w)
        assert ia != ib
        wa, wb = words[ia], words[ib]
        pa, pb = wa.index(a), wb.index(b)
        merged = wa[pa+1:]+wa[:pa]+wb[pb+1:]+wb[:pb]
        words = [w for i, w in enumerate(words) if i not in (ia, ib)]+[merged]
    form = sp.zeros(len(chords))
    for i, atom in enumerate(chords):
        a, b = d['occurrences'][atom]
        word = next(w for w in words if a in w)
        pa = word.index(a)
        word = word[pa:]+word[:pa]
        inside = set(word[1:word.index(b)])
        for j, other in enumerate(chords):
            if i != j:
                tail, head = d['occurrences'][other]
                form[i, j] = int(tail in inside)-int(head in inside)
    assert form == -form.T
    face_coordinates, _ = d['basis'].gauss_jordan_solve(d['face_matrix'])
    assert form * face_coordinates == sp.zeros(form.rows, face_coordinates.cols)
    capped = d['cap_section'].T * form * d['cap_section']
    assert capped.det() == 1
    return capped


def graph_collapse(state, occurrence, rule):
    target = substitute(state, occurrence, rule)
    old, new = capped_data(state), capped_data(target)
    remaining = [i for i in range(len(state)) if i != occurrence]
    dart_map = {(k, p): (i, p) for k, i in enumerate(remaining) for p in range(3)}
    for j, relation in enumerate(rule):
        for p, atom in enumerate(relation):
            if atom < 3:
                dart_map[len(remaining)+j, p] = occurrence, atom
    projection = sp.zeros(len(old['atoms']), len(new['atoms']))
    for atom in old['atoms']:
        mapped_tail = dart_map[new['occurrences'][atom][0]]
        sign = 1 if mapped_tail == old['occurrences'][atom][0] else -1
        projection[old['index'][atom], new['index'][atom]] = sign
    images = projection * new['basis']
    assert old['incidence'] * images == sp.zeros(len(state), images.cols)
    coordinates, params = old['basis'].gauss_jordan_solve(images)
    assert not params.rows and coordinates.rank() == old['basis'].cols
    assert new['basis'].cols == old['basis'].cols+1
    return target, coordinates


def relation_record(state, occurrence, rule):
    target, collapse = graph_collapse(state, occurrence, rule)
    old, new = capped_data(state), capped_data(target)
    old_projection = old['cap_projection'] * collapse
    relation = old_projection.col_join(new['cap_projection'])
    basis = hermite_normal_form(relation) if relation.rows else sp.zeros(0, 0)
    old_dim, new_dim = old['cap_projection'].rows, new['cap_projection'].rows
    boundary_coords, _ = new['basis'].gauss_jordan_solve(new['face_matrix'])
    old_ambiguity = old_projection * boundary_coords
    field_lift = old_projection.T
    boundary_defect = boundary_coords.T * field_lift
    assert sp.ones(1, boundary_defect.rows) * boundary_defect == sp.zeros(1, old_dim)
    fresh_flat = collapse.T.row_join(new['cap_projection'].T).rank()-collapse.rows
    smith = smith_normal_form(old_ambiguity, domain=sp.ZZ)
    torsion = [abs(int(smith[i, i])) for i in range(min(smith.shape)) if abs(smith[i, i]) > 1]
    lost = old_ambiguity.rank()
    common = old_dim-lost
    assert basis.cols == old_dim+new_dim-common
    ambient_form = sp.diag(-intersection(state), intersection(target))
    obstruction = basis.T * ambient_form * basis
    descends = lost == 0
    isomorphism = descends and old_dim == new_dim
    matrix = old_projection * new['cap_section'] if descends else None
    return {'source': state, 'occurrence': occurrence, 'rhs': rule, 'target': target,
            'outside_return': context_permutation(state, occurrence),
            'old_handle_rank': old_dim, 'new_handle_rank': new_dim,
            'old_protected_rank': rank_from_components(state)['rank'],
            'new_protected_rank': rank_from_components(target)['rank'],
            'common_quotient_rank': common, 'relation_dimension': basis.cols,
            'common_quotient_torsion_orders': torsion,
            'old_ambiguity_rank': lost, 'new_freedom_rank': new_dim-common,
            'fresh_graph_flat_directions': fresh_flat,
            'released_old_boundary_directions': new_dim-fresh_flat-common,
            'collapse_descends_to_capped_homology': descends,
            'capped_isomorphism': isomorphism,
            'relation_isotropic': obstruction == sp.zeros(basis.cols),
            'graph_homology_collapse': integer_rows(collapse),
            'relation_columns': integer_rows(basis),
            'relation_raw_generators': integer_rows(relation),
            'old_boundary_ambiguity_columns': integer_rows(old_ambiguity),
            'old_flat_field_lift_columns': integer_rows(field_lift),
            'new_boundary_circulation_response': integer_rows(boundary_defect),
            'old_intersection_form': integer_rows(intersection(state)),
            'new_intersection_form': integer_rows(intersection(target)),
            'relation_pairing_obstruction': integer_rows(obstruction),
            'descended_collapse': integer_rows(matrix) if matrix is not None else None}


def restoration_witness(first, rules):
    source = tuple(tuple(r) for r in first['source'])
    middle = tuple(tuple(r) for r in first['target'])
    initial = capped_data(source)
    c0 = sp.Matrix(first['graph_homology_collapse'])
    for occurrence in range(len(middle)):
        for index, rule in enumerate(rules):
            target, c1 = graph_collapse(middle, occurrence, rule)
            final = capped_data(target)
            if final['cap_projection'].rows != initial['cap_projection'].rows:
                continue
            faces, _ = final['basis'].gauss_jordan_solve(final['face_matrix'])
            total = initial['cap_projection'] * c0 * c1
            defect = total * faces
            if defect != sp.zeros(defect.rows, defect.cols):
                continue
            second = relation_record(middle, occurrence, rule)
            r1, r2 = sp.Matrix(first['relation_columns']), sp.Matrix(second['relation_columns'])
            h0, h1 = first['old_handle_rank'], first['new_handle_rank']
            constraints = r1[h0:, :].row_join(-r2[:h1, :])
            kernel = sp.Matrix.hstack(*constraints.nullspace())
            endpoints = sp.diag(r1[:h0, :], r2[h1:, :])
            composed = endpoints * kernel
            direct = total.col_join(final['cap_projection'])
            assert composed.row_join(direct).rank() == composed.rank()
            direct_basis = hermite_normal_form(direct)
            pair_form = sp.diag(-intersection(source), intersection(target))
            return {'first_growth': first, 'second_growth': second,
                    'second_catalogue_rule_index': index,
                    'combined_graph_collapse': integer_rows(c0*c1),
                    'combined_boundary_defect': integer_rows(defect),
                    'direct_endpoint_relation': integer_rows(direct_basis),
                    'direct_relation_dimension': direct_basis.cols,
                    'pairwise_composed_relation_dimension': composed.rank(),
                    'direct_pairing_obstruction': integer_rows(direct_basis.T * pair_form * direct_basis),
                    'restored_capped_collapse': integer_rows(total * final['cap_section'])}
    return None


def collective_protected_form(state):
    """All flat combinations of protected cochains, not only closed edges."""
    d = capped_data(state)
    rows = [d['index'][a] for a, darts in d['occurrences'].items()
            if sum(1 if p == 0 else -1 for _, p in darts) != 0]
    boundary_map = d['face_matrix'].extract(rows, range(d['face_matrix'].cols)).T
    columns = boundary_map.nullspace()
    flat_coefficients = sp.Matrix.hstack(*columns) if columns else sp.zeros(len(rows), 0)
    projector = (flat_coefficients * (flat_coefficients.T*flat_coefficients).inv() * flat_coefficients.T
                 if columns else sp.zeros(len(rows)))
    evaluations = d['cap_representatives'].extract(rows, range(d['cap_representatives'].cols))
    form = evaluations.T * projector * evaluations
    protected_cycle_coefficients = d['basis'].extract(rows, range(d['basis'].cols))
    neutral_cols = protected_cycle_coefficients.nullspace()
    neutral = sp.Matrix.hstack(*neutral_cols) if neutral_cols else sp.zeros(d['basis'].cols, 0)
    neutral_handles = d['cap_projection'] * neutral
    assert form * neutral_handles == sp.zeros(form.rows, neutral_handles.cols)
    assert form.rank()+neutral_handles.rank() == form.rows
    assert neutral_handles.T * intersection(state) * neutral_handles == sp.zeros(neutral_handles.cols)
    return {'individual_closed_edge_form_rank': rank_from_components(state)['rank'],
            'collective_form': [[str(v) for v in row] for row in form.tolist()],
            'collective_form_rank': form.rank(),
            'neutral_handle_subspace_rank': neutral_handles.rank(),
            'neutral_handle_generators': integer_rows(neutral_handles)}


def run():
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())
    rules = [r['rhs'] for r in catalogue['connected_rules']]
    planar = ((0, 1, 2), (1, 0, 2))
    torus = ((0, 1, 2), (1, 2, 0))
    grown = ((1, 2, 0), (0, 3, 2), (4, 1, 3), (4, 5, 5))
    counts, mode_counts, examples, examined, torsion_cases = Counter(), Counter(), {}, 0, 0
    metric_loss_count, metric_loss_example = 0, None
    for source in (planar, torus, grown):
        for occurrence in range(len(source)):
            for i, rule in enumerate(rules):
                row = relation_record(source, occurrence, rule)
                row['catalogue_rule_index'] = i
                signature = (row['old_handle_rank'], row['new_handle_rank'], row['common_quotient_rank'],
                             row['capped_isomorphism'], row['relation_isotropic'])
                counts[signature] += 1
                mode_counts[row['old_ambiguity_rank'], row['released_old_boundary_directions'],
                            row['fresh_graph_flat_directions']] += 1
                examples.setdefault(signature, row)
                examined += 1
                torsion_cases += bool(row['common_quotient_torsion_orders'])
                if (row['old_handle_rank'] == row['new_handle_rank'] == row['old_protected_rank'] > 0
                        and row['new_protected_rank'] < row['old_protected_rank']):
                    metric_loss_count += 1
                    if metric_loss_example is None:
                        metric_loss_example = row
    result = {'scope': 'Graph collapse for every connected growth patch, followed by the explicitly '
                       'declared boundary quotients. No symplectic or deterministic transport assumed.',
              'source_states': [planar, torus, grown], 'raw_growth_cases': examined,
              'cases_with_torsion_in_common_quotient': torsion_cases,
              'same_genus_positive_form_loss_count': metric_loss_count,
              'same_genus_positive_form_loss_example': metric_loss_example,
              'mode_conversion_counts': [{'old_flat_lost': k[0], 'old_boundary_released': k[1],
                                          'fresh_flat_directions': k[2], 'count': n}
                                         for k, n in sorted(mode_counts.items())],
              'counts': [{'old_rank': k[0], 'new_rank': k[1], 'common_rank': k[2],
                          'isomorphism': k[3], 'isotropic': k[4], 'count': count}
                         for k, count in sorted(counts.items())],
              'examples': list(examples.values())}
    first = next(row for row in result['examples'] if row['old_handle_rank'] == row['new_handle_rank'] == 2
                 and row['common_quotient_rank'] == 1)
    result['boundary_circulation_restoration'] = restoration_witness(first, rules)
    if metric_loss_example:
        result['collective_protected_form_comparison'] = {
            'source': collective_protected_form(tuple(tuple(r) for r in metric_loss_example['source'])),
            'target': collective_protected_form(tuple(tuple(r) for r in metric_loss_example['target']))}
    Path('data/rewrite-topology-changing-transport.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'raw_growth_cases': examined, 'counts': result['counts']}, indent=2))


if __name__ == '__main__':
    run()
