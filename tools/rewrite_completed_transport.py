#!/usr/bin/env python3
"""Actual cycle transport for the completed port-compatible disk flips."""
import json
from collections import Counter, deque
from functools import lru_cache
from pathlib import Path

import sympy as sp

from rewrite_component_coupling import components, local_completion
from rewrite_forest_holonomy import canonical_maps
from rewrite_growth_classification import substitute
from rewrite_homology_transport import identify_cycles, integer_rows
from rewrite_protected_cohomology import capped_data
from rewrite_topology_changing_transport import intersection


@lru_cache(None)
def patch_sectors():
    return {tuple(row['parent_boundary_atoms']): row['outputs'] for row in local_completion()}


def flips(state, *, atom=None):
    occurrences = {}
    for v, row in enumerate(state):
        for p, label in enumerate(row):
            occurrences.setdefault(label, []).append((v, p))
    fresh = max(occurrences)+1
    # Selecting a single atom lets a Poisson proposal clock use the very same
    # raw matches as full enumeration, including a null proposal when blocked.
    candidates = sorted(occurrences.items()) if atom is None else [(atom, occurrences[atom])]
    for removed, (a, b) in candidates:
        i, j = sorted((a[0], b[0]))
        if i == j:
            continue
        boundary = {(v,p) for v in (i,j) for p in range(3)}-{a,b}
        cursor, seen, ordered = min(boundary), set(), []
        while cursor not in seen:
            seen.add(cursor)
            if cursor in boundary:
                ordered.append(cursor)
            other = b if cursor == a else a if cursor == b else cursor
            cursor = other[0], (other[1]+1)%3
        assert len(ordered) == 4 and len(seen) == 6
        labels = {dart: k for k, dart in enumerate(ordered)}
        parents = tuple(k for k, (_,p) in enumerate(ordered) if p == 0)
        source_patch = tuple(sorted(tuple(labels.get((v,p),4) for p in range(3)) for v in (i,j)))
        options = patch_sectors()[parents]
        assert source_patch in options
        remaining = [v for v in range(len(state)) if v not in (i,j)]
        names = [state[v][p] for v,p in ordered]+[fresh]
        for output in options:
            if output == source_patch:
                continue
            target = tuple(state[v] for v in remaining)+tuple(tuple(names[x] for x in row) for row in output)
            dart_map = {(v,p):(r,p) for r,v in enumerate(remaining) for p in range(3)}
            for r,row in enumerate(output):
                for p,label in enumerate(row):
                    if label < 4:
                        dart_map[ordered[label]] = len(remaining)+r,p
            kind = 'parent_parent' if a[1] == b[1] == 0 else 'child_child' if a[1] and b[1] else 'neutral'
            yield {'consumed_vertices': (i,j), 'removed_atom': removed, 'fresh_atom': fresh,
                   'kind': kind, 'target': target, 'dart_map': dart_map}


def transport(state, event, cycles):
    old, new = capped_data(state), capped_data(event['target'])
    result = sp.zeros(len(new['atoms']), cycles.cols)
    for atom in old['atoms']:
        if atom == event['removed_atom']:
            continue
        mapped = event['dart_map'][old['occurrences'][atom][0]]
        sign = 1 if mapped == new['occurrences'][atom][0] else -1
        result[new['index'][atom],:] = sign*cycles[old['index'][atom],:]
    fresh = event['fresh_atom']
    head = new['occurrences'][fresh][1][0]
    result[new['index'][fresh],:] = -(new['incidence']*result)[head,:]
    assert new['incidence']*result == sp.zeros(len(state), cycles.cols)
    return result


def matrix(state, event, target, identification):
    old, new = capped_data(state), capped_data(target)
    moved = transport(state,event,old['cap_representatives'])
    returned = identify_cycles(event['target'],target,moved,identification)
    coords, params = new['basis'].gauss_jordan_solve(returned)
    assert not params.rows
    result = new['cap_projection']*coords
    assert result.T*intersection(target)*result == intersection(state)
    # A disk flip must also carry every source face boundary to a zero
    # capped class; preserving intersection alone would not prove descent.
    moved_faces = transport(state,event,old['face_matrix'])
    returned_faces = identify_cycles(event['target'],target,moved_faces,identification)
    face_coords, _ = new['basis'].gauss_jordan_solve(returned_faces)
    assert new['cap_projection']*face_coords == sp.zeros(result.rows,old['face_matrix'].cols)
    return result


def face_permutation(state, event, target, identification):
    old, new = capped_data(state), capped_data(target)
    _, rows = identification
    lookup = {dart:f for f,face in enumerate(new['faces']) for dart in face}
    result = []
    for face in old['faces']:
        images = set()
        for dart in face:
            if dart in event['dart_map']:
                v,p = event['dart_map'][dart]
                images.add(lookup[rows[v],p])
        assert len(images) == 1
        result.append(images.pop())
    assert sorted(result) == list(range(len(new['faces'])))
    return result


def explore(initial, allowed_kinds=None):
    base, initial_maps = canonical_maps(initial)
    rank = capped_data(base)['cap_projection'].rows
    frames, paths, indices = {base:sp.eye(rank)}, {base:[]}, {base:0}
    queue, edges, holonomies = deque([base]), [], {}
    while queue:
        source = queue.popleft()
        for event in flips(source):
            if allowed_kinds is not None and event['kind'] not in allowed_kinds:
                continue
            target, maps = canonical_maps(event['target'])
            for names, rows in maps:
                move = matrix(source,event,target,(names,rows))
                edge_id = len(edges)
                if target not in frames:
                    indices[target] = len(indices)
                    frames[target] = move*frames[source]
                    paths[target] = paths[source]+[edge_id]
                    queue.append(target)
                loop = frames[target].inv()*move*frames[source]
                key = tuple(loop)
                holonomies.setdefault(key, {'matrix': integer_rows(loop),
                    'forward_path': paths[source]+[edge_id], 'reverse_path': list(reversed(paths[target]))})
                edges.append({'source': indices[source], 'target': indices[target], 'kind': event['kind'],
                    'consumed_vertices': event['consumed_vertices'], 'removed_atom': event['removed_atom'],
                    'fresh_atom': event['fresh_atom'], 'raw_target': event['target'],
                    'surviving_dart_map': [[list(a),list(b)] for a,b in sorted(event['dart_map'].items())],
                    'return_atom_map': names, 'return_vertex_map': rows,
                    'capped_transport': integer_rows(move),
                    'boundary_face_permutation': face_permutation(source,event,target,(names,rows))})
    pair = None
    values = list(holonomies.values())
    for a in values:
        x = sp.Matrix(a['matrix'])
        for b in values:
            y = sp.Matrix(b['matrix'])
            if x*y != y*x:
                pair = {'first': a, 'second': b, 'commutator': integer_rows(x*y*x.inv()*y.inv())}
                break
        if pair:
            break
    elementary = []
    for desired in (sp.Matrix([[1,1],[0,1]]), sp.Matrix([[1,0],[1,1]])):
        record = holonomies.get(tuple(desired))
        if record is None:
            continue
        explicit = list(record['forward_path'])
        for edge_id in record['reverse_path']:
            edge = edges[edge_id]
            inverse = sp.Matrix(edge['capped_transport']).inv()
            candidates = [k for k,r in enumerate(edges) if r['source'] == edge['target']
                          and r['target'] == edge['source'] and sp.Matrix(r['capped_transport']) == inverse]
            assert candidates
            explicit.append(candidates[0])
        cursor, product = 0, sp.eye(rank)
        faces = list(range(len(capped_data(base)['faces'])))
        for edge_id in explicit:
            edge = edges[edge_id]
            assert edge['source'] == cursor
            cursor = edge['target']
            product = sp.Matrix(edge['capped_transport'])*product
            faces = [edge['boundary_face_permutation'][f] for f in faces]
        assert cursor == 0 and product == desired
        elementary.append({'matrix':integer_rows(desired), 'executable_edge_ids':explicit,
                           'move_kinds':[edges[k]['kind'] for k in explicit],
                           'boundary_face_permutation':faces})
    result = {'initial': initial, 'base': base, 'states': list(indices), 'state_count': len(indices),
              'initial_to_base_identifications': [{'atom_map':n,'vertex_map':r} for n,r in initial_maps],
              'allowed_move_kinds': sorted(allowed_kinds) if allowed_kinds is not None else ['neutral','parent_parent','child_child'],
              'base_automorphism_order': len(canonical_maps(base)[1]),
              'capped_rank': rank, 'intersection_form': integer_rows(intersection(base)),
              'base_atom_order': capped_data(base)['atoms'],
              'base_capped_cycle_representatives': integer_rows(capped_data(base)['cap_representatives']),
              'edges_with_return_identifications': edges,
              'edge_count_including_return_identifications': len(edges),
              'distinct_fundamental_loop_matrices': len(holonomies),
              'noncommuting_loop_pair': pair,
              'component_counts': dict(Counter(components(s)['count'] for s in indices)),
              'all_fundamental_loops': values, 'elementary_shear_histories': elementary}
    print(json.dumps({k:result[k] for k in ('state_count','edge_count_including_return_identifications','distinct_fundamental_loop_matrices','noncommuting_loop_pair')}),flush=True)
    return result


def minimal_group_certificate(component):
    edges = component['edges_with_return_identifications']
    lower = next(r for r in component['elementary_shear_histories'] if r['matrix'] == [[1,0],[1,1]])
    a = sp.Matrix([[0,-1],[1,2]])
    old_inverse = next(k for k,e in enumerate(edges) if e['source'] == e['target'] == 0
                       and e['kind'] == 'neutral' and sp.Matrix(e['capped_transport']) == a.inv())
    inverse_lower = []
    for k in reversed(lower['executable_edge_ids']):
        e = edges[k]
        inverse_lower.append(next(j for j,f in enumerate(edges) if f['source'] == e['target']
            and f['target'] == e['source'] and sp.Matrix(f['capped_transport']) == sp.Matrix(e['capped_transport']).inv()))
    path = inverse_lower+[old_inverse]+lower['executable_edge_ids']
    product, cursor, faces = sp.eye(2), 0, list(range(len(capped_data(tuple(map(tuple,component['base'])))['faces'])))
    for k in path:
        e = edges[k]
        assert e['source'] == cursor
        cursor = e['target']
        product = sp.Matrix(e['capped_transport'])*product
        faces = [e['boundary_face_permutation'][f] for f in faces]
    upper = sp.Matrix([[1,1],[0,1]])
    assert cursor == 0 and product == upper and faces == [0,1]
    lower_matrix = sp.Matrix(lower['matrix'])
    x,y,z = sp.symbols('x y z')
    q = sp.Matrix([[x,y],[y,z]])
    invariant = sp.solve(list(upper.T*q*upper-q)+list(lower_matrix.T*q*lower_matrix-q),(x,y,z))
    return {'old_loop_matrix':integer_rows(a), 'lower_shear':lower,
            'upper_shear':{'matrix':integer_rows(upper),'executable_edge_ids':path,
                           'boundary_face_permutation':faces,'formula':'L A^(-1) L^(-1)'},
            'commutator_upper_lower':integer_rows(upper*lower_matrix*upper.inv()*lower_matrix.inv()),
            'invariant_symmetric_form_solution':{str(k):str(v) for k,v in invariant.items()},
            'group_identification':'SL(2,Z): all loop maps preserve J, and the two executable unit shears generate SL(2,Z).'}


def run():
    control = ((0,1,2),(0,1,2))
    theta = ((0,1,2),(1,2,0))
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    for index, row in enumerate(catalogue):
        candidate = substitute(theta,0,row['rhs'])
        if row['boundary_transparent'] and components(candidate)['dimers'] == 1:
            reachable = candidate
            witness = {'source':theta,'occurrence':0,'rule_index':index,'rhs':row['rhs'],'target':candidate}
            break
    result = {'scope':'Exact integral capped-cycle transport for the candidate completed local disk-flip class. No gauge group or amplitude dynamics imposed.',
              'prepared_two_vertex_control': explore(control),
              'reachable_four_vertex_growth_witness': witness,
              'reachable_four_vertex_original_bank': explore(reachable, {'neutral'}),
              'reachable_four_vertex_child_flip_bank': explore(reachable, {'neutral','child_child'}),
              'reachable_four_vertex_component': explore(reachable)}
    result['minimal_child_flip_group_certificate'] = minimal_group_certificate(result['reachable_four_vertex_child_flip_bank'])
    Path('data/rewrite-completed-transport.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__ == '__main__':
    run()
