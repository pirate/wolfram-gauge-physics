#!/usr/bin/env python3
"""Fresh-node reassociation on shared ordered ternary relations.

Distinct pattern variables may coincide. Relations are a multiset;
matching consumes two distinct occurrences. No tree grammar is imposed.
"""
import itertools
import json
from collections import Counter
from functools import lru_cache
from pathlib import Path

import networkx as nx
import sympy as sp


@lru_cache(None)
def canonical(state):
    best = None
    for order in itertools.permutations(state):
        names = {}
        mapped = tuple(tuple(names.setdefault(v, len(names)) for v in edge) for edge in order)
        if best is None or mapped < best:
            best = mapped
    return best


def canonical_marked(state, mark):
    best = None
    for order in itertools.permutations(state):
        names = {mark: 0}
        mapped = tuple(tuple(names.setdefault(v, len(names)) for v in edge) for edge in order)
        if best is None or mapped < best:
            best = mapped
    return best


def vertex_symmetries(state):
    vertices = sorted({v for edge in state for v in edge})
    classes = {}
    for v in vertices:
        signature = tuple(sum(edge[p] == v for edge in state) for p in range(3))
        classes.setdefault(signature, []).append(v)
    blocks = list(classes.values())
    automorphisms = []
    for images in itertools.product(*(itertools.permutations(block) for block in blocks)):
        mapping = {a: b for block, image in zip(blocks, images) for a, b in zip(block, image)}
        if Counter(tuple(mapping[v] for v in edge) for edge in state) == Counter(state):
            automorphisms.append(mapping)
    neutral = [v for v in vertices if sum(edge[0] == v for edge in state)
               == sum(v == edge[p] for edge in state for p in (1, 2))]
    orbits = sorted({tuple(sorted({a[v] for a in automorphisms})) for v in neutral})
    return {'vertex_automorphism_order': len(automorphisms), 'neutral_atom_ids': neutral,
            'neutral_atom_orbits': orbits, 'inequivalent_neutral_pointings': len(orbits)}


def incidence(state):
    graph = nx.MultiGraph()
    ports = Counter(v for edge in state for v in edge)
    parents = Counter(edge[0] for edge in state)
    for i, edge in enumerate(state):
        for j, v in enumerate(edge):
            graph.add_edge(('relation', i), ('atom', v), port=j)
    charge = {v: 2*parents[v]-degree for v, degree in ports.items()}
    components = nx.number_connected_components(graph)
    beta = graph.number_of_edges()-graph.number_of_nodes()+components
    budget = sum((degree-1)//2 for degree in ports.values())
    directed_budget = sum(min(parents[v], degree-parents[v])-(charge[v] == 0)
                          for v, degree in ports.items())
    return {'atoms': len(ports), 'relations': len(state), 'components': components,
            'incidence_cycle_rank': beta, 'degree_histogram': dict(Counter(ports.values())),
            'excess_incidence_budget': budget, 'directed_fission_budget': directed_budget,
            'nonzero_port_imbalance_multiset': sorted(q for q in charge.values() if q),
            'zero_imbalance_atoms': sum(q == 0 for q in charge.values()),
            'all_atom_degrees_two': all(d == 2 for d in ports.values())}


def events(state):
    fresh = 1+max(v for edge in state for v in edge)
    for i, outer in enumerate(state):
        for j, inner in enumerate(state):
            if i == j:
                continue
            for slot in (1, 2):
                if outer[slot] != inner[0]:
                    continue
                x, y = outer[0], inner[0]
                if slot == 1:
                    a, b, c = inner[1], inner[2], outer[2]
                    produced = ((x, a, fresh), (fresh, b, c))
                else:
                    a, b, c = outer[1], inner[1], inner[2]
                    produced = ((x, fresh, c), (fresh, a, b))
                target = tuple(edge for k, edge in enumerate(state) if k not in (i, j))+produced
                yield canonical(target), {'consumed_occurrences': [i, j], 'direction': slot,
                                           'old_atom': y, 'fresh_atom': fresh,
                                           'produced_relations_before_renaming': produced,
                                           'target_before_renaming': target}


def ribbon(state):
    occurrences = {}
    for i, edge in enumerate(state):
        for j, v in enumerate(edge):
            occurrences.setdefault(v, []).append(3*i+j)
    if not all(len(darts) == 2 for darts in occurrences.values()):
        return None
    sigma = {3*i+j: 3*i+(j+1)%3 for i in range(len(state)) for j in range(3)}
    alpha = {}
    for a, b in occurrences.values():
        alpha[a], alpha[b] = b, a
    face = {d: sigma[alpha[d]] for d in sigma}
    unseen, cycles = set(face), []
    while unseen:
        cursor, cycle = min(unseen), []
        while cursor in unseen:
            unseen.remove(cursor)
            cycle.append(cursor)
            cursor = face[cursor]
        cycles.append(cycle)
    c = incidence(state)['components']
    genus_twice = 2*c-len(state)+len(occurrences)-len(cycles)
    assert genus_twice >= 0 and genus_twice % 2 == 0
    return {'boundary_cycles': len(cycles), 'boundary_dart_cycles': cycles,
            'orientable_thickening_genus': genus_twice//2,
            'scope': 'Cyclic order inherited from ternary ports; surfaces are a derived diagnostic'}


def explore(seed):
    first = canonical(tuple(seed))
    states, index, transitions = [first], {first: 0}, []
    for source in states:
        for target, witness in events(source):
            if target not in index:
                index[target] = len(states)
                states.append(target)
            transitions.append({'source': index[source], 'target': index[target], **witness})
        if len(states) > 10000:
            raise RuntimeError('Exploration exceeded its declared 10000-state limit')
    measurements = [incidence(s) for s in states]
    ribbons = [ribbon(s) for s in states]
    symmetries = [vertex_symmetries(s) for s in states]
    graph = nx.DiGraph()
    graph.add_nodes_from(range(len(states)))
    graph.add_edges_from((r['source'], r['target']) for r in transitions)
    components = list(nx.strongly_connected_components(graph))
    closed = [sorted(c) for c in components if all(j in c for i in c for j in graph[i])]
    for r in transitions:
        before, after = measurements[r['source']], measurements[r['target']]
        split = after['atoms']-before['atoms']
        assert split in (0, 1)
        assert after['nonzero_port_imbalance_multiset'] == before['nonzero_port_imbalance_multiset']
        assert after['excess_incidence_budget'] == before['excess_incidence_budget']-split
        assert after['directed_fission_budget'] == before['directed_fission_budget']-split
        assert after['incidence_cycle_rank'] <= before['incidence_cycle_rank']
        if ribbons[r['source']] is not None:
            assert ribbons[r['target']] is not None
            for field in ('boundary_cycles', 'orientable_thickening_genus'):
                assert ribbons[r['source']][field] == ribbons[r['target']][field]
    # Rate one per raw match occurrence; parallel quotient transitions retain
    # their multiplicity. Self-transitions do not enter the escape generator.
    N = len(states)
    L = sp.zeros(N)
    for r in transitions:
        i, j = r['source'], r['target']
        if i != j:
            L[i, i] += 1
            L[i, j] -= 1
    recurrent = set().union(*(set(c) for c in closed))
    transient = [i for i in range(N) if i not in recurrent]
    probabilities, mean_time = [], sp.Integer(0)
    if transient:
        A = L.extract(transient, transient)
        times = A.inv()*sp.ones(len(transient), 1)
        mean_time = times[transient.index(0)] if 0 in transient else sp.Integer(0)
        for component in closed:
            b = -L.extract(transient, component)*sp.ones(len(component), 1)
            h = A.inv()*b
            probabilities.append(str(h[transient.index(0)]) if 0 in transient else str(int(0 in component)))
    else:
        probabilities = [str(int(0 in c)) for c in closed]
    closed_records = []
    for component, probability in zip(closed, probabilities):
        B = L.extract(component, component)
        null = B.T.nullspace()[0]
        stationary = null/sum(null)
        resolved = all(measurements[i]['all_atom_degrees_two'] for i in component)
        record = {'state_ids': component, 'absorption_probability': probability,
                  'cycle_ranks': sorted({measurements[i]['incidence_cycle_rank'] for i in component}),
                  'genera_when_defined': sorted({ribbons[i]['orientable_thickening_genus'] for i in component if ribbons[i] is not None}),
                  'stationary_probabilities': [str(p) for p in stationary]}
        if resolved:
            weights = [sp.Rational(1, symmetries[i]['vertex_automorphism_order']) for i in component]
            predicted = [w/sum(weights) for w in weights]
            assert predicted == list(stationary)
            # Pointed graphs are quotiented by actual automorphisms. Choosing
            # one representative per orbit does not add a persistent raw label.
            pointings = [(i, orbit[0], canonical_marked(states[i], orbit[0]))
                         for i in component for orbit in symmetries[i]['neutral_atom_orbits']]
            point_index = {key: k for k, (_, _, key) in enumerate(pointings)}
            point_events = []
            for k, (i, mark, _) in enumerate(pointings):
                for target, event in events(states[i]):
                    after_mark = event['fresh_atom'] if mark == event['old_atom'] else mark
                    key = canonical_marked(event['target_before_renaming'], after_mark)
                    point_events.append([k, point_index[key]])
            record.update({'inverse_automorphism_weights_equal_stationary': True,
                           'pointed_states': [{'base_state': i, 'representative_mark': mark} for i, mark, _ in pointings],
                           'pointed_raw_event_endpoints': point_events,
                           'pointed_fiber_sizes': [symmetries[i]['inequivalent_neutral_pointings'] for i in component]})
        closed_records.append(record)
    return {'states': [list(s) for s in states], 'state_measurements': measurements,
            'ribbon_measurements': ribbons, 'vertex_symmetries': symmetries, 'raw_events': transitions,
            'state_count': N, 'raw_event_count': len(transitions),
            'strong_components': [sorted(c) for c in components],
            'closed_components': closed_records,
            'mean_time_to_closed_component': str(mean_time),
            'complete_exploration': True}


if __name__ == '__main__':
    seeds = {'double_ternary_loop': ((0, 0, 0), (0, 0, 0)),
             'shared_cycle': ((0, 1, 4), (1, 2, 3), (5, 1, 2)),
             'shared_separating': ((0, 1, 4), (1, 2, 3), (5, 1, 6)),
             'planar_theta': ((0, 1, 2), (1, 0, 2)),
             'toroidal_theta': ((0, 1, 2), (1, 2, 0))}
    result = {'scope': 'Same fresh-node rule on general shared ordered ternary multisets; '
                       'no supplied gauge group, amplitudes, forces, or tree grammar', 'seeds': {}}
    for name, seed in seeds.items():
        row = explore(seed)
        result['seeds'][name] = row
        Path('data/rewrite-shared-incidence.json').write_text(json.dumps(result, indent=2)+'\n')
        print(json.dumps({'seed': name, **{k: row[k] for k in ('state_count', 'raw_event_count',
                                                              'closed_components', 'mean_time_to_closed_component')}}), flush=True)
