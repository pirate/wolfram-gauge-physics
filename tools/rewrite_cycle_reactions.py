#!/usr/bin/env python3
"""Raw cycle merger/splitting law and an exact six-state persistence model."""
import json
from collections import Counter, deque
from pathlib import Path

import sympy as sp

from rewrite_component_coupling import components
from rewrite_completed_transport import flips
from rewrite_forest_holonomy import canonical_maps
from rewrite_homology_transport import integer_rows


def structure(state):
    data = components(state)
    parents = {row[0]:v for v,row in enumerate(state)}
    forward = {parents[atom]:v for v,row in enumerate(state) for atom in row[1:] if atom in parents}
    done, core = set(), set()
    for start in range(len(state)):
        path, indices, v = [], {}, start
        while v in forward and v not in indices and v not in done:
            indices[v] = len(path)
            path.append(v)
            v = forward[v]
        if v in indices:
            core.update(path[indices[v]:])
        done.update(path)
    data.update({'forward':forward,'core_vertices':core})
    return data


def predicted_change(data, event):
    if event['kind'] != 'child_child':
        return 0, 'neutral' if event['kind'] == 'neutral' else 'parent_parent'
    v,w = event['consumed_vertices']
    on_v, on_w = v in data['core_vertices'], w in data['core_vertices']
    same = data['labels'][v] == data['labels'][w]
    if not same and (on_v or on_w):
        return -1, 'different_components_with_core_endpoint'
    if same and on_v and on_w:
        return 1, 'same_core'
    if not on_v and not on_w:
        def reaches(a,b):
            seen = set()
            while a in data['forward'] and a not in seen:
                seen.add(a)
                a = data['forward'][a]
                if a == b:
                    return True
            return False
        if reaches(v,w) or reaches(w,v):
            return 1, 'comparable_off_core_vertices'
    return 0, 'no_cycle_count_change'


def raw_closure(initial):
    base = canonical_maps(initial)[0]
    queue, states = deque([base]), {base}
    while queue:
        state = queue.popleft()
        for event in flips(state):
            target = canonical_maps(event['target'])[0]
            if target not in states:
                states.add(target)
                queue.append(target)
    return sorted(states)


def run():
    previous = json.loads(Path('data/rewrite-completed-transport.json').read_text())
    toroidal = [tuple(map(tuple,s)) for s in previous['reachable_four_vertex_component']['states']]
    planar = raw_closure(((2,3,0),(3,2,1),(4,5,0),(5,4,1)))
    counts, witnesses = Counter(), {}
    for state in toroidal+planar:
        data = structure(state)
        for event in flips(state):
            predicted, reason = predicted_change(data,event)
            after = components(event['target'])
            delta = after['annuli']-data['annuli']
            assert delta == predicted
            assert after['dimers'] == data['dimers']
            counts[event['kind'],reason,delta] += 1
            witnesses.setdefault(reason, {'source':state,'target':event['target'],
                'kind':event['kind'],'consumed_vertices':event['consumed_vertices'],
                'core_vertices_before':sorted(data['core_vertices']),
                'component_sizes_before_after':[data['sizes'],after['sizes']],
                'annulus_counts_before_after':[data['annuli'],after['annuli']]})

    six = previous['reachable_four_vertex_child_flip_bank']
    states = [tuple(map(tuple,s)) for s in six['states']]
    gamma, eta, s = sp.symbols('gamma eta s', positive=True)
    generator = sp.zeros(6)
    for edge in six['edges_with_return_identifications']:
        i,j = edge['source'],edge['target']
        rate = gamma if edge['kind'] == 'neutral' else eta
        if i != j:
            generator[i,j] += rate
            generator[i,i] -= rate
    assert generator == generator.T
    k = sp.Matrix([components(state)['annuli'] for state in states])
    assert list(k) == [1,0,0,0,0,0]
    # The reflection-related tree shapes form an exact four-state quotient.
    groups = [(0,), (1,2), (3,), (4,5)]
    quotient = sp.zeros(4)
    for i,group in enumerate(groups):
        for j,target in enumerate(groups):
            rates = [sum(generator[v,w] for w in target) for v in group]
            assert all(rate == rates[0] for rate in rates)
            quotient[i,j] = rates[0]
    transient = quotient[1:,1:]
    transform = sp.factor(((s*sp.eye(3)-transient).inv()*quotient[1:,0])[0])
    mean = sp.factor(-sp.diff(transform,s).subs(s,0))
    variance = sp.factor(sp.diff(transform,s,2).subs(s,0)-mean**2)
    assert mean == 5/(2*eta)
    assert sp.simplify(variance-25/(4*eta**2)-5/(2*eta*gamma)) == 0
    fast_limit = sp.limit(transform,gamma,sp.oo)
    certificate = {'raw_states':states,'annulus_count_by_state':list(map(int,k)),
        'raw_state_generator':[[str(x) for x in row] for row in generator.tolist()],
        'strong_lumping_groups':groups,
        'quotient_generator':[[str(x) for x in row] for row in quotient.tolist()],
        'annulus_count_drift_by_raw_state':[str(x) for x in generator*k],
        'stationary_annulus_probability':'1/6 for gamma>0 and eta>0',
        'annulus_episode_lifetime':'Exponential(rate=2 eta)',
        'mean_internal_neutral_events_before_episode_ends':'gamma/eta',
        'excursion_laplace_transform':str(transform),'mean_excursion_time':str(mean),
        'excursion_time_variance':str(variance),'fast_neutral_limit_laplace_transform':str(fast_limit),
        'equal_rate_full_generator_eigenvalues':{str(x):int(n) for x,n in generator.subs({gamma:1,eta:1}).eigenvals().items()}}
    result = {'scope':'Exact raw cycle-count reaction law for the candidate port-compatible flips, plus a finite Markov persistence calculation. No particle or physical rate identification.',
        'toroidal_states':len(toroidal),'planar_states':len(planar),
        'event_classification':[{'kind':a,'case':b,'annulus_increment':c,'events':n} for (a,b,c),n in sorted(counts.items())],
        'witnesses':witnesses,'six_state_persistence':certificate}
    Path('data/rewrite-cycle-reactions.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'states':[len(toroidal),len(planar)],'events':sum(counts.values()),
        'classification':result['event_classification'],'persistence':certificate},indent=2))


if __name__ == '__main__':
    run()
