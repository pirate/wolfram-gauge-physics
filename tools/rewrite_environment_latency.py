#!/usr/bin/env python3
"""Equal immediate hazard, unchanged core neighborhood, different escape order."""
import json
from pathlib import Path

import sympy as sp

from rewrite_cycle_persistence import scan,apply
from rewrite_forest_holonomy import canonical_maps


def shortest_exits(initial,core,limit=4):
    frontier = [(list(initial),frozenset(core),[])]
    for length in range(1,limit+1):
        following,exits = [],[]
        for state,tracked,path in frontier:
            events,cores = scan(state)
            for event in events:
                fresh = max(a for row in state for a in row)+1
                target = list(state)
                apply(target,event,fresh)
                _,new_cores = scan(target)
                children = [c for c in new_cores if c & tracked]
                step = {'event':event,'fresh_atom':fresh,'target':target}
                history = path+[step]
                if len(children) != 1 or sum(bool(c & children[0]) for c in cores) != 1:
                    exits.append(history)
                else:
                    following.append((target,children[0],history))
        if exits:
            return {'minimum_event_count':length,'raw_shortest_history_count':len(exits),'histories':exits}
        frontier = following
    raise RuntimeError('No exit within declared exploration depth')


def run():
    data = json.loads(Path('data/rewrite-core-environment.json').read_text())
    states = [tuple(map(tuple,s)) for s in data['states']]
    indices = {s:i for i,s in enumerate(states)}
    matrix = sp.Matrix(data['killed_generator'])
    ones = sp.ones(len(states),1)
    mean = (-matrix).inv()*ones
    hazard = -matrix*ones
    candidates = []
    for i,state in enumerate(states):
        events,cores = scan(state)
        core, = cores
        for event in events:
            if core & set(event[1:3]):
                continue
            target = list(state)
            apply(target,event,max(a for row in state for a in row)+1)
            j = indices[canonical_maps(tuple(target))[0]]
            if hazard[i] == hazard[j] == 0 and mean[j] > mean[i]:
                candidates.append((mean[j]-mean[i],i,j,event,target,core))
    difference,i,j,event,target,core = max(candidates,key=lambda r:r[0])
    source = states[i]
    # The selected intervention also leaves all relationships adjacent to
    # the core unchanged, not merely the core's own triple.
    atoms = {a for v in core for a in source[v]}
    neighborhood = {v for v,row in enumerate(source) if atoms & set(row)}
    assert not(neighborhood & set(event[1:3]))
    assert all(source[v] == target[v] for v in neighborhood)
    records = []
    for state,index in ((source,i),(target,j)):
        escape = shortest_exits(state,core)
        coefficients = [(matrix**k*ones)[index]/sp.factorial(k) for k in range(6)]
        n = escape['minimum_event_count']
        assert all(coefficients[k] == 0 for k in range(1,n))
        assert coefficients[n] == -sp.Rational(escape['raw_shortest_history_count'],sp.factorial(n))
        records.append({'state':state,'mean_remaining_lifetime':str(mean[index]),
                        'survival_taylor_coefficients_through_order_5':[str(v) for v in coefficients],
                        'shortest_escape':escape})
    result = {'scope':'Exact outside-neighborhood intervention with equal zero immediate hazard. Chosen by exhaustive finite algebra, not by sampled future outcomes.',
        'source_canonical_state_index':data['transient_canonical_state_indices'][i],
        'target_canonical_state_index':data['transient_canonical_state_indices'][j],
        'intervention':event,'unchanged_core_vertices':sorted(core),
        'unchanged_core_and_neighbor_vertices':sorted(neighborhood),
        'both_initial_hazards':0,'mean_lifetime_increase':str(difference),'conditions':records}
    Path('data/rewrite-environment-latency.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'intervention':event,'unchanged_neighborhood':sorted(neighborhood),
        'mean_lifetime_increase':str(difference),'conditions':[
            {'mean':r['mean_remaining_lifetime'],'minimum_exit_events':r['shortest_escape']['minimum_event_count'],
             'shortest_histories':r['shortest_escape']['raw_shortest_history_count'],
             'survival_series':r['survival_taylor_coefficients_through_order_5']} for r in records]},indent=2))


if __name__ == '__main__':
    run()
