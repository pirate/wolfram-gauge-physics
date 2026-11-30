#!/usr/bin/env python3
"""Replay one post-selected, actively turning-over long core episode."""
import json
from pathlib import Path

from rewrite_cycle_persistence import trial, scan, apply, termination_hazards
from rewrite_shared_incidence import ribbon


def run():
    rules = [r['rhs'] for r in json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
             if r['boundary_transparent']]
    result = trial(rules,128,109152809,capture_token=96)
    episode = next(r for r in result['cohort'] if r['token'] == 96)
    witness = result['witness']
    state = list(witness['birth_state'])
    tracked = frozenset(witness['birth_core_vertices'])
    activity,zero_hazard_touches = [],0
    snapshots = [{'time':witness['birth_time'],'state':list(state),'core_vertices':sorted(tracked)}]
    thresholds = [witness['birth_time']+episode['all_birth_occurrences_replaced_at'],witness['birth_time']+5,witness['birth_time']+10]
    for item in witness['events']:
        events,cores,forward = scan(state,True)
        tokens = list(range(len(cores)))
        token = cores.index(tracked)
        h = termination_hazards(events,cores,tokens,forward)[token]
        event = item['event']
        _,i,j,_ = event
        touched = len(tracked & {i,j})
        before_length = len(tracked)
        apply(state,event,item['fresh_atom'])
        _,new_cores = scan(state)
        children = [c for c in new_cores if c & tracked]
        survives = len(children) == 1 and sum(bool(c & children[0]) for c in cores) == 1
        if survives:
            tracked = children[0]
            if touched and h == 0:
                zero_hazard_touches += 1
        activity.append({'time':item['time'],'core_length_before':before_length,
                         'termination_hazard_before':h,'consumed_core_relationships':touched,
                         'survived':survives,'kind':event[0]})
        while thresholds and item['time'] >= thresholds[0]-1e-12:
            snapshots.append({'time':item['time'],'state':list(state),'core_vertices':sorted(tracked) if survives else None})
            thresholds.pop(0)
    assert not activity[-1]['survived']
    assert state == witness['end_state']
    assert ribbon(witness['birth_state'])['orientable_thickening_genus'] == ribbon(state)['orientable_thickening_genus'] == 1
    witness.update({'scope':'Post-selected illustration from the prospective ensemble, not an independent replication or typical lifetime claim.',
                    'seed':result['seed'],'episode':episode,'activity_trace':activity,'snapshots':snapshots,
                    'survived_core_touching_events_with_zero_termination_hazard':zero_hazard_touches})
    Path('data/rewrite-cycle-persistence-witness.json').write_text(json.dumps(witness,indent=2)+'\n')
    print(json.dumps({'episode':episode,'zero_hazard_core_touching_events':zero_hazard_touches,
                      'replayed_raw_events':len(activity)},indent=2))


if __name__ == '__main__':
    run()
