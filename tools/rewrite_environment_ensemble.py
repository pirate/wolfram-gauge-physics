#!/usr/bin/env python3
"""Prospective matched-core interventions in independently grown contexts."""
import json
from pathlib import Path

import numpy as np

from rewrite_annular_growth import mean_se
from rewrite_cycle_persistence import scan, apply, grow, termination_hazards


def intervention_pair(state,rng):
    events,cores,forward = scan(state,True)
    before = termination_hazards(events,cores,list(range(len(cores))),forward)
    fresh = max(a for row in state for a in row)+1
    candidates = []
    for event in events:
        if event[0] != 'parent_parent':
            continue
        target = list(state)
        apply(target,event,fresh)
        new_events,new_cores,new_forward = scan(target,True)
        assert set(new_cores) == set(cores)
        after = termination_hazards(new_events,new_cores,list(range(len(new_cores))),new_forward)
        for i,core in enumerate(cores):
            h0,h1 = before[i],after[new_cores.index(core)]
            if h0 == h1:
                continue
            assert not(core & set(event[1:3]))
            assert all(state[v] == target[v] for v in core)
            candidates.append({'source':list(state),'target':target,'event':event,'core':sorted(core),
                               'source_hazard':h0,'target_hazard':h1})
    if not candidates:
        return None
    chosen = candidates[int(rng.integers(len(candidates)))]
    chosen['eligible_intervention_core_pairs'] = len(candidates)
    chosen['lower_hazard_arm'] = 'source' if chosen['source_hazard'] < chosen['target_hazard'] else 'target'
    return chosen


def follow(initial,initial_core,seed):
    rng = np.random.default_rng(seed)
    state,core = list(initial),frozenset(initial_core)
    remaining = set(core)
    fresh,time,touches,turnover,replaced_at = max(a for row in state for a in row)+1,0.0,0,0.0,None
    events,cores = scan(state)
    reason = 'observation_end'
    censored = True
    count = 0
    while events:
        next_time = time+float(rng.exponential(1/len(events)))
        if next_time >= 10:
            break
        time = next_time
        event = events[int(rng.integers(len(events)))]
        consumed = set(event[1:3])
        touched = len(core & consumed)
        remaining.difference_update(consumed)
        apply(state,event,fresh)
        fresh += 1
        count += 1
        new_events,new_cores = scan(state)
        children = [c for c in new_cores if c & core]
        if len(children) != 1 or sum(bool(c & children[0]) for c in cores) != 1:
            reason = 'split' if len(children) > 1 else 'merged' if children else 'disappeared'
            censored = False
            break
        if touched:
            touches += 1
            turnover += touched/len(core)
        if not remaining and replaced_at is None:
            replaced_at = time
        core = children[0]
        events,cores = new_events,new_cores
    return {'seed':seed,'restricted_remaining_lifetime_10':10.0 if censored else time,
            'right_censored':censored,'end_reason':reason,'survived_core_touching_events':touches,
            'fractional_core_replacements':turnover,'all_initial_core_occurrences_replaced_at':replaced_at,
            'raw_events':count}


def summarize(histories):
    return {'restricted_remaining_lifetime_10':mean_se([r['restricted_remaining_lifetime_10'] for r in histories]),
            **{f'survival_at_{t}':mean_se([r['restricted_remaining_lifetime_10'] >= t for r in histories]) for t in (1,5,10)},
            'full_initial_core_replacement_while_surviving':mean_se([r['all_initial_core_occurrences_replaced_at'] is not None for r in histories]),
            'fractional_core_replacements':mean_se([r['fractional_core_replacements'] for r in histories])}


def run():
    rules = [r['rhs'] for r in json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
             if r['boundary_transparent']]
    result = {'scope':'Conditional intervention effects for starting-state-selected parent-parent changes outside an unchanged core. No selection by future survival.',
              'rates':'Every growth site and compatible flip edge has rate one during preparation; all compatible flips have rate one and growth is disabled during followup.',
              'contexts_per_size':8,'independent_continuations_per_arm':128,'horizon':10,
              'selection':'Uniform choice among parent-parent event/core pairs with nonzero immediate termination-hazard change in each independently prepared graph.',
              'ensembles':[]}
    for population in (32,128):
        contexts = []
        for j in range(8):
            preparation_seed = 109150000+100*population+j
            state,_,preparation = grow(rules,population,np.random.default_rng(preparation_seed))
            pair = intervention_pair(state,np.random.default_rng(preparation_seed+900000))
            context = {'preparation_seed':preparation_seed,'preparation_events':preparation,'intervention_pair':pair}
            if pair is None:
                contexts.append(context)
                print(json.dumps({'relationships':population,'context':j,'eligible':False}),flush=True)
                continue
            arms = {}
            for arm in ('source','target'):
                histories = [follow(pair[arm],pair['core'],109160000+10000*population+1000*j+(0 if arm == 'source' else 500)+k)
                             for k in range(128)]
                arms[arm] = {'histories':histories,'summary':summarize(histories)}
            lower = pair['lower_hazard_arm']
            higher = 'target' if lower == 'source' else 'source'
            effects = {key:arms[lower]['summary'][key]['mean']-arms[higher]['summary'][key]['mean']
                       for key in arms[lower]['summary']}
            context.update({'arms':arms,'lower_minus_higher_hazard_effects':effects})
            contexts.append(context)
            print(json.dumps({'relationships':population,'context':j,'hazards':[pair['source_hazard'],pair['target_hazard']],
                              'core_length':len(pair['core']),'effects':effects}),flush=True)
        usable = [c for c in contexts if c['intervention_pair'] is not None]
        effect_summary = {key:mean_se([c['lower_minus_higher_hazard_effects'][key] for c in usable])
                          for key in usable[0]['lower_minus_higher_hazard_effects']} if usable else {}
        result['ensembles'].append({'relationships':population,'contexts':contexts,'eligible_contexts':len(usable),
                                    'context_mean_effects':effect_summary})
        Path('data/rewrite-environment-ensemble.json').write_text(json.dumps(result,indent=2)+'\n')
        print(json.dumps({'relationships':population,'context_mean_effects':effect_summary}),flush=True)


if __name__ == '__main__':
    run()
