#!/usr/bin/env python3
"""Equal-rate raw evolution and prospective neutral-core lifetimes."""
import json
from collections import Counter
from pathlib import Path

import numpy as np

from rewrite_annular_growth import mean_se, rotate


def scan(state, with_forward=False):
    occurrences = {}
    for v,row in enumerate(state):
        for p,atom in enumerate(row):
            occurrences.setdefault(atom,[]).append((v,p))
    forward, events = {}, []
    for a,b in occurrences.values():
        v,p = a
        w,q = b
        if (p == 0) != (q == 0):
            parent,child,slot = (v,w,q) if p == 0 else (w,v,p)
            forward[parent] = child
            if parent != child:
                events.append(('neutral',child,parent,slot))
        elif v != w and p == q:
            events.append(('parent_parent' if p == 0 else 'child_child',v,w,p))
    done, cores = set(), []
    for start in range(len(state)):
        v,path,positions = start,[],{}
        while v in forward and v not in done and v not in positions:
            positions[v] = len(path)
            path.append(v)
            v = forward[v]
        if v in positions:
            cores.append(frozenset(path[positions[v]:]))
        done.update(path)
    return (events,cores,forward) if with_forward else (events,cores)


def termination_hazards(events,cores,tokens,forward):
    owner = {v:t for core,t in zip(cores,tokens) for v in core}
    basin = {v:('core',t) for v,t in owner.items()}
    def destination(v):
        path = []
        while v not in basin and v in forward:
            path.append(v)
            v = forward[v]
        result = basin.get(v,('root',v))
        for w in path:
            basin[w] = result
        return result
    hazards = Counter()
    for kind,v,w,_ in events:
        if kind != 'child_child':
            continue
        a,b = owner.get(v),owner.get(w)
        if a is not None and (b == a or destination(w) != ('core',a)):
            hazards[a] += 1
        if b is not None and b != a and destination(v) != ('core',b):
            hazards[b] += 1
    return hazards


def apply(state,event,fresh):
    kind,i,j,slot = event
    if kind == 'neutral':
        rotate(state,(i,j,slot),fresh)
    elif kind == 'parent_parent':
        _,a,b = state[i]
        _,c,d = state[j]
        state[i],state[j] = (fresh,b,c),(fresh,d,a)
    elif slot == 2:
        x,a,_ = state[i]
        y,b,_ = state[j]
        state[i],state[j] = (x,fresh,b),(y,fresh,a)
    else:
        x,_,a = state[i]
        y,_,b = state[j]
        state[i],state[j] = (x,b,fresh),(y,a,fresh)


def grow(rules,target,rng):
    state,fresh = [(0,1,2),(1,2,0)],3
    counts = Counter()
    while len(state) < target:
        events,_ = scan(state)
        choice = int(rng.integers(len(state)+len(events)))
        if choice < len(state):
            rule = rules[int(rng.integers(len(rules)))]
            names = list(state[choice])+[fresh,fresh+1,fresh+2]
            new = [tuple(names[a] for a in row) for row in rule]
            state[choice] = new[0]
            state.extend(new[1:])
            fresh += 3
            counts['growth'] += 1
        else:
            event = events[choice-len(state)]
            apply(state,event,fresh)
            fresh += 1
            counts[event[0]] += 1
    return state,fresh,dict(counts)


def trial(rules,population,seed,capture_token=None):
    rng = np.random.default_rng(seed)
    state,fresh,preparation = grow(rules,population,rng)
    events,cores,forward = scan(state,True)
    time,next_token,event_number = 0.0,0,0
    occurrence_ids,next_occurrence = list(range(population)),population
    alive,cohort,witness = {},[],{}
    def birth(core,now,origin):
        nonlocal next_token
        token = next_token
        next_token += 1
        alive[token] = {'token':token,'birth_time':now,'origin':origin,'birth_event':event_number,
            'birth_core_length':len(core),'touching_events':0,'fractional_replacements_first10':0.0,
            'termination_hazard_exposure_first10':0.0,'zero_termination_hazard_time_first10':0.0,
            'remaining_birth_occurrences':{occurrence_ids[v] for v in core},
            'all_birth_occurrences_replaced_at':None}
        if token == capture_token:
            witness.update({'birth_state':list(state),'birth_core_vertices':sorted(core),
                            'birth_occurrence_ids':list(occurrence_ids),'birth_time':now,'events':[],
                            'hazard_intervals':[]})
        return token
    tokens = [birth(core,0.0,'initial') for core in cores]
    initial_count = len(cores)
    event_counts,ending_counts = Counter(),Counter()
    def finish(token,now,reason,censored=False):
        record = alive.pop(token)
        if token == capture_token:
            witness.update({'end_state':list(state),'end_time':now,'end_reason':reason,'right_censored':censored})
        if 5 <= record['birth_time'] < 10 and record['origin'] != 'initial':
            record['unreplaced_birth_occurrences'] = len(record.pop('remaining_birth_occurrences'))
            record.update({'observed_age':now-record['birth_time'],'end_reason':reason,
                           'right_censored':censored,'end_event':event_number})
            cohort.append(record)
    while events and time < 20:
        next_time = time+float(rng.exponential(1/len(events)))
        hazards = termination_hazards(events,cores,tokens,forward)
        for token,record in alive.items():
            width = max(0.0,min(next_time,20,record['birth_time']+10)-time)
            record['termination_hazard_exposure_first10'] += hazards[token]*width
            if hazards[token] == 0:
                record['zero_termination_hazard_time_first10'] += width
        if capture_token in alive:
            witness['hazard_intervals'].append([time,min(next_time,20),hazards[capture_token]])
        if next_time > 20:
            break
        time = next_time
        event = events[int(rng.integers(len(events)))]
        if capture_token in alive:
            witness['events'].append({'time':time,'event':event,'fresh_atom':fresh})
        kind,i,j,_ = event
        event_number += 1
        event_counts[kind] += 1
        owner = {v:token for core,token in zip(cores,tokens) for v in core}
        old_sizes = {token:len(core) for core,token in zip(cores,tokens)}
        touched = Counter(owner[v] for v in (i,j) if v in owner)
        consumed = {occurrence_ids[i],occurrence_ids[j]}
        for record in alive.values():
            record['remaining_birth_occurrences'].difference_update(consumed)
        apply(state,event,fresh)
        fresh += 1
        occurrence_ids[i],occurrence_ids[j] = next_occurrence,next_occurrence+1
        next_occurrence += 2
        new_events,new_cores,new_forward = scan(state,True)
        ancestors = [{owner[v] for v in core if v in owner} for core in new_cores]
        descendants = {token:[] for token in tokens}
        for k,origins in enumerate(ancestors):
            for token in origins:
                descendants[token].append(k)
        retained = {token:ks[0] for token,ks in descendants.items()
                    if len(ks) == 1 and len(ancestors[ks[0]]) == 1}
        if kind != 'child_child':
            assert len(retained) == len(tokens) == len(new_cores)
        new_tokens = [None]*len(new_cores)
        for token,k in retained.items():
            record = alive[token]
            if token in touched:
                record['touching_events'] += 1
                if time-record['birth_time'] <= 10:
                    record['fractional_replacements_first10'] += touched[token]/old_sizes[token]
            if not record['remaining_birth_occurrences'] and record['all_birth_occurrences_replaced_at'] is None:
                record['all_birth_occurrences_replaced_at'] = time-record['birth_time']
            new_tokens[k] = token
        for token in tokens:
            if token not in retained:
                targets = descendants[token]
                reason = 'split' if len(targets) > 1 else 'merged' if targets else 'disappeared'
                ending_counts[reason] += 1
                finish(token,time,reason)
        for k,token in enumerate(new_tokens):
            if token is None:
                origin = 'split' if len(ancestors[k]) == 1 else 'merged' if ancestors[k] else 'created'
                new_tokens[k] = birth(new_cores[k],time,origin)
        events,cores,tokens,forward = new_events,new_cores,new_tokens,new_forward
    if not events:
        for record in alive.values():
            record['zero_termination_hazard_time_first10'] += max(0.0,min(20,record['birth_time']+10)-time)
    for token in tokens:
        finish(token,20.0,'observation_end',True)
    ages = [r['observed_age'] for r in cohort]
    assert all(not r['right_censored'] or r['observed_age'] >= 10 for r in cohort)
    summary = {'cohort_size':len(cohort),'initial_core_count':initial_count,'final_core_count':len(cores),
               'right_censored':sum(r['right_censored'] for r in cohort)}
    if cohort:
        summary.update({'restricted_mean_lifetime_10':float(np.mean([min(a,10) for a in ages])),
            'survival_at_1':float(np.mean([a >= 1 for a in ages])),
            'survival_at_5':float(np.mean([a >= 5 for a in ages])),
            'survival_at_10':float(np.mean([a >= 10 for a in ages])),
            'fractional_replacements_first10':float(np.mean([r['fractional_replacements_first10'] for r in cohort])),
            'termination_hazard_exposure_first10':float(np.mean([r['termination_hazard_exposure_first10'] for r in cohort])),
            'zero_termination_hazard_time_first10':float(np.mean([r['zero_termination_hazard_time_first10'] for r in cohort])),
            'fully_replaced_within10_and_survived':float(np.mean([r['all_birth_occurrences_replaced_at'] is not None
                and r['all_birth_occurrences_replaced_at'] <= 10 for r in cohort])),
            'mean_birth_core_length':float(np.mean([r['birth_core_length'] for r in cohort]))})
    return {'seed':seed,'preparation_events':preparation,'observation_events':dict(event_counts),
            'all_episode_endings':dict(ending_counts),'cohort':cohort,'summary':summary,
            **({'witness':witness} if capture_token is not None else {})}


def run():
    rules = [r['rhs'] for r in json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
             if r['boundary_transparent']]
    result = {'scope':'Prospective core episodes after raw equal-rate growth and flips, then fixed-size observation. Prepared ensembles, not asserted stationary or physical.',
        'rates':'Growth per vertex and each compatible flip per edge all rate one during preparation; growth disabled during observation.',
        'observation_interval':[0,20],'birth_cohort_interval':[5,10],'common_followup_horizon':10,
        'episode_identity':'One-to-one overlap of core vertices across each event; mergers, splits, and disappearance end an episode. Vertex slots only identify local outputs; original occurrence consumption is tracked separately.',
        'runs_per_size':12,'ensembles':[]}
    for population in (32,128,512):
        runs = []
        for j in range(12):
            run = trial(rules,population,109140000+population*100+j)
            runs.append(run)
            print(json.dumps({'relationships':population,'run':j,'cohort':run['summary']['cohort_size']}),flush=True)
        summaries = [r['summary'] for r in runs]
        keys = list(summaries[0])
        aggregate = {key:mean_se([r[key] for r in summaries if key in r]) for key in keys}
        result['ensembles'].append({'relationships':population,'runs':runs,'run_mean_aggregates':aggregate})
        Path('data/rewrite-cycle-persistence.json').write_text(json.dumps(result,indent=2)+'\n')
        print(json.dumps({'relationships':population,'aggregates':aggregate}),flush=True)


if __name__ == '__main__':
    run()
