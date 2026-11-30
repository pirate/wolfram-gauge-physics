#!/usr/bin/env python3
"""Search actual outside growth for increasing active-core escape order."""
import json
from collections import Counter
from pathlib import Path

from rewrite_cycle_persistence import scan,apply
from rewrite_environment_ensemble import follow,summarize


def normalized(state):
    names = {}
    rows = tuple(tuple(names.setdefault(a,len(names)) for a in row) for row in state)
    return rows,names


def escape(initial,initial_core,depth_limit=4,state_limit=30000):
    base,names = normalized(initial)
    start = (base,tuple(sorted(initial_core)))
    frontier,seen = {start:(1,[])},{start}
    expanded = 0
    for depth in range(1,depth_limit+1):
        following,exit_count,witness = {},0,None
        for (rows,core_tuple),(multiplicity,path) in frontier.items():
            core = frozenset(core_tuple)
            events,old_cores = scan(rows)
            expanded += 1
            if expanded > state_limit:
                return {'status':'state_budget','fully_excluded_exit_lengths':depth-1,'expanded_states':expanded}
            for event in events:
                raw = list(rows)
                fresh = max(a for row in rows for a in row)+1
                apply(raw,event,fresh)
                target,rename = normalized(raw)
                _,cores = scan(target)
                children = [c for c in cores if c & core]
                step = {'event':event,'fresh_atom':fresh,'raw_target':raw,'target_renaming':rename}
                if len(children) != 1 or sum(bool(c & children[0]) for c in old_cores) != 1:
                    exit_count += multiplicity
                    if witness is None:
                        witness = path+[step]
                    continue
                key = target,tuple(sorted(children[0]))
                if key in seen:
                    continue
                if key in following:
                    count,example = following[key]
                    following[key] = count+multiplicity,example
                else:
                    following[key] = multiplicity,path+[step]
        if exit_count:
            return {'status':'exact','minimum_event_count':depth,'shortest_raw_history_count':exit_count,
                    'expanded_states':expanded,'initial_renaming':names,'one_shortest_history':witness}
        if not following:
            return {'status':'closed_surviving_component','expanded_states':expanded}
        seen.update(following)
        frontier = following
    return {'status':'depth_bound','fully_excluded_exit_lengths':depth_limit,'expanded_states':expanded}


def growth(state,occurrence,rule):
    result = list(state)
    fresh = max(a for row in state for a in row)+1
    names = list(state[occurrence])+[fresh,fresh+1,fresh+2]
    new = [tuple(names[a] for a in row) for row in rule]
    result[occurrence] = new[0]
    result.extend(new[1:])
    return result


def run():
    source = json.loads(Path('data/rewrite-core-environment.json').read_text())
    state = list(map(tuple,source['raw_treated_state']))
    core = frozenset(source['unchanged_core_vertices'])
    rules = [(i,r['rhs']) for i,r in enumerate(json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules'])
             if r['boundary_transparent']]
    family = [{'state':state,'core_vertices':sorted(core),'escape':escape(state,core)}]
    rounds = []
    for stage in range(4):
        candidates = []
        for v in range(len(state)):
            if v in core:
                continue
            for index,rule in rules:
                target = growth(state,v,rule)
                assert all(target[w] == state[w] for w in core)
                assert core in scan(target)[1]
                record = escape(target,core)
                candidates.append({'occurrence':v,'catalogue_index':index,'rhs':rule,'escape':record})
        usable = [r for r in candidates if r['escape']['status'] != 'state_budget']
        def score(candidate):
            e = candidate['escape']
            if e['status'] == 'closed_surviving_component':
                return float('inf'),0
            order = e.get('minimum_event_count',e.get('fully_excluded_exit_lengths',0)+1)
            return order,-e.get('shortest_raw_history_count',0)
        selected = max(usable,key=score)
        state = growth(state,selected['occurrence'],selected['rhs'])
        report = {'source_relationships':len(state)-2,'candidate_count':len(candidates),
            'escape_status_counts':dict(Counter(r['escape']['status'] for r in candidates)),
            'exact_order_counts':dict(Counter(r['escape']['minimum_event_count'] for r in candidates if r['escape']['status']=='exact')),
            'selected':selected,'candidates':candidates}
        rounds.append(report)
        family.append({'state':state,'core_vertices':sorted(core),'escape':selected['escape']})
        print(json.dumps({k:report[k] for k in ('source_relationships','candidate_count','escape_status_counts','exact_order_counts')})+"\n"+json.dumps({'selected_escape':selected['escape']}),flush=True)
    for i,member in enumerate(family):
        histories = [follow(member['state'],core,109170000+10000*i+j) for j in range(1024)]
        member.update({'continuations':histories,'summary':summarize(histories)})
        print(json.dumps({'relationships':len(member['state']),'summary':member['summary']}),flush=True)
    result = {'scope':'Prepared active-core environments reached by existing transparent outside growth. Greedy bounded escape-order search, followed by independent unit-rate flip histories. Not spontaneous assembly or a scaling theorem.',
        'selection':'Maximize certified exit order through depth four; break ties by fewer shortest histories, then enumeration order. State-budget-censored candidates are not scored.',
        'rounds':rounds,'family':family,'horizon':10,'continuations_per_member':1024}
    Path('data/rewrite-escape-growth.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__ == '__main__':
    run()
