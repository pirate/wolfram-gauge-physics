#!/usr/bin/env python3
"""Exact survival response to an outside-core, allowed intervention."""
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
import sympy as sp

from rewrite_cycle_persistence import scan, apply, termination_hazards
from rewrite_forest_holonomy import canonical_maps
from rewrite_homology_transport import integer_rows


def run():
    prior = json.loads(Path('data/rewrite-completed-transport.json').read_text())['reachable_four_vertex_component']
    states = [tuple(map(tuple,s)) for s in prior['states']]
    indices = {s:i for i,s in enumerate(states)}
    transient = [i for i,s in enumerate(states) if len(scan(s)[1]) == 1]
    index_t = {i:k for k,i in enumerate(transient)}
    size = len(transient)
    killed, until_touch = sp.zeros(size),sp.zeros(size)
    touches,fractional = sp.zeros(size,1),sp.zeros(size,1)
    hazards = []
    for index in transient:
        state = states[index]
        i = index_t[index]
        events,cores,forward = scan(state,True)
        core, = cores
        hazards.append(termination_hazards(events,cores,[0],forward)[0])
        for event in events:
            target = list(state)
            apply(target,event,max(a for row in state for a in row)+1)
            j = indices[canonical_maps(tuple(target))[0]]
            touched = len(core & set(event[1:3]))
            survives = j in index_t
            if survives:
                if j != index:
                    killed[i,index_t[j]] += 1
                    killed[i,i] -= 1
                if touched:
                    touches[i] += 1
                    fractional[i] += sp.Rational(touched,len(core))
            else:
                killed[i,i] -= 1
            if survives and not touched:
                if j != index:
                    until_touch[i,index_t[j]] += 1
                    until_touch[i,i] -= 1
            else:
                until_touch[i,i] -= 1
    one = sp.ones(size,1)
    assert -killed*one == sp.Matrix(hazards)
    mean = (-killed).inv()*one
    second = 2*(-killed).inv()*mean
    touch_mean = (-killed).inv()*touches
    replacement_mean = (-killed).inv()*fractional
    first_touch = (-until_touch).inv()*touches

    # The reversible raw-state measure is weighted by inverse automorphism
    # order. It makes the killed generator symmetric for stable evaluation
    # of exp(T t), without changing any event rates.
    weights = np.array([1/len(canonical_maps(states[i])[1]) for i in transient])
    matrix = np.array(killed.tolist(),dtype=float)
    sym = np.sqrt(weights)[:,None]*matrix/np.sqrt(weights)[None,:]
    assert np.allclose(sym,sym.T,atol=1e-12)
    eigenvalues,eigenvectors = np.linalg.eigh(sym)
    assert eigenvalues[-1] < 0
    def survival(t):
        return (eigenvectors @ (np.exp(eigenvalues*t)*(eigenvectors.T @ np.sqrt(weights))))/np.sqrt(weights)

    source = states[0]
    events,cores,_ = scan(source,True)
    core, = cores
    intervention, = [e for e in events if not(core & set(e[1:3]))]
    target = list(source)
    apply(target,intervention,max(a for row in source for a in row)+1)
    assert all(source[v] == target[v] for v in core)
    assert scan(target)[1] == [core]
    treated = indices[canonical_maps(tuple(target))[0]]
    reached,queue = {index_t[0]},[index_t[0]]
    while queue:
        i = queue.pop()
        for j in range(size):
            if i != j and killed[i,j] > 0 and j not in reached:
                reached.add(j)
                queue.append(j)
    alive_indices = sorted(reached)
    assert [transient[i] for i in alive_indices] == [0,treated]
    phase_generator = killed.extract(alive_indices,alive_indices)
    assert phase_generator == sp.Matrix([[-3,1],[1,-1]])
    phase_events = []
    for index in (0,treated):
        st = states[index]
        evs,cs = scan(st)
        c, = cs
        classes = {'survived_full_core_replacement':0,'outside_core_switch':0,'terminates':0}
        for ev in evs:
            new = list(st)
            apply(new,ev,max(a for r in st for a in r)+1)
            j = indices[canonical_maps(tuple(new))[0]]
            if j not in index_t:
                classes['terminates'] += 1
            elif set(ev[1:3]) & c:
                assert set(ev[1:3]) == c and j == index
                classes['survived_full_core_replacement'] += 1
            else:
                assert j != index
                classes['outside_core_switch'] += 1
        phase_events.append(classes)
    records = []
    for label,index in (('original_environment',0),('rewritten_environment',treated)):
        i = index_t[index]
        records.append({'condition':label,'canonical_state_index':index,'instantaneous_termination_hazard':hazards[i],
            'exact_mean_lifetime':str(mean[i]),'exact_lifetime_variance':str(second[i]-mean[i]**2),
            'exact_mean_survived_core_touching_events':str(touch_mean[i]),
            'exact_mean_fractional_core_replacements':str(replacement_mean[i]),
            'probability_of_surviving_a_core_touch_before_termination':str(first_touch[i]),
            'survival_taylor_coefficients_through_order_4':[str((killed**k*one)[i]/sp.factorial(k)) for k in range(5)],
            'survival_probabilities':[{'time':t,'probability':float(survival(t)[i])} for t in (0.1,0.5,1,2,5,10)]})
    result = {'scope':'Exact matched-core counterfactual under equal-rate compatible flips; one allowed parent-parent rewrite outside the core changes its environment. No physical force or binding claim.',
        'source':source,'raw_treated_state':target,'unchanged_core_vertices':sorted(core),
        'intervention':intervention,'all_raw_event_rates':1,'growth_during_observation':False,
        'transient_canonical_state_indices':transient,'killed_generator':integer_rows(killed),
        'states':[states[i] for i in transient],'conditions':records,
        'survival_reachable_canonical_state_indices':[transient[i] for i in alive_indices],
        'exact_two_phase_killed_generator':integer_rows(phase_generator),
        'raw_event_rate_counts_by_phase':phase_events,
        'exact_survival_original':'exp(-2 t) cosh(sqrt(2) t)',
        'exact_survival_rewritten':'exp(-2 t) [cosh(sqrt(2) t) + sqrt(2) sinh(sqrt(2) t)]',
        'asymptotic_survival_decay_rate':'2-sqrt(2)',
        'exact_mean_lifetime_difference_treated_minus_original':str(mean[index_t[treated]]-mean[index_t[0]]),
        'exact_mean_lifetime_ratio':str(mean[index_t[treated]]/mean[index_t[0]])}
    Path('data/rewrite-core-environment.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:result[k] for k in ('intervention','conditions','exact_mean_lifetime_difference_treated_minus_original','exact_mean_lifetime_ratio')},indent=2))


if __name__ == '__main__':
    run()
