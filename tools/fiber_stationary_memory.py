#!/usr/bin/env python3
"""Stationary raw-link time correlations versus conditional-count projection."""
import json
import math
import random
from pathlib import Path

import numpy as np
from numba import njit
from scipy.linalg import eigh_tridiagonal

from fiber_prime_stationary import PrimeStationary
from fiber_finite_organization import equilibrium
from fiber_finite_reference import conditional_rates
from fiber_refinement_limit import kind, primitive, read
from fiber_reaction_bursts import write_fan


@njit
def observe(raw,p,pe,pr,fe,fr,adjacent,k):
    forward,backward = 0,0
    for f in range(len(pe)):
        a,b,c = (read(raw,pe[f,2],pr[f,2],p),read(raw,pe[f,1],pr[f,1],p),read(raw,pe[f,0],pr[f,0],p))
        if a>=p and b>=p and c>=p:
            forward += 12*int((a==b)!=(b==c))
        elif sorted((kind(a,p),kind(b,p),kind(c,p))) == [0,1,2]:
            backward += 4
    q = np.array([kind(read(raw,fe[f],fr[f],p),p) for f in range(len(fe))])
    cross = 0
    for a,b in adjacent:
        cross += int((q[a]==0 and q[b]==2) or (q[a]==2 and q[b]==0))
    assert np.sum(q==0) == k and np.sum(q==2) == k
    return np.array([k,forward,backward,cross,3*k*k/(len(fe)-1)],dtype=np.float64)


@njit
def evolve(raw,p,seed,pe,pr,fe,fr,supports,adjacent,k,alpha=1,duration=-1.,snapshot_count=129):
    np.random.seed(seed)
    F = len(fe)
    end = float(F) if duration < 0 else duration
    times = np.linspace(0.,end,snapshot_count)
    out = np.zeros((len(times),5))
    occupation = np.zeros(F//2)
    events = np.zeros((F//2,2),dtype=np.int64)
    dwells = []
    t,last,tick,attempts = 0.,0.,0,0
    initial = True
    rate = (15+2*alpha)*len(pe)
    while tick < len(times):
        t += np.random.exponential(1/rate)
        while tick < len(times) and times[tick] <= t:
            out[tick] = observe(raw,p,pe,pr,fe,fr,adjacent,k)
            tick += 1
        if tick == len(times):
            break
        fan,ch = np.random.randint(len(pe)),np.random.randint(15+2*alpha)
        if ch >= 15:
            ch = 15+(ch-15)//alpha
        a,b,c = (read(raw,pe[fan,2],pr[fan,2],p),read(raw,pe[fan,1],pr[fan,1],p),read(raw,pe[fan,0],pr[fan,0],p))
        aa,bb,cc = primitive(a,b,c,ch,p)
        attempts += 1
        if (a,b,c) != (aa,bb,cc):
            write_fan(raw,fan,aa,bb,cc,p,pe,pr)
            if 3 <= ch < 15:
                next_k = k+(1 if a>=p and b>=p and c>=p else -1)
                occupation[k] += t-last
                events[k,0 if next_k>k else 1] += 1
                dwells.append((k,last,t,next_k,int(initial),0))
                last,k,initial = t,next_k,False
    occupation[k] += end-last
    dwells.append((k,last,end,k,int(initial),1))
    return out,occupation,events,dwells,attempts


def experiment(side,p,trials):
    sampler = PrimeStationary(side,p)
    F = sampler.F
    incident = [[] for _ in sampler.oracle.edges]
    for f,edges in enumerate(sampler.args[2]):
        for e in edges:
            incident[e].append(f)
    adjacent = np.array(incident,dtype=np.int64)
    reference = equilibrium(F,p)
    pi = np.array(reference['population_probabilities'])
    rates = np.array([[float(v) for v in conditional_rates(F,p,k)] for k in range(F//2)])
    eigenvalues,eigenvectors = eigh_tridiagonal(rates.sum(axis=1),-np.sqrt(rates[:-1,0]*rates[1:,1]))
    weights = ((np.arange(len(pi))-reference['mean_identity_count'])*np.sqrt(pi))@eigenvectors
    lags = np.array([0,1,2,4,8,16,32,64,128])
    times = lags*F/128
    projected = np.exp(-times[:,None]*np.maximum(eigenvalues,0))@(weights*weights)
    rows = []
    for trial in range(trials):
        raw,k,draws = sampler.sample(random.Random(940101001+trial+side*10000))
        obs,occupation,events,dwells,attempts = evolve(raw,p,940201001+trial,*sampler.args,adjacent,k)
        centered = obs[:,0]-reference['mean_identity_count']
        covariance = [float(np.mean(centered[:len(centered)-lag]*centered[lag:])) for lag in lags]
        residual = obs[:,1]-obs[:,2]-(rates[:,0]-rates[:,1])[obs[:,0].astype(int)]
        rows.append({'observations':obs.tolist(),'occupation_by_k':occupation.tolist(),
                     'events_by_k_forward_backward':events.tolist(),'dwells':dwells,
                     'count_autocovariance':covariance,'mean_squared_drift_residual':float(np.mean(residual**2)),
                     'proposals':attempts,'initial_draws':draws})
        if (trial+1)%16 == 0:
            print(json.dumps({'side':side,'p':p,'completed_trials':trial+1,'planned_trials':trials}),flush=True)
    cov = np.array([r['count_autocovariance'] for r in rows])
    gap = np.array([r['mean_squared_drift_residual'] for r in rows])
    return {'side':side,'faces':F,'p':p,'alpha':1,'trials':trials,'times':np.linspace(0,F,129).tolist(),
            'columns':['k','instantaneous_forward_rate','instantaneous_backward_rate','EZ_contacts','EZ_contact_reference'],
            'dwell_columns':['k','entry_time','exit_or_censor_time','next_k','left_censored','right_censored'],
            'lag_times':times.tolist(),'projected_count_covariance':projected.tolist(),
            'observed_count_covariance':cov.mean(axis=0).tolist(),
            'covariance_trial_SE':(cov.std(axis=0,ddof=1)/math.sqrt(trials)).tolist(),
            'mean_squared_drift_residual':float(gap.mean()),'drift_residual_trial_SE':float(gap.std(ddof=1)/math.sqrt(trials)),
            'stationary_reference':reference,'conditional_rate_reference':rates.tolist(),'runs':rows,
            'scope':'Exact stationary initial connections, original finite raw dynamics; projected count chain is a comparator, not an assumed closure'}


if __name__ == '__main__':
    result = {'runs':[]}
    for side,p,trials in ((4,257,128),(8,4099,128),(16,65537,64)):
        row = experiment(side,p,trials)
        result['runs'].append(row)
        Path('data/fiber-stationary-memory.json').write_text(json.dumps(result,indent=2)+'\n')
        print(json.dumps({k:row[k] for k in ('faces','p','mean_squared_drift_residual','drift_residual_trial_SE','observed_count_covariance','projected_count_covariance','covariance_trial_SE')}),flush=True)
