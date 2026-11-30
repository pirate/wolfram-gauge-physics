#!/usr/bin/env python3
"""First original reaction from stationary all-reflection connections."""
import json
import math
import random
from pathlib import Path

import numpy as np
from numba import njit

from fiber_prime_stationary import PrimeStationary
from fiber_refinement_limit import primitive,read,kind
from fiber_reaction_bursts import write_fan
from fiber_stationary_drift import local_rates
from fiber_finite_reference import conditional_rates


def pair_geometry(sampler):
    pairs = {}
    for f,faces in enumerate(sampler.args[-1]):
        key = tuple(sorted(map(int,faces[:2])))
        pairs.setdefault(key,f)
    representatives = np.array(list(pairs.values()),dtype=np.int64)
    endpoints = np.array(list(pairs),dtype=np.int64)
    boundaries = [set(sampler.args[0][f,2]) ^ set(sampler.args[0][f,1]) for f in representatives]
    assert all(len(s)==4 for s in boundaries) and len({frozenset(s) for s in boundaries}) == len(boundaries)
    edge_uses = [sum(e in b for b in boundaries) for e in range(len(sampler.oracle.edges))]
    degree = max(sum(bool(a & b) for b in boundaries)-1 for a in boundaries)
    assert max(edge_uses)==4 and degree<=12
    return representatives,endpoints,degree


@njit
def initial_features(raw,p,pe,pr,representatives,endpoints,F):
    degrees = np.zeros(F,dtype=np.int64)
    count = 0
    for index,fan in enumerate(representatives):
        a,b = read(raw,pe[fan,2],pr[fan,2],p),read(raw,pe[fan,1],pr[fan,1],p)
        if a==b:
            count += 1
            i,j = endpoints[index]
            degrees[i] += 1;degrees[j] += 1
    wedges = np.sum(degrees*(degrees-1)//2)
    forward,backward,rrr = local_rates(raw,p,pe,pr)
    assert backward==0 and rrr==len(pe) and forward==48*count-24*wedges
    return count,wedges,forward


@njit
def first_reaction(raw,p,seed,pe,pr,fe,fr,limit):
    np.random.seed(seed)
    t,attempts = 0.,0
    # Angular and identity proposals are idle before the first reaction.
    # Retain the 15-channel clock; omitting angular idles preserves physical time.
    rate = 15*len(pe)
    while True:
        t += np.random.exponential(1/rate)
        if t > limit:
            return limit,False,attempts,-1
        fan,ch = np.random.randint(len(pe)),np.random.randint(15)
        attempts += 1
        if ch==0:
            continue
        a,b,c = (read(raw,pe[fan,2],pr[fan,2],p),read(raw,pe[fan,1],pr[fan,1],p),read(raw,pe[fan,0],pr[fan,0],p))
        aa,bb,cc = primitive(a,b,c,ch,p)
        if (a,b,c)!=(aa,bb,cc):
            write_fan(raw,fan,aa,bb,cc,p,pe,pr)
            if ch>=3:
                q = np.array([kind(read(raw,fe[f],fr[f],p),p) for f in range(len(fe))])
                assert np.sum(q==0)==1 and np.sum(q==2)==1
                return t,True,attempts,fan


def experiment(side,p,trials):
    sampler = PrimeStationary(side,p)
    F = sampler.F
    representatives,endpoints,degree = pair_geometry(sampler)
    rows = []
    for trial in range(trials):
        raw,k,_ = sampler.sample(random.Random(945101001+side*10000+trial),fixed_k=0)
        count,wedges,rate = initial_features(raw,p,*sampler.args[:2],representatives,endpoints,F)
        t,event,attempts,fan = first_reaction(raw,p,945201001+trial,*sampler.args[:4],F/4)
        rows.append([count,wedges,rate,t,event,attempts,fan])
        if (trial+1)%1024==0:
            print(json.dumps({'faces':F,'trials_completed':trial+1,'planned':trials}),flush=True)
    x = np.array(rows,dtype=float)
    times = np.array([0.,.001,.003,.01,.03,.1,.3,1.,3.,10.,30.,100.])
    times = times[times<F/4]
    mean_rate = float(conditional_rates(F,p,0)[0])
    mu = 1.5*F/p
    return {'faces':F,'p':p,'trials':trials,'time_limit':F/4,'overlap_degree':degree,
            'columns':['initial_flat_pairs','initial_flat_wedges','initial_reaction_rate','waiting_or_censor_time','reaction_observed','proposals','reaction_fan'],
            'runs':rows,'initial_means':x[:,:3].mean(axis=0).tolist(),
            'initial_mean_SE':(x[:,:3].std(axis=0,ddof=1)/math.sqrt(trials)).tolist(),
            'initial_rate_variance':float(x[:,2].var(ddof=1)),
            'initial_zero_rate_fraction':float(np.mean(x[:,2]==0)),
            'poisson_flat_mean':mu,'poisson_zero_rate_reference':math.exp(-mu),
            'asymptotic_rate_variance':3456*F/p,'exact_initial_mean_rate':mean_rate,
            'rate_distribution_TV_bound':min(1.,2*min(1.,1/mu)*(2*degree+1)*1.5*F/(p*p)+3*F/(p*p)+p**(-F)),
            'restricted_mean_wait':float(x[:,3].mean()),
            'restricted_mean_wait_SE':float(x[:,3].std(ddof=1)/math.sqrt(trials)),
            'constant_rate_mean_wait':1/mean_rate,'right_censored':int(np.sum(x[:,4]==0)),
            'survival_times':times.tolist(),'survival':[(float(np.mean(x[:,3]>t))) for t in times],
            'constant_rate_survival':np.exp(-mean_rate*times).tolist(),
            'scope':'Original raw process stopped at first reaction; exact stationary conditional K=0 initial law; no source process inserted'}


if __name__ == '__main__':
    result = {'runs':[]}
    for side,p in ((4,257),(8,4099),(16,65537)):
        row = experiment(side,p,8192)
        result['runs'].append(row)
        Path('data/fiber-source-waiting.json').write_text(json.dumps(result,indent=2)+'\n')
        print(json.dumps({k:row[k] for k in ('faces','p','initial_means','initial_rate_variance','exact_initial_mean_rate','restricted_mean_wait','restricted_mean_wait_SE','constant_rate_mean_wait','right_censored')}),flush=True)
