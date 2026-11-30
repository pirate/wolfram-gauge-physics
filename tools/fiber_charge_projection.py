#!/usr/bin/env python3
"""Diagnostic P_q G P_q chain. Not a replacement for raw gauge evolution.

Every projected rate is a conditional expectation in the exact stationary
connection ensemble. Comparison isolates the effect of discarded fibers.
"""
import json
import math
import random
from pathlib import Path

import numpy as np
from numba import njit

from fiber_prime_stationary import PrimeStationary
from fiber_refinement_limit import kind,read,LAYOUTS
from fiber_finite_organization import equilibrium


@njit
def evolve(q,p,seed,supports):
    np.random.seed(seed)
    F = len(q)
    times = np.linspace(0.,float(F),129)
    result = np.zeros(len(times))
    k = np.sum(q==0)
    t,tick = 0.,0
    guard = 2*(p-1)/(p*p)
    while tick < len(times):
        t += np.random.exponential(1/(17*len(supports)))
        while tick < len(times) and times[tick] <= t:
            result[tick] = k
            tick += 1
        if tick == len(times):
            break
        fan,ch = np.random.randint(len(supports)),np.random.randint(17)
        i,j,l = supports[fan]
        a,b,c = q[i],q[j],q[l]
        if ch in (1,2) or (ch==0 and (a==0 or b==0)):
            q[i],q[j] = b,a
        elif 3 <= ch < 15:
            layout = LAYOUTS[(ch-3)//2]
            if a==b==c==1:
                correction = 1/(1-float(p)**(-F)) if k==0 else 1.
                if np.random.random() < guard*correction:
                    q[i],q[j],q[l] = layout
                    k += 1
            elif (a==layout[0] and b==layout[1] and c==layout[2]) or (a==layout[2] and b==layout[1] and c==layout[0]):
                q[i],q[j],q[l] = 1,1,1
                k -= 1
    assert np.sum(q==0)==k and np.sum(q==2)==k
    return result


def experiment(side,p,trials):
    sampler = PrimeStationary(side,p)
    F = sampler.F
    ref = equilibrium(F,p)
    series,covariances = [],[]
    lags = np.array([0,1,2,4,8,16,32,64,128])
    for trial in range(trials):
        # Same initial-ensemble seed as raw runs; independent evolution clocks.
        raw,k,_ = sampler.sample(random.Random(940101001+trial+side*10000))
        fe,fr = sampler.args[2:4]
        q = np.array([kind(read(raw,fe[f],fr[f],p),p) for f in range(F)],dtype=np.int64)
        x = evolve(q,p,942201001+trial,sampler.args[-1])
        centered = x-ref['mean_identity_count']
        covariances.append([float(np.mean(centered[:len(x)-lag]*centered[lag:])) for lag in lags])
        series.append(x.tolist())
    cov = np.array(covariances)
    return {'faces':F,'p':p,'trials':trials,'lag_times':(lags*F/128).tolist(),
            'observed_covariance':cov.mean(axis=0).tolist(),'covariance_trial_SE':(cov.std(axis=0,ddof=1)/math.sqrt(trials)).tolist(),
            'trial_covariances':cov.tolist(),'count_series':series,
            'scope':'Charge-field conditional projection comparator, not full fiber dynamics'}


if __name__ == '__main__':
    result = {'runs':[]}
    for side,p,trials in ((4,257,128),(8,4099,128),(16,65537,64)):
        row = experiment(side,p,trials)
        result['runs'].append(row)
        Path('data/fiber-charge-projection.json').write_text(json.dumps(result,indent=2)+'\n')
        print(json.dumps({k:row[k] for k in ('faces','p','observed_covariance','covariance_trial_SE')}),flush=True)
