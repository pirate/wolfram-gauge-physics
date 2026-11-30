#!/usr/bin/env python3
"""Angular-rate intervention on stationary raw correlations and resolvents."""
import json
import math
import random
from pathlib import Path

import numpy as np

from fiber_prime_stationary import PrimeStationary
from fiber_stationary_memory import evolve
from fiber_finite_organization import equilibrium
from fiber_finite_reference import stationary_flux


def experiment(side,p,trials):
    sampler = PrimeStationary(side,p)
    F = sampler.F
    incident = [[] for _ in sampler.oracle.edges]
    for f,edges in enumerate(sampler.args[2]):
        for e in edges:
            incident[e].append(f)
    adjacent = np.array(incident,dtype=np.int64)
    ref = equilibrium(F,p)
    means,variance = ref['mean_identity_count'],ref['variance_identity_count']
    duration,count = F/4,1025
    dt = duration/(count-1)
    s = 32/F
    times = np.linspace(0,duration,count)
    weights = np.exp(-s*times)*dt
    weights[[0,-1]] *= .5
    indices = np.array([0,1,2,4,8,16,32,64,128,256,512,1024])
    result = {'faces':F,'p':p,'trials':trials,'alphas':[0,1,8,64],'duration':duration,
              'grid_spacing':dt,'laplace_s':s,'selected_lag_times':times[indices].tolist(),
              'stationary_mean':means,'stationary_variance':variance,
              'discounted_tail_upper_bound':variance*math.exp(-s*duration)/s,
              'trapezoid_bias_upper_bound':dt*dt*(stationary_flux(F,p)['mean_forward_rate']+s*variance)/12,
              'conditions':[],'scope':'Original finite raw dynamics, only angular rate varied; exact stationary initial ensemble'}
    for alpha in result['alphas']:
        rows = []
        for trial in range(trials):
            raw,k,_ = sampler.sample(random.Random(943101001+side*10000+trial))
            obs,occupation,events,dwells,attempts = evolve(raw,p,943201001+trial+alpha*100000,
                *sampler.args,adjacent,k,alpha,duration,count)
            centered = obs[:,0]-means
            cov = np.correlate(centered,centered,mode='full')[count-1:]/np.arange(count,0,-1)
            rows.append({'covariance':cov[indices].tolist(),'discounted_integral':float(weights@cov),
                         'mean_k':float(obs[:,0].mean()),'EZ_contacts':float(obs[:,3].mean()),
                         'EZ_reference':float(obs[:,4].mean()),'reaction_count':int(events.sum()),'proposals':attempts})
            if (trial+1)%32 == 0:
                print(json.dumps({'faces':F,'alpha':alpha,'trials_completed':trial+1}),flush=True)
        integrals = np.array([r['discounted_integral'] for r in rows])
        result['conditions'].append({'alpha':alpha,'runs':rows,'mean_discounted_integral':float(integrals.mean()),
                                     'integral_trial_SE':float(integrals.std(ddof=1)/math.sqrt(trials))})
        Path(f'data/fiber-angular-memory-F{F}.json').write_text(json.dumps(result,indent=2)+'\n')
        print(json.dumps({k:result['conditions'][-1][k] for k in ('alpha','mean_discounted_integral','integral_trial_SE')}),flush=True)
    baseline = np.array([r['discounted_integral'] for r in result['conditions'][0]['runs']])
    for condition in result['conditions']:
        difference = np.array([r['discounted_integral'] for r in condition['runs']])-baseline
        condition['difference_from_alpha_zero'] = float(difference.mean())
        condition['difference_paired_SE'] = float(difference.std(ddof=1)/math.sqrt(trials))
    Path(f'data/fiber-angular-memory-F{F}.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


if __name__ == '__main__':
    for side,p in ((4,257),(8,4099)):
        experiment(side,p,128)
