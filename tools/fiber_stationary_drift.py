#!/usr/bin/env python3
"""Disintegrate stationary count-drift variance into position and fiber parts."""
import json
import math
import random
from pathlib import Path

import numpy as np
from numba import njit

from fiber_prime_stationary import PrimeStationary
from fiber_finite_reference import conditional_rates
from fiber_refinement_limit import kind,read


@njit
def local_rates(raw,p,pe,pr):
    forward,backward,rrr = 0,0,0
    for f in range(len(pe)):
        a,b,c = (read(raw,pe[f,2],pr[f,2],p),read(raw,pe[f,1],pr[f,1],p),read(raw,pe[f,0],pr[f,0],p))
        if a>=p and b>=p and c>=p:
            rrr += 1
            forward += 12*int((a==b)!=(b==c))
        elif sorted((kind(a,p),kind(b,p),kind(c,p))) == [0,1,2]:
            backward += 4
    return forward,backward,rrr


def experiment(side,p,trials):
    sampler = PrimeStationary(side,p)
    F = sampler.F
    rows = []
    count_rates = np.array([[float(v) for v in conditional_rates(F,p,k)] for k in range(F//2)])
    for trial in range(trials):
        raw,k,_ = sampler.sample(random.Random(941101001+trial+side*10000))
        forward,backward,rrr = local_rates(raw,p,*sampler.args[:2])
        conditional_forward = 24*(p-1)/(p*p)*rrr
        if k==0:
            conditional_forward *= 1/(1-p**(-F))
        g = forward-backward
        gq = conditional_forward-backward
        gk = count_rates[k,0]-count_rates[k,1]
        rows.append([k,forward,backward,rrr,g,gq,gk,(g-gq)**2,(gq-gk)**2,(g-gk)**2,(g-gq)*(gq-gk)])
        if (trial+1)%1024 == 0:
            print(json.dumps({'faces':F,'static_samples':trial+1,'planned':trials}),flush=True)
    x = np.array(rows,dtype=float)
    return {'faces':F,'p':p,'independent_samples':trials,
            'columns':['k','forward','backward','rrr_fans','Gk','E_Gk_given_q','E_Gk_given_k',
                       'fiber_drift_residual_squared','position_drift_residual_squared','total_drift_residual_squared','fiber_position_cross_term'],
            'means':x.mean(axis=0).tolist(),'SE':(x.std(axis=0,ddof=1)/math.sqrt(trials)).tolist(),
            'samples':rows,'scope':'Independent exact stationary samples; conditional means are derived, no Markov closure assumed'}


if __name__ == '__main__':
    result = {'runs':[]}
    for side,p,trials in ((4,257,8192),(8,4099,8192),(16,65537,8192)):
        row = experiment(side,p,trials)
        result['runs'].append(row)
        Path('data/fiber-stationary-drift.json').write_text(json.dumps(result,indent=2)+'\n')
        print(json.dumps({k:row[k] for k in ('faces','p','means','SE')}),flush=True)
