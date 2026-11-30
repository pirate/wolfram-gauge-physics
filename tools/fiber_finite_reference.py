#!/usr/bin/env python3
"""Exact sector counts, dilute-count limit, and trial-level spatial statistics."""
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.special import i0, i1

from fiber_finite_organization import equilibrium


def multiply(a,b,p):
    return (a%p+(1 if a<p else -1)*(b%p))%p+(p if (a<p)!=(b<p) else 0)


def inverse(a,p):
    return (-a)%p if a<p else a


def direct_count(p,F,k):
    commutators = [0]*(2*p)
    for a in range(2*p):
        for b in range(2*p):
            h = multiply(multiply(multiply(a,b,p),inverse(a,p),p),inverse(b,p),p)
            commutators[h] += 1
    allowed = [[0]]*k+[list(range(p,2*p))]*(F-2*k)+[list(range(1,p))]*k
    dp = [0]*(2*p); dp[0] = 1
    for values in allowed:
        new = [0]*(2*p)
        for a,count in enumerate(dp):
            for b in values:
                new[multiply(a,b,p)] += count
        dp = new
    raw = sum(count*commutators[inverse(a,p)] for a,count in enumerate(dp))
    assert raw == 4*p*pow(p,F-2*k)*pow(p-1,k)
    full = raw-(4*p if k==0 else 0)
    predicted = 4*p*(pow(p,F)-1 if k==0 else pow(p,F-2*k)*pow(p-1,k))
    assert full == predicted
    return {'p':p,'faces':F,'k':k,'ordered_class_field_canonical_count':full}


def next_prime(n):
    p = max(3,int(n))
    while not all(p%d for d in range(2,math.isqrt(p)+1)):
        p += 1
    return p


def conditional_rates(F,p,k):
    """Stationary conditional means, NOT a Markov closure of the count."""
    R = F-2*k
    forward = Fraction(72*F*(p-1)*R*(R-1)*(R-2), p*p*F*(F-1)*(F-2))
    if k == 0:
        forward *= Fraction(p**F,p**F-1)
    backward = Fraction(72*F*k*k*R,F*(F-1)*(F-2))
    return forward, backward


def stationary_flux(F,p):
    weights = [p**F-1]+[math.comb(F,k)*math.comb(F-k,k)*p**(F-2*k)*(p-1)**k
                        for k in range(1,F//2)]
    rates = [conditional_rates(F,p,k) for k in range(F//2)]
    for k in range(F//2-1):
        assert weights[k]*rates[k][0] == weights[k+1]*rates[k+1][1]
    forward = sum(w*r[0] for w,r in zip(weights,rates))/sum(weights)
    backward = sum(w*r[1] for w,r in zip(weights,rates))/sum(weights)
    assert forward == backward
    ref = equilibrium(F,p)
    x = math.sqrt(p-1)/(p+2*math.sqrt(p-1))
    return {'faces':F,'p':p,'mean_forward_rate':float(forward),'mean_backward_rate':float(backward),
            'mean_total_rate':float(forward+backward),
            'normalized_count_autocorrelation_integral_lower_bound':ref['variance_identity_count']/float(forward),
            'finite_density':ref['mean_identity_count']/F,'limiting_density':x,
            'finite_variance_over_F':ref['variance_identity_count']/F,
            'limiting_variance_over_F':x*(1-2*x)/2}


def dilute_limit(F,zeta):
    p = next_prime(F*F/zeta)
    actual = equilibrium(F,p)
    count = max(100,len(actual['population_probabilities']))
    weights = [1.]
    for k in range(1,count):
        weights.append(weights[-1]*zeta/(k*k))
    limiting = np.array(weights)/i0(2*math.sqrt(zeta))
    finite = np.zeros(count)
    finite[:len(actual['population_probabilities'])] = actual['population_probabilities']
    return {'faces':F,'p':p,'target_zeta':zeta,'actual_F_squared_over_p':F*F/p,
            'finite_mean':actual['mean_identity_count'],
            'limiting_mean':math.sqrt(zeta)*i1(2*math.sqrt(zeta))/i0(2*math.sqrt(zeta)),
            'population_TV_distance':float(np.abs(finite-limiting).sum()/2)}


def ratio(numerator,denominator):
    estimate = float(numerator.mean()/denominator.mean())
    influence = (numerator-estimate*denominator)/denominator.mean()
    return {'estimate':estimate,'trial_SE':float(influence.std(ddof=1)/math.sqrt(len(influence)))}


def summarize(run):
    x = np.array(run['observations'])
    # Average the t=8,16,32 checkpoints within each independent trial;
    # this is not an evenly time-weighted continuous-time average.
    late = x[:,-3:,:].mean(axis=1)
    windows = np.array(run['reaction_center_counts_windows_0_8_16_32'])
    numerator = run['faces']*(windows[:,0]*windows[:,2]).sum(axis=1)
    denominator = windows[:,0].sum(axis=1)*windows[:,2].sum(axis=1)
    return {'side':run['side'],'faces':run['faces'],'p':run['n'],'trials':run['trials'],
            'initial_condition':run['initial_condition'],
            'clean_background':run.get('clean_background',True),
            'late_mean_k':float(late[:,0].mean()),'late_mean_k_SE':float(late[:,0].std(ddof=1)/math.sqrt(len(late))),
            'reference_mean_k':run['equilibrium_reference']['mean_identity_count'],
            'late_EZ_contact_ratio':ratio(late[:,1],late[:,2]),
            'late_like_contact_ratio':ratio(late[:,3],late[:,4]),
            'late_charge_mode_ratio':ratio(late[:,5],late[:,6]),
            'early_late_reaction_center_overlap_ratio':ratio(numerator,denominator),
            'mean_total_reactions':float(x[:,-1,7].mean()),'proposals':sum(run['proposals'])}


if __name__ == '__main__':
    result = {'direct_group_counts':[direct_count(p,F,k) for p in (3,5,7,11) for F in (4,6) for k in range(F//2)],
              'dilute_limit':[dilute_limit(F,z) for z in (1,4,16) for F in (32,128,512)],
              'stationary_flux':[stationary_flux(F,p) for F in (32,128,512) for p in (67,257)],
              'spatial_observations':[]}
    for filename in ('fiber-finite-organization.json','fiber-finite-organization-uniform.json'):
        source = Path('data')/filename
        if source.exists():
            result['spatial_observations'].extend(summarize(row) for row in json.loads(source.read_text())['runs'])
    Path('data/fiber-finite-reference.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'group_count_cases':len(result['direct_group_counts']),
                      'dilute_limit':result['dilute_limit'],'spatial':result['spatial_observations']}),flush=True)
