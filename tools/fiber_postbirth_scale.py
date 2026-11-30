#!/usr/bin/env python3
"""Population angular-scale selection after the first actual reaction.

No tagged-particle convention is needed: read all current rotation faces.
Paired original clocks compare alpha=0,1,16 with identical post-birth raw
connections. Primary contrast: alpha=16 minus 0, centered cosine, age 1.
"""
import json
import math
import random
from pathlib import Path

import numpy as np
from numba import njit

from fiber_prime_stationary import PrimeStationary
from fiber_reaction_bursts import write_fan
from fiber_refinement_limit import primitive, read
from fiber_source_waiting import first_reaction


TIMES = np.array([0., .01, .03, .1, .3, 1., 3.])
ALPHAS = np.array([0, 1, 16])
COLUMNS = ['rotation_count', 'rotation_cosine_sum', 'unit_rotation_count',
           'small_window_rotation_count', 'forward_reactions', 'backward_reactions']


@njit
def observe(raw, p, fe, fr, births, deaths):
    K, identities, cosine, units, window = 0, 0, 0., 0, 0
    radius = max(1, ((p-1)//2)//4)
    for f in range(len(fe)):
        value = read(raw, fe[f], fr[f], p)
        if value == 0:
            identities += 1
        elif value < p:
            K += 1
            distance = min(value, p-value)
            cosine += math.cos(2*math.pi*value/p)
            units += int(distance == 1)
            window += int(distance <= radius)
    assert K == identities and K == 1+births-deaths
    return np.array([K, cosine, units, window, births, deaths])


@njit
def released(initial, p, seed, pe, pr, fe, fr):
    np.random.seed(seed)
    states = np.empty((3, len(initial)), dtype=np.int64)
    for i in range(3):
        states[i] = initial.copy()
    out = np.zeros((3, len(TIMES), 6))
    births, deaths = np.zeros(3, dtype=np.int64), np.zeros(3, dtype=np.int64)
    t, tick, slots = 0., 0, 0
    rate = 47*len(pe)
    while tick < len(TIMES):
        t += np.random.exponential(1/rate)
        while tick < len(TIMES) and TIMES[tick] <= t:
            for i in range(3):
                out[i, tick] = observe(states[i], p, fe, fr, births[i], deaths[i])
            tick += 1
        if tick == len(TIMES):
            break
        fan, slot = np.random.randint(len(pe)), np.random.randint(47)
        slots += 1
        for i in range(3):
            if slot >= 15 and (slot-15) % 16 >= ALPHAS[i]:
                continue
            channel = slot if slot < 15 else 15+(slot-15)//16
            raw = states[i]
            a, b, c = (read(raw, pe[fan, 2], pr[fan, 2], p),
                       read(raw, pe[fan, 1], pr[fan, 1], p),
                       read(raw, pe[fan, 0], pr[fan, 0], p))
            aa, bb, cc = primitive(a, b, c, channel, p)
            if (a, b, c) != (aa, bb, cc):
                write_fan(raw, fan, aa, bb, cc, p, pe, pr)
                if 3 <= channel < 15:
                    if a >= p and b >= p and c >= p:
                        births[i] += 1
                    else:
                        deaths[i] += 1
    return out, slots


def summarize(x, p):
    n = len(x)
    K = x[:, :, :, 0]
    baseline = {'cosine': -1/(p-1), 'unit': 2/(p-1),
                'window': max(1, ((p-1)//2)//4)/((p-1)//2)}
    summaries, influences = {}, {}
    for name, column in (('cosine', 1), ('unit', 2), ('window', 3)):
        excess = x[:, :, :, column]-baseline[name]*K
        denominator = K.mean(axis=0)
        estimate = excess.mean(axis=0)/denominator
        influence = (excess-estimate[None, :, :]*K)/denominator[None, :, :]
        influences[name] = influence
        summaries[name] = {'uniform_reference': baseline[name],
                           'excess_per_rotation': estimate.tolist(),
                           'independent_trial_SE': (influence.std(axis=0, ddof=1)/math.sqrt(n)).tolist(),
                           'alpha16_minus0': (estimate[2]-estimate[0]).tolist(),
                           'paired_contrast_SE': ((influence[:, 2]-influence[:, 0]).std(axis=0, ddof=1)/math.sqrt(n)).tolist()}
    age = int(np.flatnonzero(TIMES == 1.)[0])
    primary = {key: summaries['cosine'][key][age]
               for key in ('alpha16_minus0', 'paired_contrast_SE')}
    primary['age'] = 1.
    return {'means': x.mean(axis=0).tolist(), 'scale_statistics': summaries,
            'primary_cosine_contrast': primary}


def experiment(p, trials=4096, side=4):
    sampler = PrimeStationary(side, p)
    observations, waits = [], []
    proposed = 0
    censored = 0
    for trial in range(trials):
        raw, k, draws = sampler.sample(random.Random(954001+p*10000+trial), fixed_k=0)
        wait, event, attempts, fan = first_reaction(raw, p, 955001+trial,
                                                   *sampler.args[:4], sampler.F/4)
        if not event:
            censored += 1
            continue
        values, slots = released(raw, p, 956001+trial, *sampler.args[:4])
        observations.append(values)
        waits.append(wait)
        proposed += slots
        if (trial+1) % 512 == 0:
            print(json.dumps({'p': p, 'completed': trial+1, 'planned': trials}), flush=True)
    x = np.array(observations)
    result = {'p': p, 'side': side, 'faces': sampler.F, 'planned_trials': trials,
              'completed_trials': len(x), 'prebirth_right_censored': censored,
              'prebirth_cutoff': sampler.F/4, 'alphas': ALPHAS.tolist(),
              'times': TIMES.tolist(), 'columns': COLUMNS,
              'coupled_postbirth_proposal_slots': proposed,
              'first_birth_times': waits, 'observations': x.tolist(),
              'scope': 'Full finite raw-link process after first birth; all subsequent sources and deaths retained; no ancestry labels or frozen anchors',
              **summarize(x, p)}
    return result


if __name__ == '__main__':
    result = {'primary_design': 'Centered-cosine alpha16-minus0 contrast at age 1 for p=31 and p=257; other ages and observables exploratory.', 'runs': []}
    for p in (31, 257):
        row = experiment(p)
        result['runs'].append(row)
        Path('data/fiber-postbirth-scale.json').write_text(json.dumps(result, indent=2)+'\n')
        print(json.dumps({'p': p, **row['primary_cosine_contrast']}), flush=True)
