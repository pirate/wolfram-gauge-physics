#!/usr/bin/env python3
"""Unstopped original finite dynamics and count-matched spatial observables."""
import json
import math
from pathlib import Path

import numpy as np
from numba import njit

from fiber_finite_sources import evaluate, initial_local_match
from fiber_constraint_dynamics import path_word
from fiber_refinement_limit import kind, primitive, read
from fiber_reaction_bursts import write_fan
from fiber_released_activation import prepare


TIMES = np.array([0., .05, .2, 1., 2., 4., 8., 16., 32.])
COLUMNS = ['identity_count', 'EZ_adjacent', 'EZ_adjacent_reference',
           'like_adjacent', 'like_adjacent_reference', 'charge_mode_power',
           'charge_mode_power_reference', 'reaction_count', 'forward_reactions', 'backward_reactions']
NCOLUMNS = len(COLUMNS)


def equilibrium(F, n):
    # Full D_n loop image and at least one reflection; n is odd prime.
    weights = [pow(n, F)-1]
    for k in range(1, F//2):
        weights.append(math.comb(F, k)*math.comb(F-k, k)*pow(n, F-2*k)*pow(n-1, k))
    total = sum(weights)
    probabilities = [w/total for w in weights]
    mean_k = sum(k*p for k, p in enumerate(probabilities))
    mean_k2 = sum(k*k*p for k, p in enumerate(probabilities))
    return {'mean_identity_count': mean_k, 'variance_identity_count': mean_k2-mean_k**2,
            'mean_EZ_adjacent': 3*mean_k2/(F-1),
            'mean_like_adjacent': 3*(mean_k2-mean_k)/(F-1),
            'population_probabilities': probabilities}


@njit
def measure(q, adjacent, phase, counts):
    F = len(q)
    k = np.sum(q == 0)
    assert k == np.sum(q == 2) and np.sum(q) == F
    cross, like = 0, 0
    for a, b in adjacent:
        if q[a] != 1 and q[b] != 1:
            if q[a] != q[b]:
                cross += 1
            else:
                like += 1
    power = 0.
    for j in range(len(phase)):
        amplitude = 0j
        for f in range(F):
            amplitude += (q[f]-1)*phase[j, f]
        power += abs(amplitude)**2/len(phase)
    return np.array([k, cross, 3*k*k/(F-1), like, 3*k*(k-1)/(F-1),
                     power, 2*k*F/(F-1), counts[0]+counts[1], counts[0], counts[1]], dtype=np.float64)


@njit
def evolve(raw, n, alpha, seed, pe, pr, fe, fr, supports, adjacent, phase):
    np.random.seed(seed)
    q = np.array([kind(read(raw, fe[f], fr[f], n), n) for f in range(len(fe))])
    out = np.zeros((len(TIMES), NCOLUMNS))
    counts = np.zeros(2, dtype=np.int64)
    counts_by_window = np.zeros((3, len(q)), dtype=np.int64)
    t, tick, attempts = 0., 0, 0
    rate = len(pe)*(15+2*alpha)
    while tick < len(TIMES):
        t += np.random.exponential(1/rate)
        while tick < len(TIMES) and TIMES[tick] <= t:
            out[tick] = measure(q, adjacent, phase, counts)
            tick += 1
        if tick == len(TIMES):
            break
        p = np.random.randint(len(pe))
        slot = np.random.randint(15+2*alpha)
        channel = slot if slot < 15 else 15+(slot-15)//alpha
        a = read(raw, pe[p, 2], pr[p, 2], n)
        b = read(raw, pe[p, 1], pr[p, 1], n)
        c = read(raw, pe[p, 0], pr[p, 0], n)
        aa, bb, cc = primitive(a, b, c, channel, n)
        attempts += 1
        if (a,b,c) != (aa,bb,cc):
            write_fan(raw, p, aa, bb, cc, n, pe, pr)
            q[supports[p, 0]], q[supports[p, 1]], q[supports[p, 2]] = kind(aa,n), kind(bb,n), kind(cc,n)
            if 3 <= channel < 15:
                counts[0 if a >= n and b >= n and c >= n else 1] += 1
                window = 0 if t < 8 else 1 if t < 16 else 2
                counts_by_window[window, supports[p, 1]] += 1
    actual = np.array([kind(read(raw, fe[f], fr[f], n), n) for f in range(len(fe))])
    assert np.array_equal(actual, q) and counts[0]-counts[1] == np.sum(q == 0)-1
    return out, counts_by_window, attempts


def experiment(source, n, trials=32, alpha=1, clean_background=True):
    state = prepare(source)
    zface = source['rotation_face']
    rotation = path_word(state.raw,state.fe[zface],state.fr[zface])
    assert rotation[0] == 1
    incident = [[] for _ in state.oracle.edges]
    for f, edges in enumerate(state.fe):
        for e in edges:
            incident[e].append(f)
    adjacent = np.array(incident, dtype=np.int64)
    side, F = source['side'], state.F
    phase = np.array([[np.exp(2j*np.pi*((f//2 % side)*a+(f//2//side)*b)/side)
                       for f in range(F)] for a,b in ((1,0),(0,1),(1,-1))])
    assert np.max(np.abs(phase.sum(axis=1))) < 1e-10
    observations, windows, proposals, draws = [], [], [], []
    for trial in range(trials):
        rng = np.random.default_rng(916101001+trial)
        count = 0
        while True:
            parameters = rng.integers(n, size=state.E-4)
            count += 1
            # Uniform backgrounds retain all other accidental equalities.
            accepted = initial_local_match(state, parameters, n) if clean_background else evaluate([rotation],parameters,n)[0] != 0
            if accepted:
                break
            if count == 100000:
                raise RuntimeError('Initial conditioning rejection limit reached')
        raw = np.array(evaluate(state.raw, parameters, n), dtype=np.int64)
        out, spatial, attempts = evolve(raw, n, alpha, 916201001+trial, state.pe, state.pr, state.fe, state.fr,
                                        state.supports, adjacent, phase)
        observations.append(out); windows.append(spatial); proposals.append(int(attempts)); draws.append(count)
    x = np.array(observations)
    return {'side': side, 'faces': F, 'n': n, 'alpha': alpha, 'trials': trials,
            'initial_condition': ('Saved rank-four distance-two activator; extra initial local equalities excluded'
                                  if clean_background else 'Uniform seeded affine plane conditional only on the intended rotation being nonidentity'),
            'clean_background': clean_background,
            'times': TIMES.tolist(), 'columns': COLUMNS, 'observations': x.tolist(),
            'means': x.mean(axis=0).tolist(), 'SE': (x.std(axis=0,ddof=1)/np.sqrt(trials)).tolist(),
            'reaction_center_counts_windows_0_8_16_32': [a.tolist() for a in windows],
            'proposals': proposals, 'initial_draws': draws, 'equilibrium_reference': equilibrium(F,n),
            'scope': 'Unstopped finite raw-link dynamics; reference stationarity does not assert ergodicity'}


if __name__ == '__main__':
    import sys
    uniform = '--uniform-background' in sys.argv
    sources = json.loads(Path('data/fiber-angular-activation.json').read_text())['runs']
    result = {'runs': []}
    for side in (4,8,16):
        source = next(row for row in sources if row['side'] == side and row['birth_distance'] == 2)
        for n in (67,257):
            row = experiment(source,n,clean_background=not uniform)
            result['runs'].append(row)
            Path('data/fiber-finite-organization-uniform.json' if uniform else 'data/fiber-finite-organization.json').write_text(json.dumps(result,indent=2)+'\n')
            print(json.dumps({'side':side,'n':n,'mean_final':row['means'][-1],
                              'reference_mean_k':row['equilibrium_reference']['mean_identity_count']}),flush=True)
