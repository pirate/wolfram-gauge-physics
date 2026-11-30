"""Residence time of a single pair under unit-rate raw disk flips.

Start uniformly across the single-pair births in the published 256-relationship
zero-winding preparation, and separately at the two archived single-pair states.
Each birth gets the same number of independent continuations. Stop at the first
loss of the one-pair sector or at time one. The observable is a signed face
reading. Its sign can be tracked throughout this interval; this convention
alone does not establish a unique microscopic vortex trajectory.

A footprint is the set of relationship occurrences incident on a face. Tags
are passive and disappear when either input relationship is consumed. Compare
losing overlap with the moving face to actually erasing all original tags.

uv run --with numpy --with scipy --with sympy --with networkx python tools/rewrite_vortex_survival.py
"""
import json
from collections import Counter
from pathlib import Path
from random import Random
from statistics import median

from rewrite_completed_transport import flips, patch_sectors
from rewrite_face_curvature import transported_face_labels
from rewrite_face_vortices import distance, vortices


def footprints(winding, owner, tags):
    return [{tags[v] for (v, p), f in owner.items() if winding[f] == sign} for sign in (1, -1)]


def trajectory(state, seed, horizon=1.0):
    rng = Random(seed)
    winding, owner, adjacency = vortices(state)
    tags = list(range(len(state)))
    original = footprints(winding, owner, tags)
    next_tag = len(tags)
    # Choosing a dart samples atoms uniformly since each has two occurrences.
    # The rate-m clock gives each eligible atom rate one through Poisson thinning.
    m = 3*len(tags)//2
    time = 0.0
    steps = touched = moved = 0
    erased = [False, False]
    disjoint = [False, False]
    farthest = distance(adjacency, winding.index(1), winding.index(-1))
    while True:
        time += rng.expovariate(m)
        if time > horizon:
            time, outcome = horizon, 'censored'
            break
        v, p = divmod(rng.randrange(2*m), 3)
        event = next(flips(state, atom=state[v][p]), None)
        if event is None:
            continue
        state = event['target']
        after, new_owner, adjacency = vortices(state)
        population = sum(x for x in after if x > 0)
        if population != 1:
            outcome = 'annihilation' if population == 0 else 'more_winding'
            break
        steps += 1
        consumed = event['consumed_vertices']
        touched += any(winding[owner[v, p]] for v in consumed for p in range(3))
        labels = transported_face_labels(owner, event, new_owner)
        moved += any(labels[winding.index(sign)] != after.index(sign) for sign in (1, -1))
        # flips puts surviving rows first and appends two fresh occurrences.
        tags = [tag for i, tag in enumerate(tags) if i not in consumed] + [next_tag, next_tag+1]
        next_tag += 2
        current = footprints(after, new_owner, tags)
        for s in (0, 1):
            erased[s] |= original[s].isdisjoint(tags)
            disjoint[s] |= original[s].isdisjoint(current[s])
        farthest = max(farthest, distance(adjacency, after.index(1), after.index(-1)))
        winding, owner = after, new_owner
    return {'seed': seed, 'time': time, 'exit': outcome, 'survived_flips': steps,
            'survived_flips_touching_a_charged_face': touched, 'flips_moving_a_sign': moved,
            'maximum_dual_distance': farthest, 'all_initial_rows_consumed': erased,
            'lost_overlap_with_initial_rows': disjoint}


def summarize(runs):
    times = [r['time'] for r in runs]
    # Censoring has a common fixed horizon: the sample mean of min(T,1)
    # estimates restricted mean residence time without extrapolating a tail.
    return {'runs': len(runs), 'exits': dict(sorted(Counter(r['exit'] for r in runs).items())),
            'surviving_after_time': {t: sum(r['time'] > t for r in runs) for t in (0.01, 0.05, 0.1, 0.5)},
            'mean_time_restricted_to_one': sum(times)/len(runs), 'median_observed_time': median(times),
            'survived_contact': sum(r['survived_flips_touching_a_charged_face'] > 0 for r in runs),
            'moved_sign': sum(r['flips_moving_a_sign'] > 0 for r in runs),
            'maximum_dual_distance_counts': dict(sorted(Counter(r['maximum_dual_distance'] for r in runs).items())),
            **{key: {label: sum(r[key][i] for r in runs) for i, label in enumerate(('positive', 'negative'))}
               for key in ('all_initial_rows_consumed', 'lost_overlap_with_initial_rows')},
            'longest_observed': max(runs, key=lambda r: r['time'])}


def run():
    assert max(map(len, patch_sectors().values())) <= 2
    growth = json.loads(Path('data/rewrite-annular-growth.json').read_text())
    records = []
    for index, ensemble in enumerate(growth['ensembles']):
        state = tuple(map(tuple, ensemble['example_final_state']))
        winding, _, _ = vortices(state)
        population = sum(x for x in winding if x > 0)
        initial = []
        if population == 0:
            for event in flips(state):
                target, _, _ = vortices(event['target'])
                if sum(x for x in target if x > 0) == 1:
                    initial.append((event['removed_atom'], event['target']))
        elif population == 1:
            initial.append((None, state))
        if not initial:
            continue
        runs = []
        repeats = 16 if population == 0 else 256
        for k, (birth, start) in enumerate(initial):
            for trial in range(repeats):
                record = trajectory(start, 73100000+index*1000000+k*1000+trial)
                record['birth_removed_atom'] = birth
                runs.append(record)
        record = {'rule_bank': ensemble['rule_bank'], 'gamma': ensemble['gamma'],
                  'initial_positive_winding': population, 'distinct_preparations': len(initial),
                  'trials_per_preparation': repeats, **summarize(runs)}
        records.append(record)
        print(ensemble['gamma'], record, flush=True)
    Path('data/rewrite-vortex-survival.json').write_text(json.dumps(records, indent=2)+'\n')


if __name__ == '__main__':
    run()
