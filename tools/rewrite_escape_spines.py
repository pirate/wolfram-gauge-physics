#!/usr/bin/env python3
"""Repeatable outside growth and exact active-core escape distances."""
import json
from pathlib import Path

import sympy as sp
import numpy as np

from rewrite_cycle_persistence import scan, apply
from rewrite_annular_growth import mean_se
from rewrite_escape_growth import growth, normalized
from rewrite_environment_ensemble import follow, summarize
from rewrite_growth_classification import boundary_canonical


def exterior_escape(state, core=frozenset((2, 3)), depth_limit=8, state_limit=300000,
                    allowed_vertices=None):
    """Quotient the independent core clock; retain every exterior raw match."""
    start, _ = normalized(state)
    frontier, seen = {start: (1, [])}, {start}
    layers = []
    expanded = 0
    for depth in range(1, depth_limit + 1):
        following, exits, witness = {}, 0, None
        for rows, (multiplicity, path) in frontier.items():
            expanded += 1
            if expanded > state_limit:
                return {'status': 'state_budget', 'excluded_lengths': depth - 1,
                        'expanded': expanded, 'layers': layers}
            events, _ = scan(rows)
            for event in events:
                if allowed_vertices is not None and not set(event[1:3]) <= allowed_vertices:
                    continue
                touched = core & set(event[1:3])
                if touched:
                    if event[0] == 'neutral':
                        assert touched == core
                        continue
                    assert event[0] == 'child_child'
                    exits += multiplicity
                    if witness is None:
                        witness = path + [event]
                    continue
                raw = list(rows)
                apply(raw, event, max(a for row in rows for a in row) + 1)
                target, _ = normalized(raw)
                if target in seen:
                    continue
                if target in following:
                    count, example = following[target]
                    following[target] = count + multiplicity, example
                else:
                    following[target] = multiplicity, path + [event]
        layers.append({'distance': depth - 1, 'states': len(frontier),
                       'raw_paths': sum(v[0] for v in frontier.values())})
        if exits:
            return {'status': 'exact', 'minimum_event_count': depth,
                    'shortest_raw_history_count': exits, 'expanded': expanded,
                    'layers': layers, 'witness': witness}
        if not following:
            return {'status': 'closed', 'expanded': expanded, 'layers': layers}
        seen.update(following)
        frontier = following
    return {'status': 'depth_bound', 'excluded_lengths': depth_limit,
            'expanded': expanded, 'layers': layers}


def spine_family(left_depth, right_depth):
    """Apply catalogue 5 at boundary 2 and 73 at boundary 3, repeatedly."""
    state = [(6, 1, 2), (6, 3, 1), (4, 2, 5), (5, 4, 3)]
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    history = []
    for boundary, count, rule_index in ((2, left_depth, 5), (3, right_depth, 73)):
        for _ in range(count):
            occurrence = next(v for v, row in enumerate(state) if boundary in row and v not in (2, 3))
            rule = catalogue[rule_index]
            assert rule['boundary_transparent']
            state = growth(state, occurrence, rule['rhs'])
            history.append({'occurrence': occurrence, 'catalogue_index': rule_index})
    return state, history


def local_bypass(depth):
    state, _ = spine_family(depth, depth)
    initial = list(state)
    b = next(v for v, row in enumerate(state) if 2 in row and v not in (2, 3))
    a = next(v for v, row in enumerate(state) if row[2] == state[b][0])
    c = next(v for v, row in enumerate(state)
             if row[2] == state[b][1] and row[0] == row[1])
    support = {a, b, c, 2, 3}
    prescribed = [('neutral', a, b, 2), ('child_child', b, c, 2),
                  ('neutral', a, b, 1), ('child_child', a, c, 1),
                  ('neutral', c, b, 1), ('child_child', 2, b, 1)]
    steps = []
    for i, event in enumerate(prescribed):
        events, _ = scan(state)
        equivalent = [e for e in events if e == event or
                      (e[0] != 'neutral' and e == (event[0], event[2], event[1], event[3]))]
        assert equivalent
        fresh = max(atom for row in state for atom in row) + 1
        apply(state, event, fresh)
        _, cores = scan(state)
        assert (frozenset((2, 3)) in cores) == (i < 5)
        assert all(state[v] == initial[v] for v in range(len(state)) if v not in support)
        steps.append({'event': event, 'fresh_atom': fresh,
                      'support_rows': {v: state[v] for v in sorted(support)},
                      'core_still_present': i < 5})
    return {'depth': depth, 'relationships': len(state), 'support': sorted(support),
            'initial_support_rows': {v: initial[v] for v in sorted(support)}, 'steps': steps}


def lifetimes():
    records = []
    for depth in (1, 2, 4, 8, 16, 32, 64):
        state, history = spine_family(depth, depth)
        histories = [follow(state, frozenset((2, 3)), 109220000 + 1000 * depth + j)
                     for j in range(256)]
        record = {'depth': depth, 'relationships': len(state), 'state': state,
                  'growth_history': history, 'continuations': histories,
                  'summary': summarize(histories)}
        records.append(record)
        Path('data/rewrite-escape-spine-lifetimes.json').write_text(json.dumps({
            'scope': 'Fixed prepared family, all compatible flips at unit rates, growth off, horizon ten. No spontaneous assembly claim.',
            'continuations_per_member': 256, 'horizon': 10, 'records': records}, indent=2) + '\n')
        print(json.dumps({'depth': depth, 'relationships': len(state),
                          'summary': record['summary']}), flush=True)


def patch_control():
    """Exact control: only internal patch flips and the marked exit enabled."""
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    catalogue_ids = {boundary_canonical(r['rhs']): i for i, r in enumerate(catalogue)}
    base = boundary_canonical(catalogue[5]['rhs'])
    states, index, edges = [base], {base: 0}, []
    for i, rows in enumerate(states):
        occurrences = {}
        for v, row in enumerate(rows):
            for slot, atom in enumerate(row):
                occurrences.setdefault(atom, []).append((v, slot))
        for atom, endpoints in occurrences.items():
            if atom < 3:
                continue
            (v, p), (w, q) = endpoints
            if v == w:
                continue
            if (p == 0) != (q == 0):
                event = ('neutral', w, v, q) if p == 0 else ('neutral', v, w, p)
            elif p == q:
                event = ('parent_parent' if p == 0 else 'child_child', v, w, p)
            else:
                continue
            target = list(rows)
            apply(target, event, max(occurrences) + 1)
            target = boundary_canonical(target)
            assert catalogue[catalogue_ids[target]]['boundary_transparent']
            if target not in index:
                index[target] = len(states)
                states.append(target)
            edges.append({'source': i, 'target': index[target], 'event': event})
    hazard = [int(any(row[1] == 2 for row in s)) for s in states]
    t = sp.zeros(len(states))
    for e in edges:
        t[e['source'], e['target']] += 1
        t[e['source'], e['source']] -= 1
    for i, h in enumerate(hazard):
        t[i, i] -= h
    one = sp.ones(len(states), 1)
    means = (-t).inv() * one
    moments = [one]
    for _ in range(7):
        moments.append(t * moments[-1])
    return {'scope': 'Frozen-boundary control, not the unrestricted exterior process or a bound on its mean lifetime.',
            'boundary_atoms': {'0': 'parent boundary held outside', '1': 'child boundary held outside',
                               '2': 'core boundary, exit rate one when at child slot one'},
            'states': states, 'catalogue_indices': [catalogue_ids[s] for s in states],
            'edges': edges, 'hazard': hazard, 'killed_generator': [list(map(int, t.row(i))) for i in range(len(states))],
            'mean_lifetime': str(means[0]),
            'survival_series_coefficients': [str(m[0] / sp.factorial(k)) for k, m in enumerate(moments)]}


def exterior_lifetime(initial, seed, horizon=100):
    """Exact marginal: integrate out the independent rate-two core clock."""
    state, core = list(initial), frozenset((2, 3))
    rng, time = np.random.default_rng(seed), 0.0
    fresh, count = max(a for row in state for a in row) + 1, 0
    while True:
        events, _ = scan(state)
        events = [e for e in events if not (e[0] == 'neutral' and core & set(e[1:3]))]
        if not events:
            return {'seed': seed, 'time': horizon, 'censored': True, 'exterior_events': count}
        time += float(rng.exponential(1 / len(events)))
        if time >= horizon:
            return {'seed': seed, 'time': horizon, 'censored': True, 'exterior_events': count}
        event = events[int(rng.integers(len(events)))]
        count += 1
        if core & set(event[1:3]):
            assert event[0] == 'child_child'
            return {'seed': seed, 'time': time, 'censored': False, 'exterior_events': count}
        apply(state, event, fresh)
        fresh += 1


def long_lifetimes():
    records = []
    for depth in (4, 16, 64, 128):
        state, _ = spine_family(depth, depth)
        histories = [exterior_lifetime(state, 109400000 + 1000 * depth + j) for j in range(128)]
        summary = {'restricted_lifetime_100': mean_se([r['time'] for r in histories]),
                   'survival_at_10': mean_se([r['time'] > 10 for r in histories]),
                   'survival_at_20': mean_se([r['time'] > 20 for r in histories]),
                   'censored_count': sum(r['censored'] for r in histories),
                   'maximum_observed_time': max(r['time'] for r in histories)}
        record = {'depth': depth, 'relationships': len(state), 'continuations': histories, 'summary': summary}
        records.append(record)
        Path('data/rewrite-escape-spine-longtime.json').write_text(json.dumps({
            'scope': 'Exact exterior marginal with independent internal core clock integrated out; full compatible exterior flip bank, no growth.',
            'horizon': 100, 'continuations_per_member': 128, 'records': records}, indent=2) + '\n')
        print(json.dumps({'depth': depth, 'relationships': len(state), 'summary': summary}), flush=True)


def run():
    records = []
    for a, b in ((0, 0), (1, 0), (1, 1), (2, 1), (2, 2), (3, 3), (4, 4), (5, 5)):
        state, history = spine_family(a, b)
        result = exterior_escape(state)
        record = {'depths': [a, b], 'relationships': len(state), 'state': state,
                  'growth_history': history, 'escape': result}
        records.append(record)
        Path('data/rewrite-escape-spines.json').write_text(json.dumps({
            'scope': 'Fixed repeatable outside growth, all compatible flips at unit rates. Core clock factored out exactly.',
            'records': records}, indent=2) + '\n')
        print(json.dumps({k: record[k] for k in ('depths', 'relationships', 'escape')}), flush=True)
    result = json.loads(Path('data/rewrite-escape-spines.json').read_text())
    result['local_bypass_certificates'] = [local_bypass(n) for n in (1, 2, 5, 32)]
    result['frozen_boundary_patch_control'] = patch_control()
    Path('data/rewrite-escape-spines.json').write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    run()
