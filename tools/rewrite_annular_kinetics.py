#!/usr/bin/env python3
"""Exact neutral-core reactions and finite one-sided annular dynamics."""
import itertools
import json
import math
from collections import Counter, deque
from functools import lru_cache
from pathlib import Path

import numpy as np

from rewrite_boundary_reassociation import raw_rotations
from rewrite_parent_section import activity


def neutral_cores(state):
    occurrences = {}
    for v, row in enumerate(state):
        for p, atom in enumerate(row):
            occurrences.setdefault(atom, []).append((v, p))
    outgoing = {}
    for atom, ds in occurrences.items():
        parents = [(v, p) for v, p in ds if p == 0]
        if len(parents) == 1:
            v = parents[0][0]
            w, p = next(d for d in ds if d[1] != 0)
            outgoing[v] = (w, p, atom)
    done, cores = set(), []
    for start in range(len(state)):
        walk, positions, v = [], {}, start
        while v in outgoing and v not in done and v not in positions:
            positions[v] = len(walk)
            walk.append(v)
            v = outgoing[v][0]
        if v in positions:
            vertices = walk[positions[v]:]
            word = [outgoing[w][1] for w in vertices]
            cores.append({'vertices': vertices, 'turn_word': word,
                          'port_holonomy_mod_3': sum(word) % 3})
        done.update(walk)
    loops = [c for c in cores if len(c['vertices']) == 1]
    same_two = sum(len(c['vertices']) == 2 and c['turn_word'][0] == c['turn_word'][1] for c in cores)
    expandable = 0
    for c in loops:
        v = c['vertices'][0]
        for event in raw_rotations(state):
            if event[0] == v:
                expandable += 1
    return {'cores': cores, 'parent_loop_count': len(loops),
            'same_turn_two_cycles': same_two, 'expandable_parent_loops': expandable}


def cyclic_word(word):
    word = tuple(word)
    return min(word[i:]+word[:i] for i in range(len(word)))


def allowed_core_words(word):
    allowed = {cyclic_word(word)}
    n = len(word)
    for i in range(n):
        w = tuple(word[i:]+word[:i])
        allowed.add(cyclic_word((w[0],)+w))
        if n >= 2:
            if w[0] == w[1]:
                allowed.add(cyclic_word(w[1:]))
            else:
                allowed.add(cyclic_word((w[1], w[0])+w[2:]))
    return allowed


@lru_cache(None)
def canonical_open_component(rows, m):
    best = None
    for order in itertools.permutations(range(m)):
        names = {i: i for i in range(m)}
        target = tuple(tuple(names.setdefault(a, len(names)) for a in rows[v]) for v in order)
        if best is None or target < best:
            best = target
    return best


def explore_annulus(m):
    fixed = tuple((2*m+i, 2*m+(i+1) % m, i) for i in range(m))
    initial = tuple((m+i, m+(i+1) % m, i) for i in range(m))
    initial = canonical_open_component(initial, m)
    states, indices, queue, edges = [initial], {initial: 0}, deque([initial]), []
    while queue:
        rows = queue.popleft()
        state = rows+fixed
        for event in raw_rotations(state):
            if event[0] >= m or event[1] >= m:
                continue
            moving = tuple(r for r in event[-1] if r not in fixed)
            assert len(moving) == m
            target = canonical_open_component(moving, m)
            if target not in indices:
                indices[target] = len(states)
                states.append(target)
                queue.append(target)
            edges.append((indices[rows], indices[target]))
    histogram, growth_rates, representatives = Counter(), {}, {}
    generator = np.zeros((len(states), len(states)), dtype=float)
    for source, target in edges:
        if source != target:
            generator[source, target] += 1
            generator[source, source] -= 1
    assert np.array_equal(generator, generator.T)
    for i, rows in enumerate(states):
        core = next(c for c in neutral_cores(rows+fixed)['cores'] if c['vertices'][0] < m)
        k = len(core['vertices'])
        assert all(x == 1 for x in core['turn_word'])
        histogram[k] += 1
        assert sum(source == i for source, _ in edges) == m-int(k == 1)
        up, down = 0, 0
        for source, target in edges:
            if source != i:
                continue
            new_core = next(c for c in neutral_cores(states[target]+fixed)['cores'] if c['vertices'][0] < m)
            delta = len(new_core['vertices'])-k
            assert delta in (-1, 0, 1)
            up += delta == 1
            down += delta == -1
        assert down == (k if k > 1 else 0)
        growth_rates.setdefault(k, set()).add(up)
        representatives.setdefault((k, up), rows)
    predicted = {k: m*math.comb(2*m-k, m)//(2*m-k) for k in range(1, m+1)}
    assert dict(histogram) == predicted
    assert len(states) == math.comb(2*m-1, m-1)
    assert sum(k*n for k, n in histogram.items())*(m+1) == 2*m*len(states)
    if m > 1:
        assert 2*(m-1)*histogram[1] == m*len(states)-histogram[1]
    eigenvalues = np.linalg.eigvalsh(-generator)
    gap = float(eigenvalues[1]) if len(states) > 1 else None
    nonclosure = None
    for k, rates in growth_rates.items():
        if len(rates) > 1:
            nonclosure = {'same_core_length': k, 'different_upward_rates': sorted(rates),
                          'representative_moving_rows': [representatives[k, r] for r in sorted(rates)]}
            break
    return {'component_vertices': m, 'state_count': len(states), 'directed_raw_events': len(edges),
            'core_length_counts': dict(histogram), 'all_raw_event_rates_one': True,
            'stationary_measure': 'uniform on protected-leaf-labelled component states',
            'stationary_parent_loop_probability': f'{m}/{2*m-1}',
            'stationary_mean_core_length': f'{2*m}/{m+1}',
            'event_normalized_stationary_parent_loop_probability': '1/2' if m > 1 else None,
            'core_holonomy_counts_mod_3': dict(Counter({r: sum(n for k, n in histogram.items() if k % 3 == r) for r in range(3)})),
            'numerical_generator_gap': gap, 'core_length_nonclosure': nonclosure,
            'fixed_host_rows': fixed, 'initial_moving_rows': initial,
            'states': states if m <= 4 else None}


def run():
    previous = json.loads(Path('data/rewrite-growth-path-comparison.json').read_text())
    deltas, cases = Counter(), 0
    for raw in previous['states']:
        state = tuple(tuple(r) for r in raw)
        old = neutral_cores(state)
        assert old['parent_loop_count'] == activity(state)['parent_child_self_loops']
        total = 0
        for event in raw_rotations(state):
            new = neutral_cores(event[-1])
            assert len(new['cores']) == len(old['cores'])
            old_words = Counter(cyclic_word(c['turn_word']) for c in old['cores'])
            new_words = Counter(cyclic_word(c['turn_word']) for c in new['cores'])
            removed, added = list((old_words-new_words).elements()), list((new_words-old_words).elements())
            assert len(removed) == len(added) <= 1
            if removed:
                assert added[0] in allowed_core_words(removed[0])
            delta = new['parent_loop_count']-old['parent_loop_count']
            deltas[delta] += 1
            total += delta
            cases += 1
        assert total == 2*old['same_turn_two_cycles']-old['expandable_parent_loops']
    examples = []
    for m in range(1, 7):
        record = explore_annulus(m)
        examples.append(record)
        print(json.dumps({k: record[k] for k in ('component_vertices', 'state_count', 'core_length_counts', 'numerical_generator_gap')}), flush=True)
    result = {'scope': 'Exact reassociation kinetics in neutral annuli with marked protected attachments; no equilibrium measure for growing graphs assumed.',
              'reassociation_loop_generator': 'L_r L = 2 C_same_two - B_expandable_loop',
              'raw_event_cases': cases, 'parent_loop_change_counts': dict(deltas),
              'one_sided_annulus_examples': examples,
              'count_formula': 'N(m,k)=m/(2m-k) binomial(2m-k,m)',
              'total_formula': 'N(m)=binomial(2m-1,m-1)',
              'large_m_stationary_fixed_k_probability': '2^(-k)',
              'large_m_one_sided_core_holonomy_probabilities_for_turn_1': {'0': '1/7', '1': '4/7', '2': '2/7'},
              'coupled_full_catalogue_activity_generator': '(24 R+13 L)/19 + gamma (B_expandable_loop-2 C_same_two)',
              'fast_reassociation_scope': 'Averaging is justified only with timescale separation for the finite component; growing-size uniform mixing is not established.'}
    Path('data/rewrite-annular-kinetics.json').write_text(json.dumps(result, indent=2)+'\n')


if __name__ == '__main__':
    run()
