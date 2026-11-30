#!/usr/bin/env python3
"""Neutral-cycle pushforward through the existing one-to-three growth patches."""
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np
import sympy as sp

from rewrite_annular_growth import mean_se
from rewrite_cycle_persistence import scan, apply
from rewrite_escape_growth import growth
from rewrite_homology_transport import growth_projection, integer_rows
from rewrite_protected_cohomology import capped_data


def patch_transport(rule):
    occurrences = {}
    for v, row in enumerate(rule):
        for slot, atom in enumerate(row):
            occurrences.setdefault(atom, []).append((v, slot))
    forward = {}
    for atom, darts in occurrences.items():
        if atom < 3:
            continue
        (v, p), (w, q) = darts
        if (p == 0) != (q == 0):
            forward[v if p == 0 else w] = (w, q) if p == 0 else (v, p)
    root = occurrences[0][0][0]
    through = {}
    for inlet in (1, 2):
        v, _ = occurrences[inlet][0]
        path, seen, word = [], set(), []
        while v not in seen:
            path.append(v)
            seen.add(v)
            if v == root:
                through[inlet] = {'survives': True, 'vertices': path,
                                  'replacement_core_length': len(path)}
                break
            if v not in forward:
                break
            v, slot = forward[v]
            word.append(slot)
        if inlet not in through:
            through[inlet] = {'survives': False, 'visited_vertices': path, 'replacement_core_length': 0}
    done, cycles = set(), []
    for start in range(3):
        v, path, positions = start, [], {}
        while v in forward and v not in done and v not in positions:
            positions[v] = len(path)
            path.append(v)
            v = forward[v][0]
        if v in positions:
            cycles.append(path[positions[v]:])
        done.update(path)
    return {'throughgoing_core': through, 'new_internal_cycles': cycles,
            'internal_cycle_count': len(cycles)}


def contextual_calculation(records):
    contexts = [((0, 1, 2), (1, 2, 0)),
                ((6, 1, 2), (6, 3, 1), (4, 2, 5), (5, 4, 3)),
                ((0, 1, 2), (2, 0, 3), (4, 4, 1), (5, 3, 5))]
    typical = json.loads(Path('data/rewrite-typical-cores.json').read_text())
    contexts.append(tuple(map(tuple, typical['ensembles'][0]['contexts'][0]['state'])))
    classified = [(r['rule'], patch_transport(r['rule'])) for r in records]
    counts = Counter()
    for state in contexts:
        _, old_cores = scan(state)
        maximum = max(a for row in state for a in row)
        for v in range(len(state)):
            old_core = next((c for c in old_cores if v in c), None)
            old_atoms = {state[w][0] for w in old_core} if old_core else set()
            inlet = next((p for p in (1, 2) if state[v][p] in old_atoms), None) if old_core else None
            for rule, detail in classified:
                target = growth(state, v, rule)
                _, new_cores = scan(target)
                fresh_cycles = sum(all(target[w][0] > maximum for w in c) for c in new_cores)
                assert fresh_cycles == detail['internal_cycle_count']
                lost = 0
                if old_core:
                    expected = detail['throughgoing_core'][inlet]
                    survivors = [c for c in new_cores if old_atoms <= {target[w][0] for w in c}]
                    assert len(survivors) == int(expected['survives'])
                    if survivors:
                        assert len(survivors[0]) == len(old_core) - 1 + expected['replacement_core_length']
                    lost = int(not survivors)
                assert len(new_cores) == len(old_cores) + fresh_cycles - lost
                counts['core_vertex' if old_core else 'off_core_vertex'] += 1
    return {'scope': 'Finite contextual calculations supporting the local all-size proof, including repeated boundary atoms at self-loops.',
            'source_states': contexts, 'case_counts': dict(counts), 'total_cases': sum(counts.values())}


def topology_witness():
    seed = ((0, 1, 2), (1, 2, 0))
    rule = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules'][83]['rhs']
    g = growth_projection(seed, 0, rule)
    old, new = capped_data(seed), capped_data(g['target'])
    cycle = sp.Matrix([1, -1, 0])
    old_class = old['cap_projection'] * old['basis'].gauss_jordan_solve(cycle)[0]
    cap_collapse = old['cap_projection'] * sp.Matrix(g['homology_projection']) * new['cap_section']
    new_class = cap_collapse.inv() * old_class
    representative = new['cap_representatives'] * new_class
    new_loop = sp.zeros(len(new['atoms']), 1)
    new_loop[new['index'][5]] = 1
    loop_class = new['cap_projection'] * new['basis'].gauss_jordan_solve(new_loop)[0]
    assert cap_collapse.det() == 1 and loop_class == sp.zeros(2, 1)
    assert sp.Matrix(g['chain_projection']) * representative == cycle
    return {'catalogue_index': 83, 'source': seed, 'target': g['target'],
            'source_atom_order': old['atoms'], 'source_neutral_cycle': list(map(int, cycle)),
            'target_atom_order': new['atoms'], 'transported_cycle_representative': list(map(int, representative)),
            'capped_collapse_matrix': integer_rows(cap_collapse),
            'source_class_coordinates': list(map(int, old_class)),
            'target_class_coordinates': list(map(int, new_class)),
            'remaining_neutral_cycle_capped_class': list(map(int, loop_class)),
            'growth_projection': g}


def run():
    rules = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    records = [{'catalogue_index': i, 'rule': r['rhs'], **patch_transport(r['rhs'])}
               for i, r in enumerate(rules) if r['boundary_transparent']]
    counts = {slot: dict(Counter(r['throughgoing_core'][slot]['replacement_core_length'] for r in records))
              for slot in (1, 2)}
    internal = Counter(r['internal_cycle_count'] for r in records)
    loss = {slot: Fraction(counts[slot].get(0, 0), len(records)) for slot in (1, 2)}
    mean_new = sum(Fraction(r['internal_cycle_count'], len(records)) for r in records)
    result = {'scope': 'Neutral-graph homology pushforward under actual transparent growth, not capped ribbon homology or quantum amplitudes.',
              'records': records, 'replacement_length_counts': counts, 'internal_cycle_counts': dict(internal),
              'loss_probability_by_inlet': {slot: str(value) for slot, value in loss.items()},
              'mean_new_internal_cycles': str(mean_new),
              'contextual_calculation': contextual_calculation(records),
              'topology_witness': topology_witness()}
    Path('data/rewrite-growing-cycle-transport.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({k: v for k, v in result.items() if k != 'records'}, indent=2), flush=True)


def growing_history(rules, seed, horizon=2):
    rng = np.random.default_rng(seed)
    state, core, fresh = [(0, 1, 2), (1, 2, 0)], frozenset((0, 1)), 3
    time, core_volume_time, core_growths, surviving_growths = 0.0, 0.0, 0, 0
    events_count = Counter()
    reason = 'observation_end'
    trace = []
    while True:
        events, old_cores = scan(state)
        wait = float(rng.exponential(1 / (len(state) + len(events))))
        core_volume_time += len(core) * min(wait, horizon - time)
        time += wait
        if time >= horizon:
            time = horizon
            break
        choice = int(rng.integers(len(state) + len(events)))
        if choice < len(state):
            i = int(rng.integers(len(rules)))
            rule = rules[i]
            old_atoms = {state[v][0] for v in core}
            touched = choice in core
            inlet = next((slot for slot in (1, 2) if state[choice][slot] in old_atoms), None) if touched else None
            names = list(state[choice]) + [fresh, fresh + 1, fresh + 2]
            outputs = [tuple(names[a] for a in row) for row in rule['rule']]
            state[choice] = outputs[0]
            state.extend(outputs[1:])
            fresh += 3
            events_count['growth'] += 1
            _, new_cores = scan(state)
            if touched:
                core_growths += 1
                survivors = [c for c in new_cores if old_atoms <= {state[v][0] for v in c}]
                expected = rule['throughgoing_core'][str(inlet)]
                assert len(survivors) == int(expected['survives'])
                trace.append({'time': time, 'catalogue_index': rule['catalogue_index'],
                              'inlet_slot': inlet, 'old_core_length': len(core),
                              'throughgoing_cycle_survives': bool(survivors)})
                if not survivors:
                    reason = 'growth_lost_old_neutral_cycle'
                    break
                assert len(survivors[0]) == len(core) - 1 + expected['replacement_core_length']
                surviving_growths += 1
                core = survivors[0]
            else:
                assert core in new_cores
        else:
            event = events[choice - len(state)]
            apply(state, event, fresh)
            fresh += 1
            events_count[event[0]] += 1
            _, new_cores = scan(state)
            survivors = [c for c in new_cores if c & core]
            if len(survivors) != 1 or sum(bool(c & survivors[0]) for c in old_cores) != 1:
                assert event[0] == 'child_child'
                reason = 'child_child_cycle_reaction'
                break
            core = survivors[0]
    return {'seed': seed, 'time': time, 'end_reason': reason,
            'right_censored': reason == 'observation_end',
            'final_relationships': len(state), 'core_relationship_time': core_volume_time,
            'core_growth_attempts': core_growths, 'surviving_core_growths': surviving_growths,
            'event_counts': dict(events_count), 'core_growth_trace': trace}


def experiment():
    source = json.loads(Path('data/rewrite-growing-cycle-transport.json').read_text())
    rules = source['records']
    histories = []
    for j in range(1024):
        histories.append(growing_history(rules, 109600000 + j))
        if (j + 1) % 256 == 0:
            summary = {'restricted_lifetime_2': mean_se([r['time'] for r in histories]),
                       'survival_at_2': mean_se([r['right_censored'] for r in histories]),
                       'core_relationship_time': mean_se([r['core_relationship_time'] for r in histories]),
                       'surviving_core_growths': mean_se([r['surviving_core_growths'] for r in histories]),
                       'end_reason_counts': dict(Counter(r['end_reason'] for r in histories)),
                       'maximum_relationships': max(r['final_relationships'] for r in histories)}
            Path('data/rewrite-growing-core-survival.json').write_text(json.dumps({
                'scope': 'Unselected unit-rate growth and all compatible flips from the original two-row seed. Growth ancestry uses the neutral-cycle collapse map; cycle splits, mergers, or disappearance under flips end the tracked episode.',
                'horizon': 2, 'histories': histories, 'summary': summary}, indent=2) + '\n')
            print(json.dumps({'histories': len(histories), 'summary': summary}), flush=True)


if __name__ == '__main__':
    run()
    experiment()
