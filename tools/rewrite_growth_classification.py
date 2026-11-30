#!/usr/bin/env python3
"""Exhaust the minimal paired-incidence growth extensions.

The catalogue is a declared class of possible new rules, not an installed
physical law. The old boundary appears once in the same port types, and
each fresh atom appears twice. All connected minimal outputs are retained.
"""
import itertools
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

from rewrite_shared_incidence import incidence, ribbon


def pairings(items):
    if not items:
        yield ()
        return
    a, *rest = items
    for j, b in enumerate(rest):
        for tail in pairings(rest[:j]+rest[j+1:]):
            yield ((a, b),)+tail


def boundary_canonical(state):
    best = None
    for order in itertools.permutations(state):
        names = {0: 0, 1: 1, 2: 2}
        candidate = tuple(tuple(names.setdefault(v, len(names)) for v in edge) for edge in order)
        if best is None or candidate < best:
            best = candidate
    return best


def cycle_normalize(cycle):
    return min(cycle[j:]+cycle[:j] for j in range(len(cycle))) if cycle else ()


def boundary_signature(state):
    atoms = {}
    for i, edge in enumerate(state):
        for j, v in enumerate(edge):
            atoms.setdefault(v, []).append(3*i+j)
    sigma = {3*i+j: 3*i+(j+1)%3 for i in range(len(state)) for j in range(3)}
    alpha = {}
    boundary_darts = {}
    for v, darts in atoms.items():
        if v < 3:
            assert len(darts) == 1
            alpha[darts[0]] = darts[0]
            boundary_darts[darts[0]] = v
        else:
            assert len(darts) == 2
            a, b = darts
            alpha[a], alpha[b] = b, a
    face = {i: sigma[alpha[i]] for i in sigma}
    unused, traces, empty = set(face), [], 0
    while unused:
        cursor, trace = min(unused), []
        while cursor in unused:
            unused.remove(cursor)
            if cursor in boundary_darts:
                trace.append(boundary_darts[cursor])
            cursor = face[cursor]
        if trace:
            traces.append(cycle_normalize(tuple(trace)))
        else:
            empty += 1
    return tuple(sorted(traces)), empty


def generate():
    catalogue = set()
    parents = (0, 3, 6)
    children = (1, 2, 4, 5, 7, 8)
    for x in parents:
        for a, b in itertools.permutations(children, 2):
            free = tuple(i for i in range(9) if i not in (x, a, b))
            for pairs in pairings(free):
                slots = [-1]*9
                slots[x], slots[a], slots[b] = 0, 1, 2
                for atom, (i, j) in enumerate(pairs, 3):
                    slots[i] = slots[j] = atom
                raw = tuple(tuple(slots[3*i:3*i+3]) for i in range(3))
                catalogue.add(boundary_canonical(raw))
    return sorted(catalogue)


def substitute(state, occurrence, rule):
    old = state[occurrence]
    fresh = max(v for edge in state for v in edge)+1
    names = {i: old[i] for i in range(3)}
    names.update({i: fresh+i-3 for i in range(3, 6)})
    return tuple(edge for j, edge in enumerate(state) if j != occurrence)+tuple(
        tuple(names[v] for v in edge) for edge in rule)


def cycles(permutation):
    unseen, count = set(range(len(permutation))), 0
    while unseen:
        cursor = min(unseen)
        count += 1
        while cursor in unseen:
            unseen.remove(cursor)
            cursor = permutation[cursor]
    return count


def boundary_permutation(signature):
    result = list(range(3))
    for cycle in signature:
        for a, b in zip(cycle, cycle[1:]+cycle[:1]):
            result[a] = b
    return tuple(result)


def genus_change(signature, empty, context):
    tau = boundary_permutation(signature)
    source = (1, 2, 0)
    difference = empty+cycles(tuple(tau[context[i]] for i in range(3)))-cycles(tuple(source[context[i]] for i in range(3)))
    assert (1-difference) % 2 == 0
    return (1-difference)//2


def context_permutation(state, occurrence):
    darts = {}
    for i, edge in enumerate(state):
        for j, v in enumerate(edge):
            darts.setdefault(v, []).append(3*i+j)
    alpha = {}
    for a, b in darts.values():
        alpha[a], alpha[b] = b, a
    sigma = {3*i+j: (3*i+j if i == occurrence else 3*i+(j+1)%3)
             for i in range(len(state)) for j in range(3)}
    boundary = {3*occurrence+j: j for j in range(3)}
    result = []
    for start in boundary:
        cursor = sigma[alpha[start]]
        while cursor not in boundary:
            cursor = sigma[alpha[cursor]]
        result.append(boundary[cursor])
    assert sorted(result) == [0, 1, 2]
    return tuple(result)


def classify(rule):
    info = incidence(rule)
    signature, empty = boundary_signature(rule)
    parents = Counter(edge[0] for edge in rule)
    fresh_imbalances = sorted(2*parents[v]-2 for v in range(3, 6))
    self_paired = sum(sum(v in edge for edge in rule) == 1 for v in range(3, 6))
    return {'rhs': rule, 'components': info['components'],
            'boundary_signature': signature, 'boundary_free_faces': empty,
            'fresh_port_imbalances': fresh_imbalances,
            'self_paired_fresh_atoms': self_paired,
            'boundary_transparent': signature == ((0, 1, 2),) and empty == 1}


def run():
    all_rules = generate()
    rows = [classify(rule) for rule in all_rules]
    connected = [row for row in rows if row['components'] == 1]
    for row in connected:
        assert len(row['boundary_signature'])+row['boundary_free_faces'] == 2
    examples = {'planar_theta': ((0, 1, 2), (1, 0, 2)),
                'toroidal_theta': ((0, 1, 2), (1, 2, 0)),
                'planar_self_paired': ((0, 1, 0), (1, 2, 2))}
    for row in connected:
        row['context_genus_changes'] = {}
        row['all_interface_genus_changes'] = [genus_change(row['boundary_signature'], row['boundary_free_faces'], context)
                                               for context in itertools.permutations(range(3))]
        assert (set(row['all_interface_genus_changes']) == {0}) == row['boundary_transparent']
        for name, state in examples.items():
            before = ribbon(state)
            changes = []
            for occurrence in range(len(state)):
                after_state = substitute(state, occurrence, row['rhs'])
                after = ribbon(after_state)
                delta = after['orientable_thickening_genus']-before['orientable_thickening_genus']
                changes.append(delta)
                assert delta == genus_change(row['boundary_signature'], row['boundary_free_faces'],
                                             context_permutation(state, occurrence))
                assert incidence(after_state)['incidence_cycle_rank'] == incidence(state)['incidence_cycle_rank']+1
                if row['boundary_transparent']:
                    assert delta == 0 and after['boundary_cycles'] == before['boundary_cycles']+1
            row['context_genus_changes'][name] = changes
    signature_counts = Counter((str(row['boundary_signature']), row['boundary_free_faces']) for row in connected)
    imbalance_counts = Counter(tuple(row['fresh_port_imbalances']) for row in connected)
    transparent = [row for row in connected if row['boundary_transparent']]
    context_counts = {name: dict(Counter(delta for row in connected for delta in row['context_genus_changes'][name]))
                      for name in examples}
    interfaces = []
    for context in itertools.permutations(range(3)):
        values = [genus_change(row['boundary_signature'], row['boundary_free_faces'], context) for row in connected]
        interfaces.append({'context_permutation': context, 'genus_change_counts': dict(Counter(values)),
                           'mean_change_per_growth_under_uniform_connected_rule_choice': str(Fraction(sum(values), len(values)))})
    result = {'scope': 'Complete anchored 1-to-3 catalogue with three pairwise-used fresh atoms; '
                       'all connected outputs retained before boundary classification. Not an installed dynamics.',
              'assumptions': ['three distinct fixed boundary atoms x,a,b', 'old parent and child port types retained',
                              'each boundary atom occurs once', 'each fresh atom occurs exactly twice',
                              'outputs equivalent only by fresh-atom renaming and relationship order'],
              'all_output_classes': len(rows), 'connected_output_classes': len(connected),
              'boundary_transparent_classes': len(transparent),
              'boundary_signature_counts': [{'signature': s, 'boundary_free_faces': f, 'count': c}
                                            for (s, f), c in sorted(signature_counts.items())],
              'fresh_imbalance_counts': [{'imbalances': q, 'count': c} for q, c in sorted(imbalance_counts.items())],
              'transparent_imbalance_counts': [{'imbalances': q, 'count': c}
                                              for q, c in sorted(Counter(tuple(r['fresh_port_imbalances']) for r in transparent).items())],
              'context_genus_change_counts_over_rules_and_occurrences': context_counts,
              'interface_sewing_table': interfaces,
              'example_raw_genus_drifts_with_unit_growth_clock_per_relation': {
                  name: {'context_permutations': [context_permutation(state, i) for i in range(len(state))],
                         'genus': ribbon(state)['orientable_thickening_genus'], 'relationships': len(state),
                         'exact_drift': str(Fraction(sum(delta*count for delta, count in context_counts[name].items()), len(connected)))}
                  for name, state in examples.items()},
              'connected_rules': connected,
              'disconnected_rules': [row for row in rows if row['components'] != 1]}
    Path('data/rewrite-growth-classification.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({key: value for key, value in result.items() if key not in ('connected_rules', 'disconnected_rules')}, indent=2))


if __name__ == '__main__':
    run()
