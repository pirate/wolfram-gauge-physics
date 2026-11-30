"""Vortex winding of a vertex phase determined by cyclic-port face holonomy.

At a trivalent vertex v take p(v) = sum of its three incident face holonomies
mod 3, counting corners with multiplicity. This phase is a readout of the raw
ribbon, with no independently updated spin. For a directed dart d from v to w,
take j(d) to be the unique member of {-1,0,1} representing p(w)-p(v). On the
oriented boundary of a face f the faces to either side of d occur at both ends;
they cancel, leaving the difference between the next and previous neighbors'
face holonomies. Thus sum(j)/3 around f is exactly its separation-two winding.
These edge differences determine the vertex phase up to one additive constant
on a connected graph.

By telescoping mod 3 this is an integer vortex winding. Since j reverses under
dart reversal, every set R of faces obeys the discrete Stokes identity
3 sum_{f in R} winding(f) = sum_{oriented boundary of R} j. In particular
the whole closed ribbon is neutral and |sum_R winding| <= |boundary R|/3.
This is the usual principal-difference definition of lattice vorticity, here
applied to a phase derived from the rewrite. The identity is kinematic. Its
occurrence and the production and displacement of winding under actual flips
are separate dynamical questions. For a comparison with pair dynamics in a
three-state lattice system see Szabo, Santos and Mendes,
https://doi.org/10.1103/PhysRevE.60.3776.

Run from the repository root with
uv run --with numpy --with scipy --with sympy --with networkx python tools/rewrite_face_vortices.py
"""
import json
from collections import Counter, deque
from fractions import Fraction
from pathlib import Path

from rewrite_completed_transport import flips
from rewrite_face_chirality import face_transport
from rewrite_face_curvature import transported_face_labels


def vertex_phases(state):
    paths, twin, owner, holonomy = face_transport(state)
    phase = [sum(holonomy[owner[v, p]] for p in range(3)) % 3 for v in range(len(state))]
    return paths, twin, owner, holonomy, phase


def vortices(state):
    paths, twin, owner, holonomy, phase = vertex_phases(state)
    winding, adjacency = [], []
    for path in paths:
        neighbors = [owner[twin[d]] for d in path]
        circulation = 0
        for k, (v, port) in enumerate(path):
            w, _ = twin[v, port]
            step = (phase[w]-phase[v]) % 3
            assert step == (holonomy[neighbors[(k+1) % len(path)]] - holonomy[neighbors[k-1]]) % 3
            circulation += (0, 1, -1)[step]
        assert circulation % 3 == 0
        winding.append(circulation // 3)
        adjacency.append(set(neighbors))
    assert sum(winding) == 0
    return winding, owner, adjacency


def distance(adjacency, start, end):
    pending = deque([(start, 0)])
    seen = {start}
    while pending:
        vertex, depth = pending.popleft()
        if vertex == end:
            return depth
        for neighbor in adjacency[vertex] - seen:
            seen.add(neighbor)
            pending.append((neighbor, depth+1))
    raise ValueError('disconnected dual graph')


def after_pair_birth(births):
    # Condition on a one-pair birth from the same zero-winding preparation.
    # Equal-rate raw matches make the first choice uniform over its births;
    # each resulting state has its own number of possible next matches.
    probability = Counter()
    witness = None
    for birth, before, owner, initial_separation in births:
        outcomes = Counter()
        for event in flips(birth['target']):
            target, target_owner, adjacency = vortices(event['target'])
            population = sum(x for x in target if x > 0)
            touches = any(before[owner[v, p]] for v in event['consumed_vertices'] for p in range(3))
            if population == 1:
                separation = distance(adjacency, target.index(1), target.index(-1))
                outcome = 'increased_separation' if separation > initial_separation else 'one_pair'
                if outcome == 'increased_separation' and witness is None:
                    labels = transported_face_labels(owner, event, target_owner)
                    displacement = [distance(adjacency, labels[before.index(sign)], target.index(sign))
                                    for sign in (1, -1)]
                    witness = {'birth_removed_atom': birth['removed_atom'],
                               'next_removed_atom': event['removed_atom'], 'next_kind': event['kind'],
                               'dual_distances': [initial_separation, separation],
                               'positive_negative_displacement': displacement,
                               'consumes_vertex_on_preexisting_vortex_face': touches}
            else:
                outcome = 'annihilation' if population == 0 else 'more_winding'
            outcomes[touches, outcome] += 1
        matches = sum(outcomes.values())
        for key, n in outcomes.items():
            probability[key] += Fraction(n, len(births)*matches)
    assert sum(probability.values()) == 1
    return {'birth_matches': len(births), 'next_match_probabilities': [
        {'consumes_vertex_on_preexisting_vortex_face': touches, 'outcome': outcome, 'probability': str(p)}
        for (touches, outcome), p in sorted(probability.items())], 'separation_witness': witness}


def analyze(ensemble):
    state = tuple(map(tuple, ensemble['example_final_state']))
    winding, owner, _ = vortices(state)
    population = sum(x for x in winding if x > 0)
    rates, movements = Counter(), Counter()
    birth = None
    births = []
    for event in flips(state):
        target, target_owner, adjacency = vortices(event['target'])
        after = sum(x for x in target if x > 0)
        rates[after-population] += 1
        if after != 1:
            continue
        positive, negative = target.index(1), target.index(-1)
        if population == 0:
            # All final winding came from this flip. Keep the most separated
            # neutral pair among its exits; the two signs are unambiguous.
            separation = distance(adjacency, positive, negative)
            births.append((event, target, target_owner, separation))
            if birth is None or separation > birth['dual_distance']:
                birth = {'removed_atom': event['removed_atom'], 'kind': event['kind'],
                         'consumed_vertices': event['consumed_vertices'], 'dual_distance': separation,
                         'target_positive_face': positive, 'target_negative_face': negative}
        if population == 1:
            # The surviving darts identify old and new faces. This measures
            # displacement between two readings without choosing a defect path.
            labels = transported_face_labels(owner, event, target_owner)
            dp = distance(adjacency, labels[winding.index(1)], positive)
            dn = distance(adjacency, labels[winding.index(-1)], negative)
            movements[dp, dn] += 1
    return {'rule_bank': ensemble['rule_bank'], 'gamma': ensemble['gamma'], 'relationships': len(state),
            'face_winding_counts': dict(sorted(Counter(winding).items())),
            'positive_winding_change_rates': dict(sorted(rates.items())),
            'single_pair_displacement_rates': [{'positive': a, 'negative': b, 'rate': n}
                                                for (a, b), n in sorted(movements.items())],
            'birth_from_zero_winding': birth,
            'conditioned_on_single_pair_birth': after_pair_birth(births) if births else None}


if __name__ == '__main__':
    growth = json.loads(Path('data/rewrite-annular-growth.json').read_text())
    records = [analyze(e) for e in growth['ensembles']]
    Path('data/rewrite-face-vortices.json').write_text(json.dumps(records, indent=2)+'\n')
    for row in records:
        print(row['rule_bank'], row['gamma'], row['face_winding_counts'], row['positive_winding_change_rates'])
