"""First contact from a trackable vortex pair at dual distance two.

Keep every unit-rate raw match. A pair leaves the measured shell by reaching
a different separation, losing one-pair winding, or losing the one-sign
transport criterion. Blocked atom proposals are equivalent to idle time.
For an inward exit also measure distance on the new geometry with the old
signs transported. This distinguishes the contribution to distance made by
the last geometry change from that made by the new sign reading.

Let K be minus the killed generator and B the exit rate matrix. The first
exit probabilities solve K H = B. Unexpanded shell states have a separate
absorbing column: assigning all its probability to an outcome, or none,
bounds its true probability for unrestricted future evolution. Exact
integer iteration rounded outwards encloses H. Proportional boundary flux
pi_i B_ia gives the stationary entrance law when reproducing a crossing
of the same boundary bonds in reverse, since paired matches are reversible.
This differs from sampling the prepared initial state or a random graph.

The support of a single flip can also be bounded without probabilities.
Let C be the faces at its two consumed vertices. Surviving darts identify
these same faces on both sides of the flip. Only faces in C change length,
and only these faces change their boundary words of neighboring face
identities. On a face outside C and its immediate dual neighbors, every
entry of the word retains its holonomy, so its winding stays fixed. The
four corners have dual diameter at most two on either side. Thus a pair
created out of zero winding, or completely erased in one flip, has dual
separation at most four on the side on which it exists. This is an upper
bound. Any two distinct corners share an edge in at least one of the two
snapshots: the perimeter and the old and new diagonals make a complete graph
on the four corners, with identifications allowed. All edges to faces outside
C survive. Thus at least one of the before/after distances between the same
two affected faces is at most three. A single forward flip from a grown zero-winding ribbon below creates
a pair three steps apart, so the maximum is at least three.

uv run --with numpy --with scipy --with sympy --with networkx python tools/rewrite_vortex_first_contact.py
"""
import json
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
from random import Random

import numpy as np
import sympy as sp
from scipy.sparse import csr_matrix

from rewrite_completed_transport import flips, patch_sectors
from rewrite_face_curvature import pointed_orders, ribbon_key, transported_face_labels
from rewrite_face_vortices import distance, vortices
from rewrite_growth_classification import boundary_canonical, substitute
from rewrite_vortex_motion import displacement
from rewrite_vortex_replacement import ordering


def classify(event, winding, owner):
    signed = winding.index(1), winding.index(-1)
    moved, result = displacement(event, winding, owner)
    if result is None:
        return moved
    z, _, adjacency, labels = result
    end = distance(adjacency, z.index(1), z.index(-1))
    old_faces = distance(adjacency, *(labels[f] for f in signed))
    # A flip exchanges the diagonal of a quadrilateral. A shortest dual
    # path using the lost diagonal can detour along two surviving sides.
    assert abs(old_faces-2) <= 1 and abs(end-old_faces) <= int(moved != 0)
    if end == 2:
        return 'within'
    if end == 1:
        return 'contact_by_geometry' if old_faces == 1 else 'contact_by_motion'
    return 'larger_separation'


def exit_bounds(rows, exits, m):
    labels = sorted({key for counts in exits for key in counts})
    n = len(rows)
    pos = [0]
    destinations, mult = [], []
    for row in rows:
        destinations.extend(row.keys())
        mult.extend(row.values())
        pos.append(len(mult))
    live = csr_matrix((np.asarray(mult, dtype=np.int64), destinations, pos), shape=(n, n))
    b = np.asarray([[row[k] for k in labels] for row in exits], dtype=np.int64)
    assert np.array_equal(np.asarray(live.sum(axis=1)).ravel()+b.sum(axis=1), np.full(n, m))
    # Rounding bounds all numerical errors, while the frontier column
    # bounds unresolved paths. The two sources of uncertainty are distinct.
    scale = 1 << 54
    assert m*(scale+1) < np.iinfo(np.int64).max
    low, high = np.zeros_like(b), np.full_like(b, scale)
    while np.max(high-low) > 256:
        low = (live @ low + scale*b)//m
        high = (live @ high + scale*b + m-1)//m
    return labels, low, high, scale


def explore(initial, limit=1024):
    start = ordering(initial)[0]
    states, index = [start], {start: 0}
    rows, exits, weights = [], [], []
    witness = None
    initial_matches = 0
    m = len({a for r in start for a in r})
    for i, state in enumerate(states):
        winding, owner, adjacency = vortices(state)
        assert distance(adjacency, winding.index(1), winding.index(-1)) == 2
        live, out = Counter(), Counter()
        matches = 0
        for event in flips(state):
            matches += 1
            channel = classify(event, winding, owner)
            if channel != 'within':
                out[channel] += 1
                if i == 0 and channel == 'annihilation' and witness is None:
                    # A literal inverse on the new diagonal creates a separated
                    # pair from zero winding in ONE event. Fresh names change.
                    reverse, = flips(event['target'], atom=event['fresh_atom'])
                    assert ordering(reverse['target'])[0] == start
                    touched = {owner[v,p] for v in event['consumed_vertices'] for p in range(3)}
                    witness = {'removed_atom_in_canonical_preparation': event['removed_atom'],
                               'kind': event['kind'], 'inverse_removed_atom': reverse['removed_atom'],
                               'initial_sign_distances_to_incident_faces': [
                                   min(distance(adjacency, winding.index(sign), f) for f in touched)
                                   for sign in (1, -1)]}
                continue
            target = ordering(event['target'])[0]
            if target not in index:
                if len(states) == limit:
                    out['frontier'] += 1
                    continue
                index[target] = len(states)
                states.append(target)
            live[index[target]] += 1
        if i == 0:
            initial_matches = matches
        if matches < m:
            live[i] += m-matches
        rows.append(live)
        exits.append(out)
        weights.append(Fraction(1, pointed_orders(state).count(state)))
    for i, row in enumerate(rows):
        assert all(weights[i]*n == weights[j]*rows[j][i] for j, n in row.items())

    labels, low, high, scale = exit_bounds(rows, exits, m)
    def bounds(distribution, outcomes, include_frontier=True):
        cols = [j for j,k in enumerate(labels) if k in outcomes]
        unknown = [labels.index('frontier')] if include_frontier and 'frontier' in labels else []
        mass = sum(distribution)
        lo = sum(w*int(sum(x[cols])) for w,x in zip(distribution,low))
        hi = sum(w*int(sum(x[cols+unknown])) for w,x in zip(distribution,high))
        return [str(Fraction(lo, scale*mass)), str(min(Fraction(1), Fraction(hi, scale*mass)))]
    contact = ('contact_by_geometry', 'contact_by_motion')
    root = [int(i == 0) for i in range(len(states))]
    result = {'explored_shell_states': len(states), 'closed_shell': 'frontier' not in labels,
              'initial_eligible_matches': initial_matches, 'first_match_exit_rates': dict(sorted(exits[0].items())),
              'first_boundary_probabilities_in_explored_shell': {k: bounds(root, (k,), False) for k in labels},
              'contact_before_loss_or_further_separation': bounds(root, contact),
              'annihilation_before_a_distance_change_or_loss_of_identity': bounds(root, ('annihilation',)),
              'direct_annihilation_witness': witness}
    if len(states) <= 32:
        # The first row of the Green function is the expected time spent in
        # each shell state. Multiplication by actual exit rates gives exact
        # rational splitting probabilities and summation gives residence time.
        kernel = m*sp.eye(len(states))
        for i, row in enumerate(rows):
            for j, value in row.items():
                kernel[i,j] -= value
        times = kernel.T.inv()[:, 0]
        exact = {k: sum(t*ex[k] for t,ex in zip(times,exits)) for k in labels}
        assert sum(exact.values()) == 1
        for k, value in exact.items():
            lo, hi = map(Fraction, result['first_boundary_probabilities_in_explored_shell'][k])
            assert lo <= Fraction(int(value.p), int(value.q)) <= hi
        result['exact_exit_probabilities'] = {k: str(p) for k, p in exact.items()}
        result['exact_mean_time_to_first_boundary'] = str(sum(times))
    if result['closed_shell']:
        # The entrance weights apply to complete shells. An artificial
        # frontier would omit equilibrium entrances from the missing states.
        entry = [w*sum(ex[k] for k in contact) for w,ex in zip(weights,exits)]
        if sum(entry):
            result['contact_before_loss_or_further_separation_after_stationary_entry_from_contact'] = bounds(entry, contact)
    return result


def sample_history(n, trial, bank):
    rng = Random(4380000+n*10000+trial)
    history = []
    for rows in range(2, n, 2):
        history.append((rng.randrange(rows), rng.choice(bank)))
    return history


def prepare(history, catalogue):
    state = ((0, 1, 2), (1, 2, 0))
    for site, rule in history:
        state = substitute(state, site, catalogue[rule]['rhs'])
    return state


def one_patch_variants(history, catalogue, bank):
    reference = ribbon_key(prepare(history, catalogue))
    seen = set()
    for step, (site, k) in enumerate(history):
        patch = tuple(map(tuple, catalogue[k]['rhs']))
        # Cycle individual triples, retaining cyclic order and the labelled
        # boundary. The original catalogue decides which RHSs are legal.
        variants = {boundary_canonical(tuple(row[p:]+row[:p] for row,p in zip(patch, shifts)))
                    for shifts in product(range(3), repeat=3)}
        for rule in bank:
            if tuple(map(tuple,catalogue[rule]['rhs'])) not in variants:
                continue
            changed = list(history)
            changed[step] = site, rule
            state = prepare(changed, catalogue)
            key = ordering(state)[0]
            if key in seen or ribbon_key(state) != reference:
                continue
            seen.add(key)
            yield step, rule, state


def separated_birth(catalogue, bank):
    # Search found this preparation after growth alone. Replay site and RHS
    # choices on the seed so the separation is measured on a physical history.
    seed, n = 1087010536, 64
    rng = Random(seed)
    history = [(rng.randrange(size), rng.choice(bank)) for size in range(2,n,2)]
    state = prepare(history,catalogue)
    before, old_owner, old_adjacency = vortices(state)
    assert not any(before)
    event, = flips(state, atom=90)
    after, new_owner, adj = vortices(event['target'])
    assert sorted(x for x in after if x) == [-1,1]
    separation = distance(adj, after.index(1), after.index(-1))
    labels = transported_face_labels(old_owner, event, new_owner)
    inverse_labels = {v:k for k,v in labels.items()}
    before_distance = distance(old_adjacency, *(inverse_labels[after.index(s)] for s in (1,-1)))
    assert before_distance == separation == 3
    inverse, = flips(event['target'], atom=event['fresh_atom'])
    assert not any(vortices(inverse['target'])[0]) and ordering(inverse['target'])[0] == ordering(state)[0]
    return {'relationships': n, 'growth_seed': seed, 'growth': history,
            'removed_atom': event['removed_atom'], 'kind': event['kind'],
            'inverse_removed_atom': event['fresh_atom'], 'separation_at_birth': separation,
            'distance_between_the_same_faces_before_birth': before_distance}


def run():
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    bank = [i for i,r in enumerate(catalogue) if r['boundary_transparent']]
    examples = []
    # These are distance-two preparations selected from growth searches, not
    # a frequency survey. The two size-24 examples allow a same-size comparison.
    for n, trial in ((20, 2000), (24, 172), (24, 2264), (32, 34)):
        history = sample_history(n, trial, bank)
        state = prepare(history, catalogue)
        result = {'relationships': n, 'growth': history, **explore(state)}
        if n == 20:
            result['same_ribbon_single_patch_variants'] = [
                {'growth_step': step, 'replacement_rule': rule, **explore(s)}
                for step, rule, s in one_patch_variants(history, catalogue, bank)]
        examples.append(result)
        print(n, trial, result['explored_shell_states'], result['contact_before_loss_or_further_separation'], flush=True)
    motion = json.loads(Path('data/rewrite-vortex-motion.json').read_text())
    initial = tuple(map(tuple,motion['initial']))
    record = motion['complete_replacement_witness']
    step = next(x['flip'] for x in record['distance_changes'] if x['after_sign_readout'] == 2)
    for atom in record['removed_atoms'][:step]:
        initial = next(flips(initial, atom=atom))['target']
    return {'growth_preparations': examples, 'separated_pair_birth': separated_birth(catalogue, bank),
            'published_motion_history': {'after_flip': step, **explore(initial)}}


if __name__ == '__main__':
    assert max(map(len, patch_sectors().values())) <= 2
    result = run()
    Path('data/rewrite-vortex-first-contact.json').write_text(json.dumps(result, indent=2)+'\n')
