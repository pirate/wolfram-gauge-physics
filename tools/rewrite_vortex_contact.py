"""Is vortex contact enriched after accounting for available face pairs?

Grow each connected ribbon from the two-row seed using uniformly sampled
boundary-transparent patches and uniform row choices. Observe at growth and
again after four atom proposals per atom on average (exactly 4m proposals,
m atoms). Both snapshots use actual rules. Each size and time is reported
separately; the replicate is an independent growth and rewrite history.

The comparison places two passive marks on the observed geometry. The marks
do not drive any dynamics. One reference uses all distinct faces. A second
requires each face to admit all three neighbor holonomies on at least one
stride-two orbit of its boundary: a word on just two residues has zero winding.
The three edge-disjoint domain-wall paths also require at least three units
of edge connectivity between the two marked faces. The third reference also
matches the two observed perimeters exactly, with multiplicity of boundary
darts. These are necessary restrictions. The actual windings are determined
by the geometry; permuting passive marks does not generate physical states.

Each one-pair graph contributes one contact indicator and its own fraction of
eligible pairs in contact. Averaging their paired differences weights each
graph once. The standard error measures variation among independent graphs
at that size and observation time. A reference allowing only one distance
gives no within-graph comparison between contact and separation.

uv run --with numpy --with scipy --with sympy --with networkx python tools/rewrite_vortex_contact.py
"""
import json
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from math import gcd, sqrt
from pathlib import Path
from random import Random
from statistics import mean, stdev

import networkx as nx

from rewrite_completed_transport import flips, patch_sectors
from rewrite_face_chirality import face_transport
from rewrite_face_vortices import vortices
from rewrite_growth_classification import substitute


def growth(n, seed, rules):
    rng = Random(seed)
    state = ((0, 1, 2), (1, 2, 0))
    for _ in range((n-2)//2):
        state = substitute(state, rng.randrange(len(state)), rng.choice(rules))
    return state


def pair_candidates(state, winding):
    paths, twin, owner, h = face_transport(state)
    dual = nx.Graph()
    dual.add_nodes_from(range(len(paths)))
    for dart, opposite in twin.items():
        f, g = owner[dart], owner[opposite]
        if dart < opposite and f != g:
            # Parallel atoms each carry their own unit of cut capacity.
            capacity = dual.get_edge_data(f, g, {}).get('capacity', 0)
            dual.add_edge(f, g, capacity=capacity+1)
    candidates = []
    for f, path in enumerate(paths):
        word = [h[owner[twin[d]]] for d in path]
        orbits = gcd(2, len(word))
        if any(len(set(word[j::orbits])) == 3 for j in range(orbits)):
            candidates.append(f)
    # Connectivity of at least three is an equivalence relation: any cut
    # between x and z separates x from y or y from z. Test one representative
    # per block, stopping the integer flow as soon as three paths are found.
    blocks = []
    for f in candidates:
        for block in blocks:
            flow = nx.maximum_flow_value(dual, block[0], f, capacity='capacity',
                                         flow_func=nx.algorithms.flow.edmonds_karp, cutoff=3)
            if flow >= 3:
                block.append(f)
                break
        else:
            blocks.append([f])
    signs = winding.index(1), winding.index(-1)
    perimeters = sorted(len(paths[f]) for f in signs)
    allowed = [pair for block in blocks for pair in combinations(block, 2)]
    assert tuple(sorted(signs)) in allowed
    matched = [(a, b) for a, b in allowed if sorted((len(paths[a]), len(paths[b]))) == perimeters]
    return dual, signs, allowed, matched


def face_pairs(state, winding):
    dual, signs, allowed, matched = pair_candidates(state, winding)
    size = len(dual)
    # For contact alone, no all-pairs shortest-path matrix is necessary.
    pairs = {'all_faces': (dual.number_of_edges(), size*(size-1)//2),
             'eligible_faces': (sum(dual.has_edge(*p) for p in allowed), len(allowed)),
             'eligible_faces_with_matched_perimeters': (sum(dual.has_edge(*p) for p in matched), len(matched))}
    return nx.shortest_path_length(dual, *signs), pairs


def summary(records):
    distances = Counter(row[0] for row in records)
    result = {'single_pair_graphs': len(records), 'separations': dict(sorted(distances.items()))}
    comparisons = {}
    for name in records[0][1]:
        values = []
        informative = []
        references = []
        single = 0
        for d, pairs in records:
            contact, count = pairs[name]
            expected = contact/count
            references.append(expected)
            values.append(int(d == 1)-expected)
            single += count == 1
            if 0 < contact < count:
                informative.append(values[-1])
        def difference(xs):
            return {'graphs': len(xs), 'mean': mean(xs) if xs else None,
                    'standard_error': stdev(xs)/sqrt(len(xs)) if len(xs)>1 else None}
        comparisons[name] = {'mean_reference_contact_probability': mean(references), 'only_one_pair': single,
                             'observed_minus_reference_contact': difference(values),
                             'among_graphs_allowing_both_distances': difference(informative)}
    result['reference_pairs'] = comparisons
    return result


def after_proposals(state, rng, count):
    for _ in range(count):
        v, p = divmod(rng.randrange(3*len(state)), 3)
        event = next(flips(state, atom=state[v][p]), None)
        if event is not None:
            state = event['target']
    return state


def held_out(n, rules, sample=64):
    # The acceptance criterion concerns the available comparison, independent
    # of which eligible perimeter-matched pair is chosen within the class.
    # Fixed informative sample size prevents the outcome deciding when to stop.
    seen, actual, expected = 0, 0, []
    retained_seeds = []
    base = 196100000+n*100000
    while len(expected) < sample:
        seed = base+seen
        seen += 1
        state = after_proposals(growth(n, seed, rules), Random(seed+10000000), 6*n)
        winding, _, _ = vortices(state)
        if sum(x for x in winding if x>0) != 1:
            continue
        d, pairs = face_pairs(state, winding)
        adjacent, total = pairs['eligible_faces_with_matched_perimeters']
        if 0 < adjacent < total:
            actual += int(d == 1)
            expected.append(adjacent/total)
            retained_seeds.append(seed)
    # Conditional on these geometries the passive-pair null gives independent
    # Bernoulli readings with different probabilities (Poisson-binomial law).
    law = [1.]
    for prob in expected:
        nxt = [0.]*(len(law)+1)
        for k, mass in enumerate(law):
            nxt[k] += mass*(1-prob)
            nxt[k+1] += mass*prob
        law = nxt
    return {'first_seed': base, 'growths': seen, 'graphs_allowing_both_distances': sample,
            'contacts': actual, 'retained_growth_seeds': retained_seeds,
            'expected_contacts_for_passive_pairs': sum(expected),
            'upper_tail_probability_under_passive_pair_reference': sum(law[actual:])}


def survey(n):
    bank = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    rules = [r['rhs'] for r in bank if r['boundary_transparent']]
    groups = [[], []]
    populations = [Counter(), Counter()]
    runs = 768
    for run in range(runs):
        seed = 79100000+n*1000+run
        state = growth(n, seed, rules)
        rng = Random(seed+10000000)
        for stage in (0, 1):
            if stage:
                state = after_proposals(state, rng, 6*n)
            winding, _, _ = vortices(state)
            population = sum(x for x in winding if x>0)
            populations[stage][population] += 1
            if population == 1:
                groups[stage].append(face_pairs(state, winding))
    result = {'relationships': n, 'histories': runs, 'first_growth_seed': 79100000+n*1000,
              'observations': [{'atom_proposals': stage*6*n, 'total_positive_winding': dict(sorted(count.items())),
                              **summary(rows)} for stage, (count, rows) in enumerate(zip(populations, groups))]}
    if n in (64, 128):
        result['held_out_after_four_proposals_per_atom'] = held_out(n, rules)
    return result


if __name__ == '__main__':
    assert max(map(len, patch_sectors().values())) <= 2
    with ProcessPoolExecutor(max_workers=4) as pool:
        records = list(pool.map(survey, (16, 32, 64, 128)))
    Path('data/rewrite-vortex-contact.json').write_text(json.dumps(records, indent=2)+'\n')
    for entry in records:
        for obs in entry['observations']:
            print(entry['relationships'], obs['atom_proposals'], obs['separations'],
                  obs['reference_pairs']['eligible_faces_with_matched_perimeters'])
