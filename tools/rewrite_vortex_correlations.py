"""A permutation identity for signed vortex correlations on a finite ribbon.

For any collection of closed walks on N sites, let B[f,uv] count traversals
u->v minus v->u on walk f for each unordered u<v, combining parallel steps.
Loops have zero increment. Uniformly permute a fixed multiset of cyclic
phases (counts n0,n1,n2) on the sites. Write J_uv=eps(p_v-p_u), with eps
the representative in {-1,0,1}. Then W=BJ/3 has mean zero and

  E[W_f W_g] = (2 n0 n1 n2 / (N(N-1)(N-2))) (B B^T)_fg.

Proof: disjoint-edge products have expectation zero by exchanging the two
sites of one edge. Write alpha=Pr(X!=Y) for one edge and beta=Pr(X,Y,Z all
distinct)-Pr(X=Z!=Y) for two edges traversed consecutively, sampling sites
without replacement. Reversing one edge changes the sign. With vertex-edge
incidence D the covariance of the edge increments is
(alpha+2 beta) I - beta D^T D. Closed walks have D B^T=0. Substituting the
three counts gives alpha+2 beta=18 n0 n1 n2/(N(N-1)(N-2)). With fewer than
three phase values all windings vanish identically.

Two exact references use the same observed graph. For vertex phases the
walks are the face boundaries. Distinct faces sharing a vertex of a trivalent
ribbon are adjacent, hence correlations at dual distance >=2 vanish. For
face holonomies, a walk advances by two in the cyclic list of faces across
a boundary (two closed walks for an even perimeter). The original winding is
unchanged by this representation. Nonzero reference correlation requires
two shared neighbor IDs, hence distance <=2. Permutations are arithmetic
comparisons; all actual phases and holonomies are computed from raw rewrites.

For a neutral winding field, the negative signed sum over distinct ordered
pairs equals sum_f W_f^2. We report the share of this compensation beyond
successive distances. It is a signed second moment; with several vortices
it need not lie in [0,1]. Normalize after summing moments over independent
histories, including zero-winding graphs. To locate a difference in the
total squared winding, permute the measured holonomies of the distinct
neighbors of one face at a time. Its squared winding uses the same formula
with local counts and the squared norm of its row of B. Repeated occurrences
of one neighbor keep one value. This conditions on which residues the face
can see and averages only their assignment to the boundary identities. The
sum of these marginal expectations is valid by linearity of expectation;
no jointly compatible shuffle of all neighborhoods is assumed. Uncertainties
of ratios and paired differences use their influence values across histories.

uv run --with numpy --with scipy --with sympy --with networkx python tools/rewrite_vortex_correlations.py
"""
import json
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from itertools import combinations, permutations
from math import prod, sqrt
from pathlib import Path
from random import Random
from statistics import mean, stdev

from rewrite_face_vortices import vertex_phases
from rewrite_vortex_contact import after_proposals, growth


def boundary_matrix(walks, stride):
    rows = []
    for word in walks:
        counts = Counter()
        for i, a in enumerate(word):
            b = word[(i+stride) % len(word)]
            if a != b:
                counts[min(a,b), max(a,b)] += 1 if a<b else -1
        rows.append({edge: n for edge,n in counts.items() if n})
    return rows


def winding(rows, values):
    result = []
    for row in rows:
        total = sum(n*(0,1,-1)[(values[b]-values[a]) % 3] for (a,b),n in row.items())
        assert total % 3 == 0
        result.append(total//3)
    assert sum(result) == 0
    return result


def gram(rows):
    # Faces with a possible cross term must share an unordered pair of sites.
    # Grouping by that pair avoids forming a dense face-by-face product.
    columns = defaultdict(list)
    for f,row in enumerate(rows):
        for edge,n in row.items():
            columns[edge].append((f,n))
    products = Counter()
    for entries in columns.values():
        assert sum(n for _,n in entries) == 0
        for f,n in entries:
            products[f,f] += n*n
        for (f,n),(g,k) in combinations(entries,2):
            products[f,g] += n*k
    return products


def coefficient(values):
    n = len(values)
    counts = Counter(values)
    if len(counts) < 3:
        return Fraction(0)
    return Fraction(2*prod(counts.values()), n*(n-1)*(n-2))


def representations(state):
    paths,twin,owner,holonomy,phase = vertex_phases(state)
    vertices = [[v for v,p in path] for path in paths]
    neighbors = [[owner[twin[d]] for d in path] for path in paths]
    return [(boundary_matrix(vertices,1), phase), (boundary_matrix(neighbors,2), holonomy)], neighbors


def moments(state):
    reps, neighbors = representations(state)
    first, second = [winding(rows,val) for rows,val in reps]
    assert first == second
    occupied = [(f,x) for f,x in enumerate(first) if x]
    actual = {(f,f): x*x for f,x in occupied}
    actual.update({(f,g): x*y for (f,x),(g,y) in combinations(occupied,2)})

    def radial(products, maximum=None):
        # The survey needs only distance 0, 1, 2, or >=3; two adjacency rings
        # suffice even when the graph diameter is much larger.
        bins = [0,0,0,0]
        for (f,g), value in products.items():
            if value == 0:
                continue
            if f == g:
                bins[0] += value
                continue
            d = 1 if g in adjacency[f] else 2 if adjacency[f] & adjacency[g] else 3
            assert maximum is None or d <= maximum
            bins[d] += 2*value
        assert sum(bins) == 0
        return bins

    adjacency = [set(row) for row in neighbors]
    result = [radial(actual)]
    for maximum, (rows, val) in enumerate(reps, 1):
        factor = coefficient(val)
        result.append([factor*k for k in radial(gram(rows), maximum)])
    # A boundary can visit a neighbor repeatedly. Shuffling the distinct
    # identities keeps these repetitions and their order fixed in the walk.
    rows, holonomies = reps[1]
    local = [coefficient([holonomies[a] for a in set(word)]) * sum(x*x for x in row.values())
             for row, word in zip(rows, neighbors)]
    return result, sum(local)


def compare(records):
    result = {}
    influences = {}
    radial_records, local_moments = zip(*records)
    for index,key in enumerate(('raw','permuted_vertex_phases','permuted_face_holonomies')):
        data = [[float(x) for x in r[index]] for r in radial_records]
        variance = mean(x[0] for x in data)
        result[key] = {'mean_sum_of_squared_winding': variance}
        for distance in (2,3):
            tails = [-sum(x[distance:]) for x in data]
            fraction = mean(tails)/variance
            inf = [(y-fraction*x[0])/variance for x,y in zip(data,tails)]
            influences[key,distance] = inf
            result[key][f'compensation_at_distance_at_least_{distance}'] = {
                'fraction': fraction, 'standard_error': stdev(inf)/sqrt(len(data))}
    for d in (2,3):
        inf = [a-b for a,b in zip(influences['raw',d], influences['permuted_face_holonomies',d])]
        k = f'compensation_at_distance_at_least_{d}'
        result[f'raw_minus_permuted_holonomies_at_distance_at_least_{d}'] = {
            'fraction_difference': result['raw'][k]['fraction']-result['permuted_face_holonomies'][k]['fraction'],
            'standard_error': stdev(inf)/sqrt(len(records))}
    raw = [r[0][0] for r in radial_records]
    global_moments = [float(r[2][0]) for r in radial_records]
    local_moments = list(map(float, local_moments))
    def difference(a, b):
        delta = [x-y for x,y in zip(a,b)]
        return {'mean': mean(delta), 'standard_error': stdev(delta)/sqrt(len(delta))}
    result['mean_sum_of_squared_winding_local_holonomy_permutation'] = mean(local_moments)
    result['squared_winding_differences'] = {
        'raw_minus_global': difference(raw, global_moments),
        'local_minus_global': difference(local_moments, global_moments),
        'raw_minus_local': difference(raw, local_moments)}
    return result


def calibrate():
    # Exhaust all color assignments with the observed counts on a published
    # raw eight-row state, keeping loops and parallel steps in the comparison.
    source = json.loads(Path('data/rewrite-vortex-replacement.json').read_text())
    state = tuple(map(tuple, source['preparations'][0]['initial']))
    reps,_ = representations(state)
    for rows,values in reps:
        assignments = set(permutations(values))
        observed = Counter()
        for val in assignments:
            w = winding(rows, val)
            for f,v in enumerate(w):
                for g in range(f,len(w)):
                    observed[f,g] += v*w[g]
        predicted = gram(rows)
        factor = coefficient(values)
        assert all(Fraction(v,len(assignments)) == factor*predicted[pair] for pair,v in observed.items())


def survey(n):
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    rules = [r['rhs'] for r in catalogue if r['boundary_transparent']]
    groups = [[], []]
    runs = 768
    for run in range(runs):
        # Reuse the main contact survey histories so the exposure and signed
        # comparisons refer to identical ensembles, with all populations here.
        seed = 79100000+n*1000+run
        state = growth(n,seed,rules)
        groups[0].append(moments(state))
        state = after_proposals(state, Random(seed+10000000), 6*n)
        groups[1].append(moments(state))
    return {'relationships': n, 'histories': runs, 'first_seed': 79100000+n*1000,
            'observations': [{'atom_proposals': stage*6*n, **compare(g)} for stage,g in enumerate(groups)]}


if __name__ == '__main__':
    calibrate()
    with ProcessPoolExecutor(max_workers=4) as pool:
        data = list(pool.map(survey,(16,32,64,128)))
    Path('data/rewrite-vortex-correlations.json').write_text(json.dumps(data,indent=2)+'\n')
    for row in data:
        print(row['relationships'], [obs['raw_minus_permuted_holonomies_at_distance_at_least_2'] for obs in row['observations']])
