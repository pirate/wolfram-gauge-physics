"""Exact reinforcement of face perimeters under transparent ternary growth.

For an existing face f let x_f be the row of its three counts of outgoing
darts by port. A transparent substitution has one arc of new darts replacing
each corner p of the old row and one entirely new face. Read the 3-by-3
arc count matrix A and birth row u directly from that patch. Write R=E[A]-I.
Under uniform choice of the relationship to expand, with n relationships,

  E[x_f(n+2) | state] = x_f(n) (I+R/n).

This includes repeated visits to one vertex: each corner contributes when
its vertex is chosen. For a strictly positive right eigenvector v with
eigenvalue rho, Y_f=x_f v divided by the product of (1+rho/n) since birth
is a nonnegative martingale. For a face present at fixed size, E[Y_f]
therefore grows as n^(rho/2). Positivity compares Y_f to its perimeter
above and below by fixed constants.

For S=sum_f Y_f^2, expansion of the square gives
  E[S(n+2) | state] = (1+2 rho/n) S(n) + b(state),
where b is bounded above (a patch has nine darts) and bounded away from
zero (a new face is born). Hence E[S] is of order n^rho for rho>1 and
n log n for rho=1, by variation of constants and the harmonic sum.
A uniform boundary dart sees mean perimeter sum_f d_f^2/(3n) on a state.
Its ensemble expectation grows as n^(rho-1) or log n respectively.
For the uniform 49-rule bank, rho=(37+sqrt(1383))/49. Since rho<2,
Pr(max d_f >= epsilon n) <= E[sum d_f^2]/(epsilon n)^2 tends to zero.
For both the uniform bank and the triangular subset, each old corner has
positive probability p of touching the new face. A face with d darts is
present on at least d/3 different rows. So its chance of gaining a new
distinct neighbor at the next birth is at least min(p)*d/(3n). Every old
adjacency survives: the two darts of each preexisting atom keep their
material face labels. For a face born at size b, the eigenvector product
gives E[d(n)] comparable to (n/b)^(rho/2) uniformly. Summing the birth
probabilities gives E[u(n)] >= c ((n/b)^(rho/2)-1), up to fixed constants,
for its distinct neighbor count u. Since d>=u, E[d u]>=E[u]^2.
Summing over b up to a sufficiently small fixed fraction of n gives the
same lower order as E[sum d^2]; that sum also bounds E[sum d u] above.
Thus a random dart sees order n^(rho-1) distinct neighboring faces under
the full bank, and order log n under triangular births. Repeated edges
alone cannot explain this growth.

For a uniform proposed flip, its four corner faces are the owners of its
two darts and the cyclic predecessors of those darts, with multiplicity.
Only these faces and their neighbors can change winding in that flip.
The mean size of this set is bounded below by the random-dart neighbor
mean and above by four times that mean plus four: each of the four corners
is marginally a uniform dart when the atom is randomly oriented. This is
the size of the region to inspect before deciding whether a flip is
blocked and which readings actually change. The number of changed
windings is bounded above by it. These statements use pure growth for
the distribution of input graphs; repeated flips can change that law.

The finite-size second moment also closes exactly. Let G=sum x_f^T x_f,
and K count vertices by the equality pattern of their three face IDs
(five set partitions). Other vertices retain their pattern when one is
expanded. A chosen vertex's offspring patterns use just its old pattern
and the patch. Write T for the mean net offspring-count matrix. For old
pattern p, U_p averages the sum of outer products of the three old-face
increments collected by face identity, plus the birth outer product.
Then E[K'|state]=K+KT/n and
  E[G'|state] = G + (R^T G + G R + sum_p K_p U_p)/n.
This linear recurrence propagates ensemble means exactly. Published large
finite-size values evaluate it in floating point. Raw histories below
grow actual atom triples and independently trace their face cycles.

uv run --with numpy --with scipy --with sympy --with networkx python tools/rewrite_face_perimeter_growth.py
"""
import json
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from math import sqrt
from pathlib import Path
from random import Random

import numpy as np
import sympy as sp

from rewrite_growth_topology import face_cycles, mean_se


PATTERNS = ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(0,1,2))
SIZES = (32,128,512,2048,8192,32768)


def pattern(labels):
    first = {}
    return tuple(first.setdefault(a,len(first)) for a in labels)


def patch(rule):
    ends = defaultdict(list)
    for v,row in enumerate(rule):
        for p,a in enumerate(row):
            ends[a].append((v,p))
    def rotate(d):
        return d[0],(d[1]+1)%3
    twin = {x:y for pair in ends.values() if len(pair)==2 for x,y in (pair,pair[::-1])}
    owner,outs = {},[]
    for p in range(3):
        # Enter through the preceding boundary leg. Transparency makes the
        # first external dart reached the leg p; that dart replaces the old p.
        d = rotate(ends[(p-1)%3][0])
        while d in twin:
            assert d not in owner
            owner[d] = p
            d = rotate(twin[d])
        assert d==ends[p][0] and d not in owner
        owner[d] = p
        outs.append(d)
    fresh = {(v,p) for v in range(3) for p in range(3)}-owner.keys()
    d = start = min(fresh)
    while d not in owner:
        owner[d] = 3
        d = rotate(twin[d])
    assert d==start and len(owner)==9
    owners = [[owner[v,p] for p in range(3)] for v in range(3)]
    return owners, outs


def kernels(rules):
    drift = np.zeros((3,3),dtype=int)
    change = np.zeros((5,5),dtype=int)
    noise = np.zeros((5,3,3),dtype=int)
    lengths = Counter()
    attach = np.zeros(3,dtype=int)
    for rule in rules:
        owners,_ = patch(rule)
        counts = np.asarray([[sum(row[q]==p for row in owners) for q in range(3)] for p in range(4)])
        # Across each fresh atom its two darts carry the two incident
        # face labels. Birth gives at most one new neighbor per old face.
        sides = defaultdict(list)
        for v,row in enumerate(rule):
            for q,a in enumerate(row):
                if a>=3:
                    sides[a].append(owners[v][q])
        for port in range(3):
            attach[port] += any(set(pair)=={3,port} for pair in sides.values())
        increment = counts[:3]-np.eye(3,dtype=int)
        drift += increment
        lengths[int(counts[3].sum())] += 1
        for j,old in enumerate(PATTERNS):
            faces = old+(3,)
            change[j,j] -= 1
            for row in owners:
                new = pattern(faces[k] for k in row)
                change[j,PATTERNS.index(new)] += 1
            for f in set(old):
                v = sum(increment[p] for p in range(3) if old[p]==f)
                noise[j] += np.outer(v,v)
            noise[j] += np.outer(counts[3],counts[3])
    return drift,change,noise,lengths,attach


def prediction(rules, sizes):
    drift,change,noise,lengths,attach = kernels(rules)
    exact = sp.Matrix(drift)/len(rules)
    rho = max(exact.eigenvals(),key=float)
    r,t,u = (x/len(rules) for x in (drift,change,noise))
    oldest = np.array([2.,2.,2.])
    g = np.outer(oldest,oldest)
    k = np.array([2.,0.,0.,0.,0.])
    record = []
    for n in range(2,max(sizes)+1,2):
        if n in sizes:
            record.append({'relationships':n,'mean_seed_face_perimeter':oldest.sum(),
                           'mean_perimeter_at_a_uniform_dart':g.sum()/(3*n)})
        g += (r.T@g+g@r+np.einsum('i,ijk->jk',k,u))/n
        k += k@t/n
        oldest += oldest@r/n
    return {'rule_count':len(rules), 'birth_perimeter_counts':dict(sorted(lengths.items())),
            'birth_adjacency_by_old_corner':[str(sp.Rational(int(k),len(rules))) for k in attach],
            'mean_port_increment':[[str(exact[i,j]) for j in range(3)] for i in range(3)],
            'largest_eigenvalue':str(rho), 'seed_face_exponent':float(rho/2),
            'predictions':record}


def raw(job):
    rules,seed = job
    rng = Random(seed)
    outcomes = [patch(r)[1] for r in rules]
    state = [(0,1,2),(1,2,0)]
    tag = (0,0)
    fresh = 3
    result = []
    for n in SIZES:
        while len(state)<n:
            v = rng.randrange(len(state))
            i = rng.randrange(len(rules))
            names = (*state[v],fresh,fresh+1,fresh+2)
            new = [tuple(names[a] for a in row) for row in rules[i]]
            if v==tag[0]:
                # Follow one actual boundary dart through the substitution.
                # The other faces and their perimeters are reconstructed from
                # raw triples only, without propagating any analytical moments.
                child,port = outcomes[i][tag[1]]
                tag = ((v,len(state),len(state)+1)[child],port)
            fresh += 3
            state[v] = new[0]
            state.extend(new[1:])
        _,ids,lengths = face_cycles(state)
        assert len(lengths)==n//2 and sum(lengths)==3*n
        # Count different neighboring faces across shared atoms. Parallel
        # edges and repeated visits along a long boundary count only once.
        adjacent = [set() for _ in lengths]
        first = {}
        for v,row in enumerate(state):
            for p,a in enumerate(row):
                f = ids[3*v+p]
                if a in first:
                    g = first.pop(a)
                    if g!=f:
                        adjacent[f].add(g)
                        adjacent[g].add(f)
                else:
                    first[a] = f
        assert not first
        neighbors = sum(d*len(adj) for d,adj in zip(lengths,adjacent))/(3*n)
        result.append((lengths[ids[3*tag[0]+tag[1]]],sum(x*x for x in lengths)/(3*n),
                       max(lengths)/(3*n), neighbors))
    return result


def run():
    catalog = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    all_rules = [r['rhs'] for r in catalog if r['boundary_transparent']]
    triangular = [r for r in all_rules if sum(p==3 for row in patch(r)[0] for p in row)==3]
    # On this legal patch the new monogon uses only slot 1. That corner
    # is replaced by a single slot-1 dart forever, on every choice of vertex.
    single = [[0,1,3],[3,2,4],[5,5,4]]
    assert single in all_rules
    owners,_ = patch(single)
    assert sorted(p for row in owners for p,f in enumerate(row) if f==3)==[1]
    assert sorted(p for row in owners for p,f in enumerate(row) if f==1)==[1]
    results = []
    with ProcessPoolExecutor(max_workers=6) as pool:
        for j,(name,rules,runs) in enumerate((('all_transparent',all_rules,192),
                    ('triangular_new_face',triangular,96),('persistent_monogons',[single],4))):
            out = prediction(rules,SIZES)
            seed = 347819000+10000*j
            rows = list(pool.map(raw,[(rules,seed+i) for i in range(runs)],chunksize=4))
            for k,r in enumerate(out['predictions']):
                for i,label in enumerate(('seed_face_perimeter','perimeter_at_a_uniform_dart','largest_fraction','distinct_neighbors_at_a_uniform_dart')):
                    r['sample_'+label] = mean_se([x[k][i] for x in rows])
                if name=='persistent_monogons':
                    n = r['relationships']
                    assert all(x[k][0]==5*n//2+1 for x in rows)
            results.append({'bank':name,'histories':runs,'first_seed':seed,**out})
            print(name,out['largest_eigenvalue'],out['predictions'][-1],flush=True)
    return {'seed':[[0,1,2],[1,2,0]],'persistent_monogon_rule':single,'ensembles':results}


if __name__ == '__main__':
    result = run()
    Path('data/rewrite-face-perimeter-growth.json').write_text(json.dumps(result,indent=2)+'\n')
