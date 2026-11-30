"""Two-time signed winding on the material faces of a changing ribbon.

Let B and C count signed traversals between second neighbors of each face
at two times, with the same material face labels for rows and sites. Assign
the observed pairs of rotation residues (h_i,k_i) jointly to random sites.
For N sites and the 3-by-3 contingency table H_ab = #{i:h_i=a,k_i=b},

    E[W(B,h) W(C,k)^T] = 2 det(H) B C^T / (N(N-1)(N-2)).

Proof. The principal increments on disjoint oriented edges have cross
moment zero by exchanging one edge's endpoints. Site exchangeability
gives one same-edge cross moment alpha and one consecutively oriented
edge-pair moment beta, changing sign under reversal of either edge.
The full increment cross moment is (alpha+2 beta) I - beta D^T D, with D
the site-edge incidence. Closed walks annihilate the incidence term. To
obtain the scalar after division by 9, evaluate one oriented triangle.
Its winding is the alternating sign of the three residues, zero on a
repeat. The joint product summed over ordered distinct triples of sites
is 6 det(H), by the determinant expansion. The triangle row has squared
norm 3. This also proves the identity for signed linear combinations of
walks and any spatial projection. Each mean vanishes by exchangeability
of the two endpoints. The sign of det(H) retains a global reflection.

Grow actual ribbons and make four uniform atom proposals per atom before
the observation origin. Fork two independent continuations of the ordinary
raw rewrite process. Each surviving dart transports its face identity.
Spatial probes are fixed functions of origin faces and follow them through
the flips. Use eigenfunctions L phi = lambda D phi of the initial dual,
with D the face perimeters and L=D-A counting edge multiplicity, including
both darts of a self-loop in A. Thus small lambda means little variation
across initial neighboring faces. Summing an entire band is invariant to a
choice of basis within a degenerate eigenvalue. Also measure the ordinary
unweighted inner product on faces.

For each band report the ensemble two-time inner product divided by the
geometric mean of its endpoint powers. These are uncentered signed moments
of the specified preparation ensemble. The two independent continuations
also give E[||E[A_t | initial marked state and probe]||^2] / E[||A_t||^2],
by conditional independence. This predictable fraction can survive when
the initial winding has lost linear correlation with its later value.
Finite-sample estimates can be negative. Neither statistic assumes thermal
equilibrium. All uncertainties use independent initial histories as units.

The joint permutation is an arithmetic reference, conditional on the
observed geometry and rotation turnover at BOTH endpoints; it is not a
forecast from the origin. Its cross moment factors into turnover of the
rotations and overlap between the two matrices of walks. Report the
normalized Frobenius overlap separately to see what survives in geometry.
For the unweighted same-face inner product, also permute pairs of residues
over just the union of the sites entering that face at the two times.
Each summand then preserves the local turnover seen by that face. Add
these marginal cross moments and endpoint powers before normalizing.

uv run --with numpy --with scipy --with sympy --with networkx python tools/rewrite_vortex_time_correlations.py
"""
import json
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from itertools import permutations
from math import sqrt
from pathlib import Path
from random import Random

import numpy as np

from rewrite_completed_transport import flips, patch_sectors
from rewrite_face_chirality import face_transport
from rewrite_vortex_contact import after_proposals, growth
from rewrite_vortex_correlations import boundary_matrix, winding


BANDS = ('faces', 'lambda_at_most_half', 'lambda_half_to_one', 'lambda_above_one')
LAGS = (Fraction(0), Fraction(1,48), Fraction(1,12), Fraction(1,3), Fraction(1), Fraction(3), Fraction(8))


def joint_coefficient(h, k):
    counts = [[0]*3 for _ in range(3)]
    for a,b in zip(h,k):
        counts[a][b] += 1
    (a,b,c),(d,e,f),(g,i,j) = counts
    determinant = a*(e*j-f*i) - b*(d*j-f*g) + c*(d*i-e*g)
    n = len(h)
    return Fraction(2*determinant, n*(n-1)*(n-2)) if n>=3 else Fraction(0)


def carry(owner, event):
    # The four exterior darts of the disk flip survive. Each new diagonal
    # dart is followed on its face by the exterior dart just past its twin.
    result = {new:owner[old] for old,new in event['dart_map'].items()}
    state = event['target']
    a,b = [(v,state[v].index(event['fresh_atom'])) for v in (len(state)-2,len(state)-1)]
    for d,(v,p) in ((a,b),(b,a)):
        result[d] = result[v,(p+1)%3]
    return result


def readout(state, material=None):
    paths,twin,owner,rotation = face_transport(state)
    if material is None:
        material = owner
    neighbors = [None]*len(paths)
    h = [None]*len(paths)
    for path in paths:
        f = material[path[0]]
        assert neighbors[f] is None and all(material[d]==f for d in path)
        neighbors[f] = [material[twin[d]] for d in path]
        h[f] = rotation[owner[path[0]]]
    rows = boundary_matrix(neighbors,2)
    edges = sorted(set().union(*rows))
    matrix = np.asarray([[r.get(e,0) for e in edges] for r in rows],dtype=float)
    return neighbors, material, (h, np.asarray(winding(rows,h)), edges, matrix)


def probes(neighbors):
    n = len(neighbors)
    adjacency = np.asarray([np.bincount(row,minlength=n) for row in neighbors])
    assert np.array_equal(adjacency, adjacency.T)
    degrees = np.sqrt(adjacency.sum(axis=1))
    eig, vectors = np.linalg.eigh(np.eye(n)-adjacency/degrees[:,None]/degrees)
    functions = vectors.T/degrees
    assert np.count_nonzero(eig<1e-9)==1
    # Tolerance puts a complete repeated eigenvalue on the same side even
    # when rounding splits its computed copies at exactly 1/2 or 1.
    low = (eig>1e-9) & (eig<=0.5+1e-9)
    middle = (eig>0.5+1e-9) & (eig<=1+1e-9)
    return [np.eye(n), functions[low], functions[middle], functions[eig>1+1e-9]]


def project(snapshot, basis):
    h,w,edges,matrix = snapshot
    # The same-face comparison needs only sites with nonzero coefficients.
    # Repeated boundary visits are already collected in each matrix row.
    supports = [{v for j in row.nonzero()[0] for v in edges[j]} for row in matrix]
    return h, {e:i for i,e in enumerate(edges)}, [(p@w, p@matrix) for p in basis], supports


def moments(left,right):
    h,idx,fields,h_sites = left
    k,jdx,others,k_sites = right
    common = sorted(idx.keys() & jdx.keys())
    i,j = [idx[e] for e in common], [jdx[e] for e in common]
    factors = np.asarray([float(joint_coefficient(h,h)),float(joint_coefficient(k,k)),
                          float(joint_coefficient(h,k))])
    output = []
    for (a,b), (c,d) in zip(fields,others):
        walks = np.asarray([np.sum(b*b), np.sum(d*d), np.sum(b[:,i]*d[:,j])])
        output.append([[a@a,c@c,a@c],factors*walks,walks])
    b,d = fields[0][1], others[0][1]
    inner = np.column_stack(((b*b).sum(axis=1),(d*d).sum(axis=1),(b[:,i]*d[:,j]).sum(axis=1)))
    local = np.zeros(3)
    for f,(a,c) in enumerate(zip(h_sites,k_sites)):
        sites = a | c
        if sites:
            x,y = [h[z] for z in sites],[k[z] for z in sites]
            factors = [float(joint_coefficient(x,x)),float(joint_coefficient(y,y)),float(joint_coefficient(x,y))]
            local += inner[f]*factors
    output.append([output[0][0],local,output[0][2]])
    return np.asarray(output)


def branch(state, owner, origin, basis, seed):
    rng = Random(seed)
    m = 3*len(state)//2
    elapsed = 0
    endpoints = [origin]
    for lag in LAGS[1:]:
        proposals = m*lag
        assert proposals.denominator==1
        for _ in range(int(proposals)-elapsed):
            v,p = divmod(rng.randrange(3*len(state)),3)
            event = next(flips(state,atom=state[v][p]),None)
            if event is not None:
                owner = carry(owner,event)
                state = event['target']
        elapsed = int(proposals)
        endpoints.append(project(readout(state,owner)[2],basis))
    return endpoints


def history(n,seed,rules):
    state = after_proposals(growth(n,seed,rules),Random(seed+10000000),6*n)
    neighbors,owner,snapshot = readout(state)
    basis = probes(neighbors)
    origin = project(snapshot,basis)
    first = branch(state,owner,origin,basis,seed+20000000)
    second = branch(state,owner,origin,basis,seed+30000000)
    result = []
    for a,b in zip(first,second):
        cross = moments(a,b)
        power = (cross[...,0]+cross[...,1])/2
        cross[...,0] = cross[...,1] = power
        result.append([(moments(origin,a)+moments(origin,b))/2, cross])
    return result


def batch(job):
    n,start,count,rules = job
    return [history(n,s,rules) for s in range(start,start+count)]


def estimate(samples):
    left,right,cross = samples.mean(axis=0)
    if min(left,right)<=0:
        return {'left_power':left, 'right_power':right, 'correlation':None}, None
    norm = sqrt(left*right)
    value = cross/norm
    # Influence of one independent initial history on the normalized moment;
    # sharing the two continuations also preserves covariance in comparisons.
    influence = samples[:,2]/norm-value/2*(samples[:,0]/left+samples[:,1]/right)
    return {'left_power':left, 'right_power':right, 'correlation':value,
            'standard_error':float(influence.std(ddof=1)/sqrt(len(samples)))}, influence


def summarize(rows):
    data = np.asarray(rows)
    result = []
    for t,lag in enumerate(LAGS):
        entry = {'proposals_per_atom':str(lag)}
        for series,label in enumerate(('initial_and_later','independent_continuations')):
            bands = {}
            estimates = {}
            for b,name in enumerate(BANDS):
                info = {}
                for k,key in enumerate(('winding','joint_rotation_permutation','walk_overlap')):
                    info[key], estimates[b,k] = estimate(data[:,t,series,b,k])
                if all(estimates[b,k] is not None for k in (0,1)):
                    diff = estimates[b,0]-estimates[b,1]
                    info['winding_minus_permutation'] = {
                        'difference': info['winding']['correlation']-info['joint_rotation_permutation']['correlation'],
                        'paired_standard_error':diff.std(ddof=1)/sqrt(len(rows))}
                bands[name] = info
            local, influence = estimate(data[:,t,series,-1,1])
            bands['faces']['local_rotation_permutation'] = local
            if influence is not None:
                diff = estimates[0,0]-influence
                bands['faces']['winding_minus_local_permutation'] = {
                    'difference':bands['faces']['winding']['correlation']-local['correlation'],
                    'paired_standard_error':diff.std(ddof=1)/sqrt(len(rows))}
            if all(estimates[b,0] is not None for b in (1,3)):
                diff = estimates[1,0]-estimates[3,0]
                bands['low_minus_high_winding'] = {
                    'difference':bands[BANDS[1]]['winding']['correlation']-bands[BANDS[3]]['winding']['correlation'],
                    'paired_standard_error':diff.std(ddof=1)/sqrt(len(rows))}
            entry[label] = bands
        result.append(entry)
    return result


def exact_example(rules):
    seed = 1002
    state = after_proposals(growth(12,seed,rules), Random(seed+99),72)
    _, owner, (h,_,edges,b) = readout(state)
    event, = flips(state,atom=47)
    _, _, (k,_,later_edges,c) = readout(event['target'],carry(owner,event))
    # Exhaust the complete joint assignment law on a reachable example
    # whose cross coefficient is negative while both endpoint powers are positive.
    draws = set(permutations(zip(h,k)))
    total = np.zeros((len(h),len(h)), dtype=int)
    for pairs in draws:
        x,y = zip(*pairs)
        def evaluate(matrix, columns, colors):
            turns = [(0,1,-1)[(colors[v]-colors[u])%3] for u,v in columns]
            integral = matrix.astype(int)@turns
            assert np.all(integral%3==0)
            return integral//3
        total += np.outer(evaluate(b,edges,x),evaluate(c,later_edges,y))
    common = sorted(set(edges)&set(later_edges))
    gram = b[:,[edges.index(e) for e in common]].astype(int) @ c[:,[later_edges.index(e) for e in common]].astype(int).T
    factor = joint_coefficient(h,k)
    assert np.any(total) and factor<0
    assert np.array_equal(total*factor.denominator, len(draws)*factor.numerator*gram)
    return {'relationships':12, 'growth_seed':seed, 'proposal_seed':seed+99, 'atom_proposals':72,
            'removed_atom':47, 'material_face_rotations_before':h,'material_face_rotations_after':k,
            'joint_assignments':len(draws),'coefficient':str(factor)}


def run():
    catalog = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    rules = [r['rhs'] for r in catalog if r['boundary_transparent']]
    assert max(map(len,patch_sectors().values()))<=2
    results = []
    with ProcessPoolExecutor(max_workers=6) as pool:
        for n in (32,64,128):
            start = 258310000+n*10000
            runs = 384
            jobs = [(n,start+j,16,rules) for j in range(0,runs,16)]
            rows = [h for chunk in pool.map(batch,jobs) for h in chunk]
            results.append({'relationships':n, 'histories':runs, 'first_growth_seed':start,
                            'observations':summarize(rows)})
            print('completed',n,flush=True)
    return {'exact_permutation_example':exact_example(rules), 'surveys':results}


if __name__ == '__main__':
    result = run()
    Path('data/rewrite-vortex-time-correlations.json').write_text(json.dumps(result,indent=2)+'\n')
