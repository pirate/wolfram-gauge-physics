#!/usr/bin/env python3
"""Finite hyperplane-orbit Dirichlet approximations for source memory.

Integer covectors follow original elastic transvections. Exiting the
retained orbit neighborhood is a Dirichlet boundary for a variational
bound, not an altered physical evolution.
"""
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from flint import fmpq_mat

from fiber_constraint_dynamics import canonical,loop_row
from fiber_refinement_limit import geometry
from fiber_two_constraints import all_reflection_signs
from fiber_two_constraints import AffineProcess
from fiber_two_constraint_witness import clone


def exact_quotient(K,source):
    """Coarsest equitable refinement of visible/hidden classes in retained K."""
    groups = [int(x==0) for x in source]
    while True:
        signatures = []
        n_groups = max(groups)+1
        for i in range(K.shape[0]):
            aggregate = [0]*n_groups
            for t in range(K.indptr[i],K.indptr[i+1]):
                aggregate[groups[K.indices[t]]] += int(K.data[t])
            signatures.append((groups[i],tuple(aggregate)))
        ids = {signature:j for j,signature in enumerate(sorted(set(signatures)))}
        new = [ids[s] for s in signatures]
        stable = len(set(new))==len(set(groups))
        groups = new
        if stable:
            break
    representatives = [groups.index(i) for i in range(max(groups)+1)]
    Q = []
    for i in representatives:
        row = [0]*len(representatives)
        for t in range(K.indptr[i],K.indptr[i+1]):
            row[groups[K.indices[t]]] += int(K.data[t])
        Q.append(row)
    b = [int(source[i]) for i in representatives]
    solution = fmpq_mat(Q).inv()*fmpq_mat([[v] for v in b])
    counts = Counter(groups)
    a = sum(Fraction(str(solution[j,0]))*counts[j]*b[j] for j in range(len(b)))/int(source.sum())
    return {'classes':len(Q),'class_sizes':[counts[j] for j in range(len(Q))],
            'matrix':Q,'source':b,'visible_green_average_exact':str(a),
            'slowdown_coefficient_exact':str(1/(1-48*a))}


def normals(side,seed=None):
    oracle,args = geometry(side)
    pe,pr,fe,fr,supports = args
    signs = -np.ones(len(oracle.edges),dtype=int) if seed is None or isinstance(seed,str) else all_reflection_signs(oracle,fe,seed)[0]
    if isinstance(seed,str):
        assert seed in ('twist10','twist01','twist11')
        tx,ty = map(int,seed[-2:])
        for e,(u,v) in enumerate(oracle.edges):
            cross_x = abs(u%side-v%side)>1
            cross_y = abs(u//side-v//side)>1
            if (tx*cross_x+ty*cross_y)%2:
                signs[e] *= -1
    assert all(loop_row(signs,e,r)[0]==-1 for e,r in zip(fe,fr))
    catalog = {}
    for fan in range(len(pe)):
        shared = set(pe[fan,2]) & set(pe[fan,1])
        assert len(shared)==1
        edge = int(next(iter(shared)))
        a,b = (loop_row(signs,pe[fan,i],pr[fan,i])[1] for i in (2,1))
        row = canonical(tuple(x-y for x,y in zip(a,b)))[0]
        assert row[edge]==0 and sum(x!=0 for x in row)==4 and max(map(abs,row))==1
        if edge in catalog:
            assert catalog[edge]==row
        catalog[edge] = row
    assert len(catalog)==len(oracle.edges)
    return [catalog[e] for e in range(len(catalog))],signs.tolist()


def word_certificate(side,seed=None):
    catalog,signs = normals(side,seed)
    base = AffineProcess('single_left',side,946001)
    E = base.E
    base.raw = [(s,tuple(int(e==j) for j in range(E))+(0,)) for e,s in enumerate(signs)]
    counts = Counter()
    for fan in range(len(base.pe)):
        for channel in (1,2):
            after = clone(base)
            after.step(fan,channel,0.,None,(),0)
            writes = [e for e in range(E) if after.raw[e]!=base.raw[e]]
            assert len(writes)==1 and [h[0] for h in after.raw]==signs
            e = writes[0]
            delta = tuple(x-y for x,y in zip(after.raw[e][1][:-1],base.raw[e][1][:-1]))
            sign = 1 if delta==catalog[e] else -1
            assert delta==tuple(sign*x for x in catalog[e])
            counts[e,sign] += 1
    assert set(counts.values())=={2} and len(counts)==2*E
    return {'side':side,'sign_seed':seed,'original_hurwitz_channels':2*len(base.pe),
            'changing_raw_edges_per_channel':1,'each_edge_each_shear_sign_multiplicity':2}


def transitions(row,catalog):
    targets = Counter()
    for e,value in enumerate(row):
        if not value:
            continue
        for sign in (-1,1):
            changed = list(row)
            for j,c in catalog[e]:
                changed[j] += sign*value*c
            changed = canonical(changed)[0]
            assert changed != row
            targets[changed] += 2
    return targets


def experiment(side,depth,seed=None):
    rows,signs = normals(side,seed)
    catalog = [[(i,x) for i,x in enumerate(row) if x] for row in rows]
    visible = set(rows)
    states = set(visible)
    frontier = set(states)
    layers = [len(states)]
    graph = {}
    for radius in range(depth):
        new = set()
        for row in frontier:
            targets = transitions(row,catalog)
            graph[row] = targets
            new.update(targets)
        frontier = new-states
        states.update(frontier)
        layers.append(len(frontier))
    ordered = sorted(states)
    ids = {row:i for i,row in enumerate(ordered)}
    first_exits = set(transitions(rows[0],catalog))
    rr,cc,vv = [],[],[]
    local_exit = Counter()
    hidden_return = Counter()
    for i,row in enumerate(ordered):
        targets = graph.get(row) or transitions(row,catalog)
        is_visible = row in visible
        rr.append(i);cc.append(i);vv.append(sum(targets.values())+48*is_visible)
        for target,rate in targets.items():
            if target in ids:
                rr.append(i);cc.append(ids[target]);vv.append(-rate)
        if is_visible:
            local_exit[sum(rate for target,rate in targets.items() if target not in visible)] += 1
            assert all(target not in visible for target in targets)
        elif row in first_exits:
            hidden_return[(sum(x!=0 for x in row),sum(targets.values()),sum(rate for target,rate in targets.items() if target in visible))] += 1
    K = coo_matrix((vv,(rr,cc)),shape=(len(states),len(states)),dtype=float).tocsr()
    assert (K-K.T).nnz==0
    source = np.array([int(row in visible) for row in ordered],dtype=float)
    solution = spsolve(K,source)
    a = float(source@solution/len(visible))
    return {'side':side,'faces':2*side*side,'sign_seed':seed,'depth':depth,'layer_sizes':layers,
            'retained_hyperplanes':len(states),'visible_hyperplanes':len(visible),
            'visible_elastic_exit_rate_histogram':dict(local_exit),
            'first_exit_types':[{'support_edges':key[0],'total_elastic_rate':key[1],'visible_return_rate':key[2],'states':value} for key,value in sorted(hidden_return.items())],
            'visible_green_average':a,'source_slowdown_variational_coefficient':1/(1-48*a),
            'exact_equitable_quotient':exact_quotient(K,source),
            'linear_equation_residual':float(np.max(np.abs(K@solution-source))),
            'scope':'Finite integer-hyperplane Dirichlet calculation in the specified fixed raw-sign sector; interpreting a large-p source bound requires the stated moment limit'}


if __name__ == '__main__':
    result = {'word_certificates':[word_certificate(4),word_certificate(4,946001)],'runs':[]}
    cases = [(4,0,None),(4,1,None),(8,1,None),(8,1,946001),(8,2,946001)]
    cases += [(side,2,seed) for side in (4,8) for seed in (None,'twist10','twist01','twist11')]
    for side,depth,seed in cases:
        row = experiment(side,depth,seed)
        result['runs'].append(row)
        Path('data/fiber-source-capacity.json').write_text(json.dumps(result,indent=2)+'\n')
        print(json.dumps(row),flush=True)
