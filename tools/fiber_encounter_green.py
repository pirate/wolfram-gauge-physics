#!/usr/bin/env python3
"""Exact encounter resolvent: free relative motion plus a fixed local defect.

The two added collision states are isolated with killing rate one. They
are algebraic padding, never allowed physical states or simulation events.
"""
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np

from fiber_refinement_limit import geometry


def local_defect():
    side = 4
    oracle, args = geometry(side)
    F = len(oracle.faces)
    incident = [[] for _ in oracle.edges]
    for f, path in enumerate(oracle.face_paths):
        for e, _ in path:
            incident[e].append(f)
    adjacent = [[] for _ in range(F)]
    for a,b in incident:
        adjacent[a].append(b); adjacent[b].append(a)
    fans = Counter()
    for faces in args[-1]:
        for a in faces:
            for b in faces:
                if a != b:
                    fans[int(a),int(b)] += 1

    def relative(a,b):
        ax,ay = a//2 % side,a//2//side
        bx,by = b//2 % side,b//2//side
        return a%2*F+2*(((by-ay)%side)*side+(bx-ax)%side)+b%2

    free = np.zeros((2*F,2*F))
    killed = np.zeros_like(free)
    for a in (0,1):
        for b in range(F):
            i = a*F+b
            for other in adjacent[a]:
                free[i,relative(other,b)] -= 6
                free[i,i] += 6
            for other in adjacent[b]:
                free[i,relative(a,other)] -= 4
                free[i,i] += 4
            if a == b:
                killed[i,i] = 1
                continue
            for other in adjacent[a]:
                if other != b:
                    killed[i,relative(other,b)] -= 6
                    killed[i,i] += 6
            for other in adjacent[b]:
                if other != a:
                    killed[i,relative(a,other)] -= 4
                    killed[i,i] += 4
            if b in adjacent[a]:
                killed[i,relative(b,a)] -= 6
                killed[i,i] += 6
            killed[i,i] += 4*fans[a,b]
    defect = killed-free
    assert np.array_equal(free,free.T) and np.array_equal(killed,killed.T)
    ids = np.flatnonzero(np.any(defect != 0,axis=1))

    def coordinates(i):
        a,b = divmod(int(i),F)
        x,y = b//2 % side,b//2//side
        return ((x+side//2)%side-side//2,(y+side//2)%side-side//2,2*a+b%2)

    symbol_terms = []
    for a in (0,1):
        for b in (0,1):
            i = a*F+b
            for j in np.flatnonzero(free[i]):
                x,y,internal = coordinates(j)
                symbol_terms.append((x,y,2*a+b,internal,free[i,j]))
    return symbol_terms, [coordinates(i) for i in ids], defect[np.ix_(ids,ids)]


def experiment(side, template):
    terms, support, V = template
    coeff = np.zeros((side,side,4,4))
    for x,y,i,j,value in terms:
        coeff[y%side,x%side,i,j] += value
    symbol = np.fft.fftn(coeff,axes=(0,1))
    eigenvalues, eigenvectors = np.linalg.eigh(symbol)
    reciprocals = np.zeros_like(eigenvalues)
    np.divide(1,eigenvalues,out=reciprocals,where=eigenvalues > 1e-11)
    green_symbol = (eigenvectors*reciprocals[...,None,:]) @ eigenvectors.conj().swapaxes(-1,-2)
    green = np.fft.ifftn(green_symbol,axes=(0,1)).real
    G = np.array([[green[(y2-y1)%side,(x2-x1)%side,i,j]
                   for x2,y2,j in support] for x1,y1,i in support])
    m = len(support)
    # u=c*1-G*j, j=V*u and sum(j)=N. Solve for rho=j/N, c/N.
    system = np.zeros((m+1,m+1))
    system[:m,:m] = np.eye(m)+V@G
    system[:m,m] = -V@np.ones(m)
    system[m,:m] = 1
    rhs = np.zeros(m+1); rhs[m] = 1
    solution = np.linalg.solve(system,rhs)
    rho, c_over_N = solution[:m], solution[m]
    N = 4*side*side
    physical_mean = (N*N*c_over_N-2)/(N-2)
    local_wait = N*(c_over_N-G@rho)
    killing = V@np.ones(m)
    collision = np.array([x == y == 0 and i in (0,3) for x,y,i in support])
    birth = killing.copy(); birth[collision] = 0; birth /= birth.sum()
    F = 2*side*side
    constant = math.sqrt(3)/(40*math.pi)
    birth_mean = (F-1)/72
    return {'side':side,'faces':F,'relative_states':N-2,'local_defect_states':m,
            'uniform_position_mean_wait':float(physical_mean),
            'birth_mean_wait':float(birth@local_wait), 'exact_birth_mean_wait':birth_mean,
            'birth_lifetime_second_moment':float(2*birth_mean*physical_mean),
            'birth_lifetime_squared_coefficient_of_variation':float(2*physical_mean/birth_mean-1),
            'mean_over_F':float(physical_mean/F),
            'mean_over_F_minus_leading_log':float(physical_mean/F-constant*math.log(F)),
            'predicted_F_log_F_coefficient':constant,
            'green_diagonal':float(green[0,0,0,0]),
            'green_diagonal_minus_leading_log_L':float(green[0,0,0,0]-constant*math.log(side)),
            'local_equation_residual':float(np.max(np.abs(system@solution-rhs))),
            'padded_collision_wait_error':float(np.max(np.abs(local_wait[collision]-1))),
            'scope':'Exact stopped one-constraint encounter generator, not full finite-fiber dynamics'}


if __name__ == '__main__':
    template = local_defect()
    previous = {r['side']:r for r in json.loads(Path('data/fiber-dilute-encounter.json').read_text())['runs']}
    result = {'runs':[]}
    for side in (4,8,16,32,64,128,256,512):
        row = experiment(side,template)
        if side in previous:
            row['difference_from_independent_sparse_solve'] = row['uniform_position_mean_wait']-previous[side]['uniform_position_mean_wait']
        result['runs'].append(row)
        Path('data/fiber-encounter-green.json').write_text(json.dumps(result,indent=2)+'\n')
        print(json.dumps(row),flush=True)
