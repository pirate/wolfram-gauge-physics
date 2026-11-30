"""Local current and fluctuations of face curvature in the paired rewrite model.

For a capped ribbon face f let q_f=6-d_f with d_f its dart count. This is
coordination curvature in units of pi/3 for an equilateral dual realization.
The existing cyclic-port holonomy on the oriented face is q_f modulo three.
Neither an equilateral metric nor an energy enters the raw transition rates.
The classical four-cell T1 charge exchange is described in Davison and
Sherrington, https://arxiv.org/abs/cond-mat/0008039 .

For a disk flip the old diagonal touches faces A,C and the opposite corners
touch B,D. Transport face identities along surviving darts. The q increment
is +1 on A,C and -1 on B,D, counting coincidences with multiplicity. Summing
this formal vector over EVERY old atom gives zero face by face. Each dart
contributes its face once positively and its cyclic predecessor once
negatively. Consequently the true unit-match drift is the negative sum of
the formal vectors on blocked atoms. No transition is taken on a blocked atom.

For transported face weights h, a flip changes sum_f h_f q_f by
h_A+h_C-h_B-h_D. Write this as half the sum of four signed differences
along the perimeter of the dual quadrilateral. Cauchy-Schwarz bounds the
squared jump by the sum of their squares. An atom can appear on at most
four such perimeters, counting the two other darts at each of its ends.
Thus the infinitesimal variance rate is at most four times the unweighted
dual graph Dirichlet sum. In particular a set of faces has fluctuations
bounded by four times its present edge boundary. The inequality applies
at each instant to face labels fixed before the jump, including when faces
or perimeter edges coincide. It does not fit a diffusion coefficient.

For S=sum(q_f^2), let P average observables at equilibrium conditional on
the unmarked oriented ribbon graph. Its equilibrium-averaged jump generator
is PGP on geometry observables. Detailed balance makes G self-adjoint, so
the stationary autocovariance of S has the same initial slope in both
descriptions. Its raw second derivative exceeds the averaged generator's
by ||(I-P)GS||^2 = E[Var(GS | geometry)]. This gives a quantitative memory
test using only raw rates and the equilibrium measure. The conditional
mean is also the least-squares instantaneous drift predictor at that level.
"""
import json
from collections import Counter, defaultdict, deque
from fractions import Fraction
from functools import lru_cache
from math import exp
from pathlib import Path

from rewrite_completed_transport import flips
from rewrite_forest_holonomy import canonical_maps
from rewrite_patch_composition import join
from rewrite_shared_incidence import ribbon


@lru_cache(maxsize=512)
def faces(state):
    surface = ribbon(state)
    cycles = surface['boundary_dart_cycles']
    owner = {divmod(d, 3): f for f, cycle in enumerate(cycles) for d in cycle}
    curvature = tuple(6-len(cycle) for cycle in cycles)
    assert sum(curvature) == 12*(1-surface['orientable_thickening_genus'])
    return owner, curvature


def transported_face_labels(owner, event, target_owner):
    labels = {}
    for old, new in event['dart_map'].items():
        face = owner[old]
        mapped = target_owner[new]
        assert labels.setdefault(face, mapped) == mapped
    assert set(labels) == set(owner.values()) and sorted(labels.values()) == sorted(set(target_owner.values()))
    return labels


def aligned_faces(owner, event):
    target_owner, target_curvature = faces(event['target'])
    labels = transported_face_labels(owner, event, target_owner)
    return [target_curvature[labels[f]] for f in range(len(target_curvature))]


def local_rates(state, check_raw=False):
    owner, q = faces(state)
    ends = defaultdict(list)
    for v, row in enumerate(state):
        for p, atom in enumerate(row):
            ends[atom].append((v, p))
    events = {e['removed_atom']: e for e in flips(state)}
    drift = [0]*len(q)
    blocked = [0]*len(q)
    jumps = []
    for atom, darts in ends.items():
        delta = [0]*len(q)
        for v,p in darts:
            delta[owner[v,p]] += 1
            delta[owner[v,(p-1)%3]] -= 1
        allowed = atom in events
        for face, step in enumerate(delta):
            (drift if allowed else blocked)[face] += step
        if allowed:
            if check_raw:
                actual = aligned_faces(owner, events[atom])
                assert actual == [x+y for x,y in zip(q,delta)]
            jumps.append(delta)
    assert all(a == -b for a,b in zip(drift,blocked))
    assert all(sum(jump) == 0 for jump in jumps)
    noise = sum(x*x for jump in jumps for x in jump)
    restoring = 2*sum(x*b for x,b in zip(q,drift))
    return {'curvature': q, 'drift': drift, 'noise': noise, 'linear_term': restoring,
            'square_drift': restoring+noise, 'eligible_edges': len(jumps)}


def ribbon_key(state):
    # Rooting at each dart and visiting its successor and mate canonically
    # identifies oriented ribbon geometry even when the parent marks differ.
    twin = {}
    by_atom = defaultdict(list)
    for v,row in enumerate(state):
        for p,atom in enumerate(row):
            by_atom[atom].append(3*v+p)
    for a,b in by_atom.values():
        twin[a],twin[b] = b,a
    codes = []
    for root in twin:
        todo = [root]
        names = {root: 0}
        code = []
        for dart in todo:
            for other in (3*(dart//3)+(dart+1)%3, twin[dart]):
                if other not in names:
                    names[other] = len(todo)
                    todo.append(other)
                code.append(names[other])
        assert len(todo) == len(twin)
        codes.append(tuple(code))
    return min(codes)


def stationary():
    # Raw matches are reversible. Quotienting by names weights each canonical
    # state by its orbit size, proportional here to 1/|Aut|. Check detailed
    # balance from actual match counts before computing stationary moments.
    source = json.loads(Path('data/rewrite-completed-transport.json').read_text())
    states = [tuple(map(tuple,s)) for s in source['reachable_four_vertex_component']['states']]
    weight = {s: Fraction(1,len(canonical_maps(s)[1])) for s in states}
    rates = {s: Counter(canonical_maps(e['target'])[0] for e in flips(s)) for s in states}
    for s in states:
        for t,n in rates[s].items():
            assert weight[s]*n == weight[t]*rates[t][s]
    quantities = Counter()
    for s in states:
        row = local_rates(s, check_raw=True)
        for k in ('noise','linear_term','square_drift'):
            quantities[k] += weight[s]*row[k]
    assert quantities['linear_term'] == -quantities['noise'] != 0
    return {'states': len(states), 'raw_events': sum(sum(r.values()) for r in rates.values()),
            'stationary_means': {k: str(v/sum(weight.values())) for k,v in quantities.items()}}


def rooted_orders(state):
    # A root row and the three ordered slots determine discovery order throughout
    # a connected graph. Minimizing over roots quotients only row and atom names.
    rows_by_atom = defaultdict(list)
    for v,row in enumerate(state):
        for atom in row:
            rows_by_atom[atom].append(v)
    for root in range(len(state)):
        queue, seen, names, rows = [root], {root}, {}, []
        for v in queue:
            rows.append(tuple(names.setdefault(a,len(names)) for a in state[v]))
            for a in state[v]:
                for w in rows_by_atom[a]:
                    if w not in seen:
                        seen.add(w)
                        queue.append(w)
        yield tuple(rows), tuple(queue)


def pointed_orders(state):
    return [rows for rows, _ in rooted_orders(state)]


@lru_cache(maxsize=32768)
def canonical_order(state):
    return min(pointed_orders(state))


def flip_component(initial):
    # Uniform raw atom proposals include blocked proposals as self-steps. A
    # Poisson clock at the atom count then gives exactly unit rate per eligible flip.
    root = canonical_order(initial)
    attempts = len({atom for row in root for atom in row})
    states, indices = [root], {root:0}
    transitions, square, weights = [], [], []
    for s in states:
        choices = []
        for event in flips(s):
            t = canonical_order(event['target'])
            if t not in indices:
                indices[t] = len(states)
                states.append(t)
            choices.append(indices[t])
        assert len(choices) <= attempts
        choices.extend([indices[s]]*(attempts-len(choices)))
        transitions.append(Counter(choices))
        square.append(sum(x*x for x in faces(s)[1]))
        # Rootings giving the canonical word count ordered-port automorphisms:
        # fixing a root already fixes every row and every atom by connectivity.
        weights.append(Fraction(1,pointed_orders(s).count(s)))
    for i,choices in enumerate(transitions):
        for j,n in choices.items():
            assert weights[i]*n == weights[j]*transitions[j][i]
    return states, indices, transitions, square, weights


def finite_time(witness):
    starts = [canonical_order(r['state']) for r in witness]
    states, indices, transitions, square, weights = flip_component(starts[0])
    a,b = (indices[s] for s in starts)
    # Exclude idle proposals when certifying the distance between preparations.
    parents, pending = {a: None}, deque([a])
    while b not in parents:
        i = pending.popleft()
        for j in transitions[i]:
            if j not in parents:
                parents[j] = i
                pending.append(j)
    path = [b]
    while path[-1] != a:
        path.append(parents[path[-1]])
    path.reverse()
    steps = []
    for i,j in zip(path,path[1:]):
        event = next(e for e in flips(states[i]) if canonical_order(e['target']) == states[j])
        steps.append({'source':states[i], 'removed_atom':event['removed_atom'],
                      'kind':event['kind'], 'target':states[j]})
    equilibrium = sum(w*q for w,q in zip(weights,square))/sum(weights)
    # A circulation of the port numbering in one row preserves every loop
    # rotation: the edge offsets change by endpoint frame differences. Retain
    # this entire oriented geometry while testing the information lost by
    # forgetting which of the three slots was originally marked as parent.
    bins = defaultdict(list)
    drift_norm = Fraction(0)
    for i,row in enumerate(transitions):
        drift = sum(n*(square[j]-square[i]) for j,n in row.items())
        bins[ribbon_key(states[i])].append((drift, weights[i]))
        drift_norm += weights[i]*drift**2
    residual = Fraction(0)
    ambiguous = Fraction(0)
    for values in bins.values():
        mass = sum(w for _,w in values)
        average = sum(x*w for x,w in values)/mass
        residual += sum(w*(x-average)**2 for x,w in values)
        if len({x for x,_ in values}) > 1:
            ambiguous += mass
    assert 0 < residual <= drift_norm
    values, denominator, terms = square[:], 1, []
    for k in range(97):
        terms.append([Fraction(values[i],denominator) for i in (a,b)])
        if k < 96:
            values = [sum(n*values[j] for j,n in row.items()) for row in transitions]
            denominator *= 9
    # Dropping the positive tail after step 96 costs at most the maximum
    # observable times P(N>=97). Successive tail weights have ratio <=9t/98.
    time_records = []
    for time in (0.125,0.5,1,2,4):
        mean = 9*time
        probability = exp(-mean)
        result = [0.,0.]
        for k, pair in enumerate(terms):
            for i in (0,1):
                result[i] += probability*float(pair[i])
            probability *= mean/(k+1)
        time_records.append({'time': time, 'expected_squared_curvature': result,
                  'poisson_truncation_error_bound': max(square)*probability/(1-mean/98)})
    return {'states': len(states), 'initial_squared_curvature': [square[a],square[b]],
            'shortest_path_between_preparations': steps,
            'stationary_expected_squared_curvature': str(equilibrium),
            'oriented_ribbon_geometries': len(bins),
            'stationary_probability_of_geometry_with_multiple_drifts': str(ambiguous/sum(weights)),
            'equilibrium_conditional_drift_variance': str(residual/sum(weights)),
            'fraction_of_squared_drift_unexplained_by_geometry': str(residual/drift_norm),
            'uniform_atom_attempts': {k: [str(x) for x in terms[k]] for k in (0,1,2,4,8,16,32,64,96)},
            'unit_rate_flips': time_records}


def run():
    source = json.loads(Path('data/rewrite-boundary-response.json').read_text())
    patches = [tuple(map(tuple,p['rhs'])) for p in source['patches']]
    groups, signs = defaultdict(list), Counter()
    checked = 0
    for i,left in enumerate(patches):
        for j,right in enumerate(patches):
            state = join(left,right)
            row = local_rates(state, check_raw=True)
            checked += row['eligible_edges']
            signs[(row['square_drift'] > 0)-(row['square_drift'] < 0)] += 1
            parent_pairs = sum(n == 2 for n in Counter(r[0] for r in state).values())
            groups[i,ribbon_key(state),parent_pairs,row['eligible_edges']].append((j,row))
    witness = None
    largest_gap = 0
    for (i,_,parent_pairs,_matches), group in groups.items():
        for j,low in group:
            for k,high in group:
                if not low['square_drift'] < 0 < high['square_drift']:
                    continue
                gap = high['square_drift']-low['square_drift']
                if gap <= largest_gap:
                    continue
                s,t = (join(patches[i],patches[v]) for v in (j,k))
                changes = [(x,y) for x,y in zip(s,t) if x != y]
                if len(changes) != 1:
                    continue
                x,y = changes[0]
                if not any(x[n:]+x[:n] == y for n in (1,2)):
                    continue
                largest_gap = gap
                witness = [{'source_patch_indices': [i,v], 'state': raw,
                            'parent_parent_edges': parent_pairs, **row}
                           for v,raw,row in ((j,s,low),(k,t,high))]
    assert witness is not None
    result = {'pairs': len(patches)**2, 'raw_events': checked,
              'square_drift_sign_counts': dict(signs), 'same_geometry_opposite_drift': witness,
              'four_relationship_component': stationary(),
              'witness_evolution': finite_time(witness)}
    Path('data/rewrite-face-curvature.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k != 'witness_evolution'}))
    print(result['witness_evolution']['states'],result['witness_evolution']['unit_rate_flips'])


if __name__ == '__main__':
    run()
