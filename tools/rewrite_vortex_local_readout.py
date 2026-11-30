"""Read the winding of a face from a finite patch of actual relationships.

The input to local_winding consists only of observed ordered triples and
one root dart. Trace its oriented boundary inside the observed patch. Each atom appearing twice supplies
a dart twin. Taking its cyclic successor produces a partial permutation
on the observed darts. A closed component is a complete face with known
holonomy (minus its length mod three). Each open path carries one unknown
residue. Distinct paths might join outside; allowing their residues to vary
independently includes every completion.

In the stride-two neighbor walk for the root face, collect signed steps
B_uv by the observed components. With a_u=1[h_u=1], b_u=1[h_u=2], the
winding is sum B_uv (a_u b_v-b_u a_v). This identity follows by subtracting
the exact gradient of a-b from the principal rotation increment. Substituting
known residues gives a constant, linear terms on unknown sites and bilinear
terms between different unknown sites. The functions 1,a_u,b_u are a basis
on a three-valued variable; their tensor products are independent. Hence
the winding is determined for EVERY free assignment precisely when all
nonconstant coefficients vanish. A successful reading is valid on any
compatible closed ribbon, including when several open paths are the same
face. Failure leaves possible restrictions from the unseen exterior open.

In the locally observed birth, motion and loss history, protect all initial
rows needed at any later stage and all needed rows subsequently produced
by the designated flips. At each stage let A be the atoms appearing on any
such current row. A proposal outside A cannot consume a protected row.
The first proposal hitting A is uniform on A; every atom continues to
have two darts under exterior disk flips. If it hits the designated atom,
the same raw patch fires and the next stage has the prescribed protected
rows, up to fresh names. Thus product_j 1/|A_j| is a size-independent
lower bound for the local sequence given the preparation, allowing
arbitrarily many exterior flips. A successful certificate uses only its
observed triples and remains valid if additional rows are visible. The
exterior may carry additional windings; the local claim concerns these
specific face readings.

uv run --with numpy --with scipy --with sympy --with networkx python tools/rewrite_vortex_local_readout.py
"""
import json
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from math import prod, sqrt
from pathlib import Path
from random import Random
from statistics import stdev

from rewrite_completed_transport import flips, patch_sectors
from rewrite_face_curvature import transported_face_labels
from rewrite_face_perimeter_growth import patch
from rewrite_face_vortices import vertex_phases, vortices
from rewrite_growth_classification import substitute
from rewrite_vortex_contact import after_proposals, growth
from rewrite_vortex_motion import displacement

from rewrite_vortex_correlations import boundary_matrix


def local_winding(rows, root):
    ends = defaultdict(list)
    for v,row in rows.items():
        for p,a in enumerate(row):
            ends[a].append((v,p))
    twin = {a:b for pair in ends.values() if len(pair)==2 for a,b in (pair,pair[::-1])}
    nxt = {a:(v,(p+1)%3) for a,(v,p) in twin.items()}
    d, boundary = root,[]
    while True:
        if d not in nxt:
            return None
        boundary.append(d)
        d = nxt[d]
        if d==root:
            break
    darts = {(v,p) for v in rows for p in range(3)}
    # Visit path starts first so an open path receives one unknown, even
    # when the boundary intersects its middle several times.
    component,colors = {},[]
    for start in [*sorted(darts-set(nxt.values())),*sorted(darts)]:
        if start in component:
            continue
        d, length = start,0
        while d is not None and d not in component:
            component[d] = len(colors)
            length += 1
            d = nxt.get(d)
        colors.append(-length%3 if d==start else None)
    word = [component[twin[d]] for d in boundary]
    row, = boundary_matrix([word],2)
    constant = 0
    linear = Counter()
    for (a,b),value in row.items():
        h,k = colors[a],colors[b]
        if h is None and k is None:
            return None
        if h is None:
            linear[a,1] += value*(k==2)
            linear[a,2] -= value*(k==1)
        elif k is None:
            linear[b,2] += value*(h==1)
            linear[b,1] -= value*(h==2)
        else:
            constant += value*(int(h==1 and k==2)-int(h==2 and k==1))
    return None if any(linear.values()) else constant


def vertex_adjacency(state):
    ends = defaultdict(list)
    for v,row in enumerate(state):
        for a in row:
            ends[a].append(v)
    adjacent = [set() for _ in state]
    for a,b in ends.values():
        adjacent[a].add(b)
        adjacent[b].add(a)
    return adjacent


def observe(state, path, adjacent, maximum, observed_rows=None):
    seen = frontier = {v for v,_ in path}
    for radius in range(maximum+1):
        reading = local_winding({v:state[v] for v in seen},path[0])
        if reading is not None:
            if observed_rows is not None:
                observed_rows.update(seen)
            return {'radius':radius,'relationships':len(seen),'winding':reading}
        frontier = set().union(*(adjacent[v] for v in frontier))-seen
        seen = seen | frontier
    return None


def snapshot(state):
    paths,_,owner,_,_ = vertex_phases(state)
    w = vortices(state)[0]
    return state,paths,owner,w,vertex_adjacency(state)


def certificates(left,event,right,used=None):
    source,paths,owner,w,adj = left
    target,later,new_owner,z,neighbors = right
    labels = transported_face_labels(owner,event,new_owner)
    result = []
    for f,g in labels.items():
        if w[f]==z[g]==0:
            continue
        if max(len(paths[f]),len(later[g]))>8:
            return None
        before = observe(source,paths[f],adj,3,None if used is None else used[0])
        after = observe(target,later[g],neighbors,3,None if used is None else used[1])
        if before is None or after is None:
            return None
        assert (before['winding'],after['winding'])==(w[f],z[g])
        # Keep a literal observed root dart to replay the local reading if an
        # exterior growth changes the numbering of all global faces and rows.
        a,p = paths[f][0]
        b,q = later[g][0]
        result.append({'before':before,'after':after,
                       'before_root':[source[a],p], 'after_root':[target[b],q]})
    return result


def three_proposals(neutral):
    initial = snapshot(neutral)
    assert not any(initial[3])
    count = [0,0,0]
    for birth in flips(neutral):
        one = snapshot(birth['target'])
        if sum(abs(x) for x in one[3])!=2 or certificates(initial,birth,one) is None:
            continue
        count[0] += 1
        for move in flips(one[0]):
            sign,result = displacement(move,one[3],one[2])
            if result is None or sign==0:
                continue
            two = snapshot(move['target'])
            if certificates(one,move,two) is None:
                continue
            count[1] += 1
            for erase in flips(two[0]):
                final = snapshot(erase['target'])
                if not any(final[3]) and certificates(two,erase,final) is not None:
                    count[2] += 1
    # Blocked proposals supply no qualifying transitions. Each length-j
    # raw atom sequence has exactly the same probability m^(-j).
    m = len({a for row in neutral for a in row})
    return {'atoms':m,'ordered_proposal_counts':count,
            'unconditional_probabilities':[str(Fraction(x,m**k)) for k,x in enumerate(count,1)],
            'move_next_given_observed_birth':str(Fraction(count[1],m*count[0])),
            'erase_next_given_birth_and_move':str(Fraction(count[2],m*count[1]))}


def sequence(initial):
    used = set()
    current = snapshot(initial)
    examples = []
    for atom in (185,116,181):
        event, = flips(current[0],atom=atom)
        nxt = snapshot(event['target'])
        a,b = set(),set()
        records = certificates(current,event,nxt,(a,b))
        assert records is not None
        used.update(current[0][v] for v in a|set(event['consumed_vertices']))
        used.update(nxt[0][v] for v in b)
        examples.append({'removed_atom':atom,'fresh_atom':event['fresh_atom'],'readings':records})
        if atom==116:
            sign,track = displacement(event,current[3],current[2])
            assert sign==-1 and track is not None
        current = nxt
    assert not any(current[3])
    outside = next(v for v,row in enumerate(initial) if row not in used)
    # Future observations may use a currently untouched row. Guard the union
    # across the trajectory, including the operands needed for each rewrite.
    state = initial
    guards,protected = [],[]
    for record in examples:
        protected.append([row for row in state if row in used])
        atoms = {a for row in protected[-1] for a in row}
        assert record['removed_atom'] in atoms
        guards.append(len(atoms))
        event, = flips(state,atom=record['removed_atom'])
        state = event['target']
    protected.append([row for row in state if row in used])
    return examples,outside,guards,protected


def extend(initial,outside,steps,rules):
    state = initial
    seen = [outside]
    rng = Random(519123)
    for _ in range(steps):
        i = rng.randrange(len(seen))
        old = seen.pop(i)
        seen = [v-int(v>old) for v in seen]
        seen.extend(range(len(state)-1,len(state)+2))
        state = substitute(state,old,rng.choice(rules))
    return state


def replay(initial,records):
    names = {}
    def read(state,record,when):
        row,p = record[when+'_root']
        triple = tuple(names.get(a,a) for a in row)
        v = state.index(triple)
        assert state.count(triple)==1
        paths,_,owner,_,_ = vertex_phases(state)
        target = observe(state,paths[owner[v,p]],vertex_adjacency(state),3)
        assert target==record[when]
    for step in records:
        for rec in step['readings']:
            read(initial,rec,'before')
        event, = flips(initial,atom=names.get(step['removed_atom'],step['removed_atom']))
        names[step['fresh_atom']] = event['fresh_atom']
        initial = event['target']
        for rec in step['readings']:
            read(initial,rec,'after')


def exterior_replay(state, records, protected, seed):
    names = {}
    rng = Random(seed)
    accepted = []
    def patch_at(stage):
        triples = [tuple(names.get(a,a) for a in row) for row in protected[stage]]
        assert set(triples)<=set(state)
        return dict(enumerate(triples))
    def read(rows, records, when):
        roots = {row:v for v,row in rows.items()}
        for rec in records:
            row,p = rec[when+'_root']
            triple = tuple(names.get(a,a) for a in row)
            assert local_winding(rows,(roots[triple],p))==rec[when]['winding']
    for j,step in enumerate(records):
        rows = patch_at(j)
        guard = {a for row in rows.values() for a in row}
        count = 0
        # Exhibit legal competing exterior updates. These conditional paths
        # check locality; the probability bound uses the unrestricted process.
        for _ in range(256):
            atom = rng.choice(rng.choice(state))
            if atom not in guard:
                event = next(flips(state,atom=atom),None)
                if event is not None:
                    state = event['target']
                    count += 1
        read(patch_at(j),step['readings'],'before')
        event, = flips(state,atom=names.get(step['removed_atom'],step['removed_atom']))
        state = event['target']
        names[step['fresh_atom']] = event['fresh_atom']
        read(patch_at(j+1),step['readings'],'after')
        accepted.append(count)
    return accepted


def triangular_readings(state):
    paths,_,_,_,phase = vertex_phases(state)
    adjacency = vertex_adjacency(state)
    triangles = charged = resolved = 0
    for path in paths:
        if len(path)!=3:
            continue
        triangles += 1
        values = [phase[v] for v,_ in path]
        if len(set(values))!=3:
            continue
        charged += 1
        winding = sum((0,1,-1)[(values[(i+1)%3]-x)%3] for i,x in enumerate(values))//3
        reading = observe(state,path,adjacency,3)
        if reading is not None:
            assert reading['winding']==winding
            resolved += 1
    return triangles,charged,resolved


def coverage_batch(job):
    n,first,rules = job
    groups = [[],[]] if n<=256 else [[]]
    for seed in range(first,first+16):
        state = growth(n,seed,rules)
        groups[0].append(triangular_readings(state))
        if len(groups)==2:
            groups[1].append(triangular_readings(after_proposals(state,Random(seed+6200000),6*n)))
    return groups


def coverage(rules):
    triangular = [r for r in rules if sum(x==3 for row in patch(r)[0] for x in row)==3]
    output = []
    with ProcessPoolExecutor(max_workers=6) as pool:
        for offset,(name,bank) in enumerate((('all_transparent',rules),('triangular_new_face',triangular))):
            for n in (64,256,1024):
                first = 573213000+offset*10000000+1000*n
                histories = 160
                jobs = [(n,first+j,bank) for j in range(0,histories,16)]
                chunks = list(pool.map(coverage_batch,jobs))
                for i,stage in enumerate(zip(*chunks)):
                    rows = [r for chunk in stage for r in chunk]
                    triangles,charged,seen = map(sum,zip(*rows))
                    # Weight each charged triangle once. The uncertainty uses
                    # independent preparations, including zero-winding graphs.
                    fraction = seen/charged if charged else None
                    se = None if seen in (0,charged) else stdev((r-fraction*c)*histories/charged
                                                       for _,c,r in rows)/sqrt(histories)
                    output.append({'rule_bank':name,'relationships':n,'histories':histories,
                           'first_growth_seed':first,'atom_proposals':i*6*n,'triangles':triangles,
                           'charged_triangles':charged,'locally_certified_at_radius_three':seen,
                           'fraction_of_charged_triangles':fraction,'cluster_standard_error':se})
    return output


def run():
    catalog = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    rules = [r['rhs'] for r in catalog if r['boundary_transparent']]
    assert max(map(len,patch_sectors().values()))<=2
    seed = 834320282
    state = after_proposals(growth(32,seed,rules),Random(seed+807),192)
    prep, = flips(state,atom=150)
    neutral = prep['target']
    records, outside, guards, protected = sequence(neutral)
    for growth_steps in (0,32,256):
        replay(extend(neutral,outside,growth_steps,rules),records)
    scramble_seed = 10519937
    exterior = exterior_replay(extend(neutral,outside,256,rules),records,protected,scramble_seed)
    return {'relationships':32,'growth_seed':seed,'proposal_seed':seed+807,'atom_proposals':192,
            'preparation_removed_atom':150,'events':records,'outside_row':outside,
            'exterior_growth_replays':[0,32,256],'atoms_on_protected_rows':guards,
            'exterior_replay_seed':scramble_seed,'exterior_flips_before_each_event':exterior,
            'local_sequence_probability_lower_bound':str(Fraction(1,prod(guards))),'three_proposals':three_proposals(neutral),
            'triangular_readout_survey':coverage(rules)}


if __name__ == '__main__':
    result = run()
    Path('data/rewrite-vortex-local-readout.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result['three_proposals'])
