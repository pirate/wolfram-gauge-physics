"""An unbounded winding response to one legal disk flip.

For every k>=1 there is a grown ribbon with 4+10k relationships, zero
winding everywhere, and one raw flip creating k positive and k negative
unit windings on distinct faces. The furthest pair can be arbitrarily
far from the two consumed rows in the graph of trivalent relationships.

Start with one transparent growth at row 0 of the toroidal two-row seed.
There are two faces. Row 0 of the resulting state sees the same face H in
all three corners. The flip on atom 4 consumes other rows; it takes H's
rotation from 2 to 1. Now grow the five listed transparent substitutions
inside the all-H row. They add five internal faces and eighteen darts to
H, preserving H's rotation mod 3. For external residue 2 every internal
winding is zero; for residue 1 they read (0,0,+1,0,-1) in birth order.
These are boundary sums of derived vertex phases on the actual patch.
The prescribed interior row again has all three corners on H. Its atoms
are all fresh relative to the input legs, and no internal face visits it.

Iterate there. Previously completed internal faces keep their readings,
the original other face never meets the patch, and the old flip remains
legal. Its two target rotations on the base therefore stay the same for
all k. The internal signs sum to zero in each copy, so neutrality fixes
H's own winding at zero. The selected flip takes zero winding to exactly
k disjoint signed pairs; its literal inverse removes all of them.

Every path in the trivalent graph entering a nested copy must cross one
of its three input legs. The exterior-leg rows of each enclosing copy
survive, since the next expanded row has none of those legs. They form
disjoint separating vertex sets. The charged face boundaries in the innermost
copy contain none of its exterior-leg rows. Thus their distance from the
flipped rows grows at least as k. Distances reported below are measured
after the event from the two output rows. This is a nonlocality of the
face winding as a readout on the primal graph: the single extended face H
enters the vertex phases in all copies. The update itself consumes just
two rows. Every charged triangle neighbors H in the dual. The matching
centered neighborhoods before and after imply that no fixed-radius
function of even a triangular face's trivalent neighborhood can recover
its winding on all grown ribbons. The construction is an existence family under chosen legal
growth histories; it gives no frequency for the uniform random process.

uv run --with numpy --with scipy --with sympy --with networkx python tools/rewrite_vortex_locality.py
"""
import json
from collections import Counter, defaultdict, deque
from pathlib import Path

from rewrite_completed_transport import flips
from rewrite_face_curvature import transported_face_labels
from rewrite_face_perimeter_growth import patch
from rewrite_face_vortices import vertex_phases, vortices
from rewrite_growth_classification import substitute


HISTORY = ((0,19),(0,91),(1,141),(1,91),(5,137))
INTERIOR = 6


def template(catalogue):
    rows,owners = ((0,1,2),), [(0,0,0)]
    for birth,(v,i) in enumerate(HISTORY,1):
        data = catalogue[i]
        assert data['boundary_transparent']
        shape,_ = patch(data['rhs'])
        faces = owners.pop(v)+(birth,)
        owners.extend(tuple(faces[k] for k in row) for row in shape)
        rows = substitute(rows,v,data['rhs'])
    assert owners[INTERIOR]==(0,0,0) and all(atom>=3 for atom in rows[INTERIOR])
    size = Counter(f for row in owners for f in row)
    endpoints = defaultdict(list)
    for v,row in enumerate(rows):
        for p,a in enumerate(row):
            endpoints[a].append((v,p))
    assert all(owners[v]==(0,0,0) for a in range(3) for v,_ in endpoints[a])
    fields = []
    for outside in range(3):
        h = [outside]+[-size[f]%3 for f in range(1,len(size))]
        phase = [sum(h[f] for f in row)%3 for row in owners]
        winding = [0]*len(size)
        # Every internal face is closed inside the patch. Each fresh atom
        # contributes opposite directed increments to its two incident faces.
        for a,ends in endpoints.items():
            if a<3:
                continue
            (v,p),(w,q) = ends
            step = (0,1,-1)[(phase[w]-phase[v])%3]
            winding[owners[v][p]] += step
            winding[owners[w][q]] -= step
        assert all(x%3==0 for x in winding[1:])
        fields.append([x//3 for x in winding[1:]])
    assert size[0]-3==18 and fields==[[0]*5,[0,0,1,0,-1],[0]*5]
    return {'growth':HISTORY,'next_local_row':INTERIOR,'added_external_darts':size[0]-3,
            'internal_face_perimeters':[size[f] for f in range(1,len(size))],
            'internal_winding_by_external_residue':fields}


def expand(state,site,catalogue):
    local = [site]
    for v,i in HISTORY:
        consumed = local.pop(v)
        # Substitute renumbers every surviving row past the consumed row.
        # Keep the local indices of the open construction in that raw state.
        local = [a-int(a>consumed) for a in local]
        local.extend(range(len(state)-1,len(state)+2))
        state = substitute(state,consumed,catalogue[i]['rhs'])
    return state,local[INTERIOR]


def distances(state,sources):
    endpoints = defaultdict(list)
    for v,row in enumerate(state):
        for a in row:
            endpoints[a].append(v)
    neighbors = [set() for _ in state]
    for a,b in endpoints.values():
        neighbors[a].add(b)
        neighbors[b].add(a)
    dist = dict.fromkeys(sources,0)
    queue = deque(sources)
    while queue:
        v = queue.popleft()
        for w in neighbors[v]:
            if w not in dist:
                dist[w] = dist[v]+1
                queue.append(w)
    return dist


def run():
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    form = template(catalogue)
    state = substitute(((0,1,2),(1,2,0)),0,catalogue[6]['rhs'])
    site, atom = 0,4
    examples = []
    for k in range(129):
        if k in (0,1,2,4,8,16,32,64,128):
            before,owner,_ = vortices(state)
            _,_,_,h,_ = vertex_phases(state)
            face = owner[site,0]
            assert all(owner[site,p]==face for p in range(3)) and h[face]==2 and not any(before)
            event, = flips(state,atom=atom)
            assert site not in event['consumed_vertices']
            after,after_owner,adjacency = vortices(event['target'])
            paths,_,_,after_h,_ = vertex_phases(event['target'])
            mapped = after_owner[event['dart_map'][site,0]]
            assert after_h[mapped]==1 and after[mapped]==0
            assert Counter(x for x in after if x)==Counter({1:k,-1:k})
            inverse, = flips(event['target'],atom=event['fresh_atom'])
            assert not any(vortices(inverse['target'])[0])
            dist = distances(event['target'],(len(state)-2,len(state)-1))
            far = {s:max((min(dist[v] for v,_ in p) for f,p in enumerate(paths) if after[f]==s),default=0)
                   for s in (-1,1)}
            assert min(far.values())>=k
            radius = None
            if k:
                # Compare actual ordered atom triples at the same boundary
                # on both snapshots. Raw atom names agree in the retained
                # ball, which is stronger than an abstract graph isomorphism.
                labels = transported_face_labels(owner,event,after_owner)
                before_paths = vertex_phases(state)[0]
                f = max((f for f,x in enumerate(after) if x==1),
                        key=lambda f:min(dist[v] for v,_ in paths[f]))
                old = next(a for a,b in labels.items() if b==f)
                roots = {v for v,_ in paths[f]}
                old_roots = {v for v,_ in before_paths[old]}
                assert {event['target'][v] for v in roots} == {state[v] for v in old_roots}
                now = distances(event['target'],roots)
                then = distances(state,old_roots)
                radius = min(min(now[v] for v in (len(state)-2,len(state)-1)),
                             min(then[v] for v in event['consumed_vertices']))-1
                assert Counter((d,state[v]) for v,d in then.items() if d<=radius) == Counter(
                    (d,event['target'][v]) for v,d in now.items() if d<=radius)
                assert all(mapped in adjacency[i] and len(paths[i])==3 for i,x in enumerate(after) if x)
            examples.append({'copies':k,'relationships':len(state),'shared_face_perimeter':len(paths[mapped]),
                             'positive_units':after.count(1),'negative_units':after.count(-1),
                             'identical_ball_radius_around_furthest_positive_triangle':radius,
                             'furthest_charged_boundary_distance_by_sign':far})
        if k<128:
            state,site = expand(state,site,catalogue)
    return {'base_growth':[0,6], 'base_row_to_expand':0,'removed_atom':atom, 'patch':form, 'examples':examples}


if __name__ == '__main__':
    data = run()
    Path('data/rewrite-vortex-locality.json').write_text(json.dumps(data,indent=2)+'\n')
    print(data['examples'][-1])
