"""Which pairs of faces can carry all of the winding on a fixed ribbon?

For each face f, B[f,uv] is its signed count of steps u->v between
second neighbors on its boundary. Permuting the observed face holonomies
gives covariance c BB^T with c>0 when all three residues occur. Therefore

  x^T W = 0 for every assignment  <=>  B^T x = 0.

Indeed the variance is c ||B^T x||^2 and the mean is zero. Consequently
the attainable winding vectors span exactly im(B) over the reals, even
at fixed global residue counts. An isolated pair on i,j requires e_i-e_j
in that image. This holds exactly when the columns i,j of any basis of
the left nullspace coincide. This resolves ALL linear restrictions from
the face walks at once. Integer color assignments can impose more.

More explicitly, let a_u,b_u be indicators that site u has residue 1,2,
and lift the phases to l_u = a_u-b_u. On u->v the principal increment is
l_v-l_u + 3(a_u b_v-b_u a_v). Closed walks kill the gradient, giving
W = B(a b^T-b a^T), where B reads the upper triangular entries. Thus the
edge values must all come from a single pair of disjoint indicator vectors.
The comparison below enforces this nonlinear restriction jointly.

One spatial consequence admits a short proof without linear algebra.
A cut through at most three dual edges separating at least two faces on
each side has zero total winding on each side. Its oriented boundary in
the trivalent primal has degree zero or two at each vertex. Nonzero
circulation needs at least three steps, hence the only candidate is a
simple triangle. Orient it and inspect the unused third port of each
vertex. If all three point to the same side, the opposite side is one
triangular face. Its neighbors belong to one connected component after
removing the triangle's edges: neighboring exterior sectors meet across
each third port. So that cut isolates the face. Otherwise two ports point
to one side and one to the other. At the two like-turned vertices the
common exterior face continues along all three edges. On the inside the
two edges incident on the odd vertex have the same face. The like-turned
vertices therefore have the same three incident face identities (counting
multiplicity), hence the same phase. A triangle with a repeated phase has
zero winding. Loops and two-edge cycles have zero circulation separately.
The four-edge example below shows the threshold for a cut with at least
two faces on either side is sharp.

At that threshold the charge has a particularly simple local law. On each
boundary edge the two endpoint phases have two face terms in common; the
increment thus compares just the third identity at either end. The sum of
rows of B over the region is a balanced integral circulation on holonomy
sites with at most four steps. Cancel opposite traversals and loops. Any
nonzero remainder is one simple directed cycle of length 3 or 4. On three
sites it winds iff the three residues differ. On four sites it winds iff
all residues occur and the repeated residue occupies adjacent sites.
This predicts the full magnitude for each individual opening. Counts
alone give conditional charge probability 1 or 2/3 respectively when all
three residues occur and their ordering is shuffled on those sites.

On the informative graphs of the published contact survey, compare actual
contact to passive marks after this linear restriction. Then assign the
observed holonomies jointly without replacement and compute every face's
winding. Condition on one pair within the *original* perimeter-matched
eligible set; the two comparisons use exactly the same candidate locations.
The shuffled rotations are a static reference. In the raw dynamics each
face rotation is determined by its perimeter.

Only sites in nonzero columns of B affect the answer. For up to 12 such
sites, count all assignments with their exact multiplicity from the unused
faces. Otherwise sample permutations with the observed global counts.
Stopping depends only on the number of eligible assignments, never contact.
If all linearly admissible pairs have the same contact indicator the answer
is exact without counting. The actual state guarantees nonzero conditioning
mass. Report standard errors of paired differences over independent growth
histories and conditional sampling error separately.

uv run --with numpy --with scipy --with sympy --with networkx python tools/rewrite_vortex_winding_constraints.py
"""
import json
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from math import perm, prod, sqrt
from pathlib import Path
from random import Random
from statistics import mean, stdev

import numpy as np
from sympy import ZZ
from sympy.polys.matrices import DomainMatrix

from rewrite_completed_transport import flips
from rewrite_face_curvature import transported_face_labels
from rewrite_face_vortices import vertex_phases, vortices
from rewrite_vortex_contact import after_proposals, growth, pair_candidates
from rewrite_vortex_correlations import coefficient, representations


def linear_constraints(rows):
    edges = sorted(set().union(*rows))
    index = {e: i for i,e in enumerate(edges)}
    transpose = DomainMatrix.from_dok(
        {(index[e],f): ZZ(k) for f,row in enumerate(rows) for e,k in row.items()},
        (len(edges), len(rows)), ZZ)
    # Compare columns of an integral basis of the rational nullspace.
    # No threshold on singular values enters a claim of impossibility.
    basis = transpose.nullspace().to_Matrix()
    assert basis.rows  # constant total winding vanishes on the closed surface
    return edges, list(zip(*basis.tolist())), len(rows)-basis.rows


def assignment_counts(rows, holonomies, edges, dual, allowed, seed):
    sites = sorted({x for edge in edges for x in edge})
    site_index = {v:i for i,v in enumerate(sites)}
    u, v = np.asarray([(site_index[a],site_index[b]) for a,b in edges]).T
    faces = [f for f,row in enumerate(rows) if row]
    matrix = np.asarray([[rows[f].get(e,0) for f in faces] for e in edges], dtype=np.int32)
    outcomes = np.zeros((len(faces),len(faces)), dtype=np.int32)
    for a,b in allowed:
        i, j = faces.index(a), faces.index(b)
        outcomes[i,j] = outcomes[j,i] = 1+int(dual.has_edge(a,b))
    def readings(colors):
        # Subtracting the gradient gives the integer winding directly. All
        # edges between the two residue classes share one global assignment.
        au, av = colors[:,u], colors[:,v]
        crossings = ((au == 1) & (av == 2)).astype(np.int32) - ((au == 2) & (av == 1))
        circulation = crossings @ matrix
        # Neutrality makes absolute winding two a single positive/negative pair.
        valid = np.abs(circulation).sum(axis=1) == 2
        return valid*outcomes[circulation.argmax(axis=1), circulation.argmin(axis=1)]

    n = len(sites)
    if n <= 12:
        # Count ordered partial colorings by occupancy first. The number
        # of full extensions depends solely on these counts, including
        # when several active sites have the same measured holonomy.
        by_count = Counter()
        powers = 3**np.arange(n, dtype=np.int64)
        for start in range(0,3**n,2048):
            codes = np.arange(start,min(start+2048,3**n))[:,None]
            colors = (codes//powers) % 3
            classes = readings(colors)
            packed = ((colors==0).sum(axis=1)*(n+1)+(colors==1).sum(axis=1))*3+classes
            counts = np.bincount(packed[classes>0])
            by_count.update({int(k):int(counts[k]) for k in counts.nonzero()[0]})
        totals = Counter()
        available = Counter(holonomies)
        for k, count in by_count.items():
            occupancy, outcome = divmod(k,3)
            k0,k1 = divmod(occupancy,n+1)
            multiplicity = prod(perm(available[j],part) for j,part in enumerate((k0,k1,n-k0-k1)))
            totals[outcome] += count*multiplicity
        return {'exact_contact_probability': str(Fraction(totals[2],sum(totals.values()))),
                'active_sites_enumerated': n}
    rng = np.random.default_rng(seed)
    batch = np.broadcast_to(holonomies,(1024,len(holonomies)))
    retained = contacts = proposals = 0
    while proposals < 262144 and retained < 1024:
        classes = readings(rng.permuted(batch,axis=1)[:,:n])
        retained += int(np.count_nonzero(classes))
        contacts += int(np.count_nonzero(classes==2))
        proposals += len(classes)
    return {'sampled_assignments': proposals, 'retained_assignments': retained,
            'contacts_in_retained_assignments': contacts}


def observe(state, seed):
    winding,_,_ = vortices(state)
    dual, signs, _, matched = pair_candidates(state, winding)
    rows, values = representations(state)[0][1]
    edges, signatures, rank = linear_constraints(rows)
    allowed = [(a,b) for a,b in matched if signatures[a] == signatures[b]]
    assert tuple(sorted(signs)) in allowed
    contact = sum(dual.has_edge(a,b) for a,b in allowed)
    if contact == 0 or contact == len(allowed):
        joint = {'exact_contact_probability': str(int(contact>0))}
    else:
        joint = assignment_counts(rows,values,edges,dual,allowed,seed+361003)
    return {'growth_seed': seed, 'in_contact': dual.has_edge(*signs), 'winding_span_dimension': rank,
            'matched_pairs': len(matched), 'adjacent_matched_pairs': sum(dual.has_edge(*p) for p in matched),
            'linearly_admissible_pairs': len(allowed), 'adjacent_linearly_admissible_pairs': contact,
            'joint_holonomy_permutation': joint}


def summarize(observations):
    linear, joint, errors = [], [], []
    for r in observations:
        linear.append(r['adjacent_linearly_admissible_pairs']/r['linearly_admissible_pairs'])
        estimate = r['joint_holonomy_permutation']
        if 'exact_contact_probability' in estimate:
            joint.append(float(Fraction(estimate['exact_contact_probability'])))
            errors.append(0)
        elif estimate['retained_assignments']:
            k = estimate['retained_assignments']
            p = estimate['contacts_in_retained_assignments']/k
            joint.append(p)
            errors.append(p*(1-p)/(k-1) if k>1 else 0.25)
        else:
            joint.append(None)
    def difference(xs):
        delta = [int(r['in_contact'])-p for r,p in zip(observations,xs)]
        return {'expected_contacts': sum(xs), 'mean_observed_minus_reference': mean(delta),
                'paired_standard_error': stdev(delta)/sqrt(len(delta))}
    result = {'graphs': len(observations), 'observed_contacts': sum(r['in_contact'] for r in observations),
              'graphs_allowing_both_distances_after_linear_constraints': sum(0<p<1 for p in linear),
              'linear_constraints': difference(linear), 'graphs_without_retained_assignments': joint.count(None)}
    if None not in joint:
        result['joint_holonomy_permutation'] = {**difference(joint),
            'sampling_standard_error_of_expected_contacts': sqrt(sum(errors))}
    else:
        known = sum(x for x in joint if x is not None)
        result['expected_contacts_including_unresolved_graphs'] = [known,known+joint.count(None)]
    return result


def preparation(job):
    n,seed,rules = job
    state = after_proposals(growth(n,seed,rules), Random(seed+10000000),6*n)
    return observe(state,seed)


def four_edge_cut(rules):
    seed = 929223404
    state = after_proposals(growth(24,seed,rules),Random(seed+99991),144)
    paths,twin,owner,_,phase = vertex_phases(state)
    winding,_,adjacency = vortices(state)
    region = {0,1}
    outside = set(range(len(paths)))-region
    # Require both sides connected so a disjoint extra face cannot inflate
    # the region. Recover and trace the actual oriented material boundary.
    for side in (region,outside):
        visited, pending = set(), [min(side)]
        while pending:
            f = pending.pop()
            if f not in visited:
                visited.add(f)
                pending.extend((adjacency[f]&side)-visited)
        assert visited == side
    boundary = {d[0]: twin[d][0] for f in region for d in paths[f] if owner[twin[d]] in outside}
    assert sum(1 for f in region for d in paths[f] if owner[twin[d]] in outside) == len(boundary) == 4
    ordered = [min(boundary)]
    for _ in range(3):
        ordered.append(boundary[ordered[-1]])
    assert boundary[ordered[-1]] == ordered[0] and len(set(ordered)) == 4
    inside = sum(winding[f] for f in region)
    assert sum((0,1,-1)[(phase[boundary[u]]-phase[u]) % 3] for u in ordered) == 3*inside == 3
    closures = []
    for event in flips(state):
        target = event['target']
        _,t,owners,_,_ = vertex_phases(target)
        labels = transported_face_labels(owner,event,owners)
        moved_region = tuple(sorted(labels[f] for f in region))
        if boundary_lengths(t,owners).get(moved_region) == 3:
            w,_,_ = vortices(target)
            assert not any(w)
            # The inverse is an actual opening from zero winding. It puts
            # opposite signed units on either side of the enlarged boundary.
            back, = flips(target, atom=event['fresh_atom'])
            back_winding,back_owner,_ = vortices(back['target'])
            backwards = transported_face_labels(owners,back,back_owner)
            assert sum(back_winding[backwards[f]] for f in moved_region) == inside
            closures.append({'removed_atom': event['removed_atom'], 'kind': event['kind'],
                             'inverse_removed_atom': event['fresh_atom']})
    assert closures
    return {'relationships': 24, 'growth_seed': seed, 'proposal_seed': seed+99991, 'atom_proposals': 144,
            'region_faces': sorted(region), 'complement_faces': sorted(outside),
            'boundary_vertices': ordered, 'boundary_phases': [phase[u] for u in ordered],
            'region_winding': inside, 'single_flips_to_a_three_edge_cut_and_zero_winding': closures}


def boundary_lengths(twin,owner):
    shared = Counter()
    perimeter = Counter()
    for d,q in twin.items():
        a,b = owner[d], owner[q]
        if a != b:
            perimeter[a] += 1
            if a < b:
                shared[a,b] += 1
    return {(a,b):perimeter[a]+perimeter[b]-2*m for (a,b),m in shared.items()}


def opening_cycle(rows, region):
    net = Counter(rows[region[0]])
    net.update(rows[region[1]])
    steps = [(a,b) if k>0 else (b,a) for (a,b),k in net.items() if k]
    assert all(abs(k)<=1 for k in net.values())
    if not steps:
        return []
    nxt = dict(steps)
    assert len(nxt) == len(steps) and nxt.keys() == set(nxt.values())
    order = [min(nxt)]
    while nxt[order[-1]] != order[0]:
        order.append(nxt[order[-1]])
    assert len(order) == len(steps) and len(order) in (3,4)
    return order


def opening_rates(job):
    """Count all raw (atom, adjacent two-face region) transitions from three
    exterior edges to four, retaining adjacency on both sides of the flip."""
    n,rules = job
    totals, charged, errors = Counter(), Counter(), []
    first_seed = 169913000+n*1000
    for seed in range(first_seed,first_seed+256):
        state = after_proposals(growth(n,seed,rules),Random(seed+2300000),6*n)
        paths,twin,owner,_,_ = vertex_phases(state)
        before,_,_ = vortices(state)
        regions = [r for r,k in boundary_lengths(twin,owner).items() if k==3]
        assert all(before[a]+before[b]==0 for a,b in regions)
        local = [0,0,0.]
        if regions:
            for event in flips(state):
                target = event['target']
                paths,twin,new_owner,h,_ = vertex_phases(target)
                sizes = boundary_lengths(twin,new_owner)
                labels = transported_face_labels(owner,event,new_owner)
                opened = [tuple(sorted((labels[a],labels[b]))) for a,b in regions]
                opened = [r for r in opened if sizes.get(r)==4]
                if not opened:
                    continue
                rows,_ = representations(target)[0][1]
                winding,_,_ = vortices(target)
                for r in opened:
                    cycle = opening_cycle(rows,r)
                    colors = [h[x] for x in cycle]
                    m = len(colors)
                    distinct = len(set(colors))==3
                    adjacent = any(c==colors[(i+1)%m] for i,c in enumerate(colors))
                    carries = distinct and (m==3 or adjacent)
                    assert int(carries)==abs(winding[r[0]]+winding[r[1]])
                    totals[m]+=1
                    charged[m]+=int(carries)
                    local[0]+=1
                    local[1]+=int(carries)
                    local[2]+=float(coefficient(colors))*m
        errors.append(local)
    count = sum(totals.values())
    # Raw rates count each (region, atom) opening. Independent growth histories
    # are the replicates for uncertainty; several openings can share a graph.
    residual = sum(x-y for _,x,y in errors)/count
    influences = [(x-y-residual*k)*len(errors)/count for k,x,y in errors]
    return {'relationships': n, 'histories': len(errors), 'first_growth_seed': first_seed,
            'opening_counts_by_cycle_length': dict(sorted(totals.items())),
            'charged_openings_by_cycle_length': dict(sorted(charged.items())),
            'expected_charged_openings_with_local_counts': sum(row[2] for row in errors),
            'charged_fraction_minus_local_permutation': residual,
            'paired_standard_error': stdev(influences)/sqrt(len(errors))}


def run():
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    rules = [r['rhs'] for r in catalogue if r['boundary_transparent']]
    contact = json.loads(Path('data/rewrite-vortex-contact.json').read_text())
    output = []
    with ProcessPoolExecutor(max_workers=4) as pool:
        for survey in contact:
            if 'held_out_after_four_proposals_per_atom' not in survey:
                continue
            n = survey['relationships']
            held = survey['held_out_after_four_proposals_per_atom']
            rows = list(pool.map(preparation,[(n,s,rules) for s in held['retained_growth_seeds']]))
            result = summarize(rows)
            assert result['observed_contacts'] == held['contacts']
            assert abs(sum(r['adjacent_matched_pairs']/r['matched_pairs'] for r in rows)
                       - held['expected_contacts_for_passive_pairs']) < 1e-10
            output.append({'relationships': n, **result, 'observations': rows})
        openings = list(pool.map(opening_rates,[(n,rules) for n in (32,64)]))
    return {'four_edge_cut': four_edge_cut(rules), 'opening_of_two_face_regions': openings, 'contact': output}


if __name__ == '__main__':
    results = run()
    Path('data/rewrite-vortex-winding-constraints.json').write_text(json.dumps(results,indent=2)+'\n')
    for result in results['contact']:
        print({k:v for k,v in result.items() if k!='observations'})
