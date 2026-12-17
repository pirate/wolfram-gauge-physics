"""Which port holonomies are distinguishable from short local histories?

Use the uniform 49-rule and flip proposals of rewrite_local_histories.
The observers have persistent site addresses. They never read slots,
atom names or the selected growth rule. Compare joint probabilities
over repeated runs from the same state. Use these reports:

  GF: my first growth is my first event, followed locally by a flip.
      Compare pairs of bits at three proposals as in rewrite_local_histories.
  F^k: my first event is a flip, and each next event on the two outputs
      of the LAST flip is a flip, up to k flips. Compare pairs of bits
      at k proposals. Both sites must participate from the first step,
      so they see the same chain. Every word has probability (5n/2)^-k.
  At k=2 also ask a third site whether a flip has consumed its original
      row. The first two sites already exhaust both inputs of flip one.
      The third bit therefore locates the other input of flip two, if
      it used one of the original rows. There are no shared event IDs.

The GF fiber on any simple cubic incidence graph
------------------------------------------------
Each edge is classified by GF as touching a parent (P), joining equal
children or joining unequal children. Draw the arrows from each vertex
to its parent neighbor. A connected component of P is either a tree with
one mutual edge or unicyclic with a directed cycle. Indeed every vertex
chooses one edge, every P edge is chosen, and only mutual edges count
twice. A tree can choose any edge as mutual, with all other arrows forced
toward it. A cycle has two directions, with all branches forced inward.

The complementary graph H has degree at most two. On a path, choosing
the first child slot forces the next by the edge class and then the
opposite slot at every internal vertex. A cycle closes for either initial
choice since the data are realizable. An isolated vertex has two orders
of its remaining ports. The free choice per H component is independent
of the parent selectors, including at endpoints of paths. Thus the
number of compatible ordered states with sites fixed, modulo atom names,
is 2**(components(H) + unicyclic_components(P)) times the product of
edge counts over tree components of P.

Gauge observable
----------------
An oriented link reads destination slot minus source slot mod 3. Cyclic
shifts of the local slot origins add a coboundary. On K3,3 the four
rectangles (0,3,i,j,0), i=1,2 and j=4,5, are an integral cycle basis:
each uses its own chord off the spanning tree at 0 and 3. Measure their
four sums as a single vector up to one common sign. Reversing the child
order everywhere negates every sum and preserves the reports at all
depths. Reflection permutes the 49 growth rules and reverses the disk
boundary of each flip, mapping its unique alternative to the reflected
alternative. This is why the enumeration can take one of each mirror pair.

All 6**6 orderings of the fixed K3,3 are considered, without assuming
that every ordering is reachable from one seed. GF plus F^2 and F^3
determines flatness and ribbon genus. Even all F^k together with GF can
miss holonomy on a specified loop. For the witness below, after ANY
possible first flip on the same addressed pair, the target with the two
outputs marked is isomorphic up to reflection. The isomorphism may be
different for each pair and may permute bystanders. It bijects the next
flips touching those outputs, and inductively every continuation. The
two initial states need not be inequivalent as unaddressed graphs.
Adding the third site's bit at the second flip to the short readings
recovers the entire vector up to sign, even where the slot orders remain
ambiguous. The all-depth obstruction concerns this particular pair of
reports, not every conceivable two-site measurement.

uv run --with numpy --with scipy --with sympy --with networkx python tools/rewrite_history_holonomy.py
"""
import json
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import permutations, product
from math import prod
from pathlib import Path

import networkx as nx

from rewrite_completed_transport import flips
from rewrite_growth_classification import boundary_canonical
from rewrite_local_histories import growth_weights
from rewrite_port_growth_sectors import port_potential
from rewrite_shared_incidence import ribbon


def mirror(state):
    return tuple((x, b, a) for x, a, b in state)


def links(state):
    ends = {}
    for v, row in enumerate(state):
        for q, atom in enumerate(row):
            if atom in ends:
                u, p = ends[atom]
                yield u, v, p, q
            else:
                ends[atom] = (v, q)


def first_reports(state, weights):
    return tuple(sorted((u, v, weights[p][q]) for u, v, p, q in links(state)))


def fiber_size(report):
    parents, children = nx.Graph(), nx.Graph()
    for u, v, weight in report:
        parents.add_nodes_from((u, v))
        children.add_nodes_from((u, v))
        (parents if weight == 49**2 else children).add_edge(u, v)
    choices = []
    for vertices in nx.connected_components(parents):
        m = parents.subgraph(vertices).number_of_edges()
        assert m in (len(vertices)-1, len(vertices)) and m > 0
        choices.append(2 if m == len(vertices) else m)
    return 2**nx.number_connected_components(children) * prod(choices)


def holonomy(state):
    # Use the same site addresses for every state. Sorting the four
    # components or choosing the sign separately on each loop loses data.
    offset = {(u, v): q-p for u, v, p, q in links(state)}
    vector = tuple((offset[0, 3] - offset[i, 3] + offset[i, j] - offset[0, j]) % 3
                   for i in (1, 2) for j in (4, 5))
    return min(vector, tuple(-x % 3 for x in vector))


@lru_cache(100000)
def continuations(state, remaining):
    if remaining == 1:
        # At the last step only eligibility matters. A flip consumes two
        # distinct rows and accepts a parent or two equal child slots.
        return sum(u != v and v >= len(state)-2 and (p == q or not p*q)
                   for u, v, p, q in links(state))
    return sum(continuations(e['target'], remaining-1) for e in flips(state)
               if e['consumed_vertices'][1] >= len(state)-2)


def chain(state, length):
    return tuple(sorted((e['consumed_vertices'], continuations(e['target'], length-1))
                        for e in flips(state)))


def third_site(state):
    counts = Counter()
    for first in flips(state):
        pair = first['consumed_vertices']
        old = [i for i in range(len(state)) if i not in pair]
        for second in flips(first['target']):
            u, v = second['consumed_vertices']
            if u < len(old) <= v:
                counts[pair, old[u]] += 1
    return tuple(sorted(counts.items()))


def marked_target(state):
    """Forget bystander addresses and keep just the unordered two outputs."""
    def code(order, slots):
        names = {}
        return tuple(names.setdefault(state[i][p], len(names)) for i in order for p in slots)
    return min(code(old + new, slots) for old in permutations(range(4))
               for new in ((4, 5), (5, 4)) for slots in ((0, 1, 2), (0, 2, 1)))


def witness(a, b, weights):
    assert first_reports(a, weights) == first_reports(b, weights)
    signatures = [sorted((e['consumed_vertices'], marked_target(e['target']))
                         for e in flips(state)) for state in (a, b)]
    assert signatures[0] == signatures[1] and holonomy(a) != holonomy(b)
    first, second = (dict(third_site(state)) for state in (a, b))
    key = min(k for k in first.keys() | second.keys() if first.get(k, 0) != second.get(k, 0))
    return {'states': [a, b], 'holonomies_up_to_common_sign': [holonomy(a), holonomy(b)],
            'initial_pair_and_third_site': key,
            'two_flip_words': [first.get(key, 0), second.get(key, 0)]}


def refine(groups, observation):
    # A singleton here is already a global mirror pair. No future
    # reflection-invariant observation can split it or merge classes.
    result = []
    for group in groups:
        classes = defaultdict(list)
        for a in group:
            classes[observation(a)].append(a)
        result.extend(c for c in classes.values() if len(c) > 1)
    return result


def summarize(groups, total):
    profiles = [[holonomy(a) for a in group] for group in groups]
    return {
        'classes': total - sum(len(group)-1 for group in groups),
        'ambiguous_flatness': sum(len({any(h) for h in row}) > 1 for row in profiles),
        'ambiguous_genus': sum(len({ribbon(a)['orientable_thickening_genus'] for a in group}) > 1
                               for group in groups),
        'ambiguous_holonomy_up_to_common_sign': sum(len(set(row)) > 1 for row in profiles),
    }


def run():
    raw = json.loads(Path('data/rewrite-port-collective.json').read_text())
    seed = tuple(map(tuple, raw['K33_certificate']['state']))
    bank = json.loads(Path('data/rewrite-growth-classification.json').read_text())
    rules = [tuple(map(tuple, e['rhs'])) for e in bank['connected_rules'] if e['boundary_transparent']]
    swap = {1: 2, 2: 1}
    assert {boundary_canonical(tuple(tuple(swap.get(x, x) for x in row) for row in mirror(rule)))
            for rule in rules} == set(rules)
    weights, _ = growth_weights(rules)
    classes = defaultdict(list)
    for a in product(*(permutations(row) for row in seed)):
        if a < mirror(a):
            assert (not any(holonomy(a))) == (port_potential(a) is not None)
            classes[first_reports(a, weights)].append(a)
    total = sum(map(len, classes.values()))
    assert total * 2 == 6**6
    assert all(fiber_size(key) == 2*len(group) for key, group in classes.items())
    base = first_reports(seed, weights)
    assert fiber_size(base) == 40 and not refine([classes[base]], lambda a: chain(a, 2))
    groups = [group for group in classes.values() if len(group) > 1]
    results = {'orderings': 2*total, 'GF': summarize(groups, total)}
    for length in (2, 3):
        groups = refine(groups, lambda a: chain(a, length))
        results[f'through_{length}_flips'] = summarize(groups, total)
    assert results['through_2_flips']['ambiguous_flatness'] > 0
    assert results['through_3_flips']['ambiguous_flatness'] == 0
    assert results['through_3_flips']['ambiguous_genus'] == 0
    results['with_third_site_at_second_flip'] = summarize(refine(groups, third_site), total)
    assert results['with_third_site_at_second_flip']['ambiguous_holonomy_up_to_common_sign'] == 0
    # The marked target comparison is an all-length certificate, independent
    # of the depth at which we stopped enumerating chain counts.
    a = ((1, 0, 2), (3, 4, 5), (8, 6, 7), (6, 3, 0), (1, 7, 4), (5, 2, 8))
    b = ((1, 0, 2), (5, 4, 3), (6, 8, 7), (3, 6, 0), (1, 7, 4), (8, 2, 5))
    assert all(sorted(row) == sorted(ref) for state in (a, b) for row, ref in zip(state, seed))
    results['all_depths'] = witness(a, b, weights)
    return results


if __name__ == '__main__':
    result = run()
    Path('data/rewrite-history-holonomy.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result))
