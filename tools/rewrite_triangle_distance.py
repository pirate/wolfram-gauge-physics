"""What scale and causal order are implicit in the recovered adjacency?

Start at a simple triangle-free cubic state such as the reachable K3,3.
For the growth history use any of 100, 101, 137, 149 at each chosen site,
in any order, without intervening flips. These four transparent rules
place one old port on each vertex of a new triangle. The later observation
uses rewrite_local_histories on independent continuations of the endpoint.

1. Recover the partial order without the growth log.

Simplicity is preserved. A new triangle crossing the replacement would
need either two outside links on one new row or two old links to the
same neighbor. Both are impossible. Hence the triangles at any stage
are precisely the last growths whose outputs have not grown further.
They are disjoint. Contracting them undoes those events in any order.
Induction reconstructs the sets of final rows descending from each growth,
and inclusion gives all their dependencies. Unrelated growths commute.
If h events are recovered, the number of orders of these particular
events is h! / product_e h_e, where h_e counts the subtree including e:
interleave the orders of the child subtrees with multinomial coefficients.
This says nothing about which of the four rules was used at an event.
An unknown seed with triangles would confound pre-existing triangles
with such growths.

2. Intrinsic volume dimension for bounded variation in growth depth.

Suppose all current rows have depth between K and K+b for fixed b. A
complete k-level descendant patch has 3**k rows. Its diameter and all
three distances between the boundary rows equal 2**k-1. Indeed crossing
between siblings uses at most two subdiameters plus one edge. Between
corners the direct route needs both subdiameters, and using the third
sibling can only lengthen it. Extra refinements contract back to this
patch and the patch refines further to depth k+b. Thus its internal
diameter is at most 2**(k+b)-1 and a crossing still needs >= 2**k-1.

For 1 <= r <= 2**K, take k = ceil(log2 r). A ball can meet at most
four such patches rooted at depth K-k. Traversing two inter-patch edges
already costs at least 2**k+1. This bounds volume above by 4*3**(k+b).
For a lower bound take k = floor(log2(r+1))-b. When k >= 0 the whole
patch containing the center fits (cap k at K), otherwise one row suffices.
Uniformly over centers, |B(r)| = Theta_b(r**(log(3)/log(2))). This is a
volume exponent under a schedule assumption. Arbitrary asynchronous
growth still admits the inverse in part 1.

3. Exponential locality at any fixed finite time, even during later growth.

Turn on both growth and flips at unit rates from the recovered state.
By rewrite_contact_distance it suffices to bound bond connectivity with
p = 1-exp(-t). Inside a k-level patch, for one specified corner to reach
another it must cross k disjoint two-edge cuts: at each scale its nested
subpatch has only two exits toward its siblings inside the patch. Thus
the crossing probability is at most q = (1-(1-p)**2)**k. This remains
true with extra refinements. For any finite t choose k with 2*p*q <= 1/2.

If K >= k, a simple open path crossing l >= 1 inter-patch edges must
traverse l-1 distinct intermediate patches: a second traversal would
require four exits. This applies to intermediate traversals even if the
path later returns to an endpoint patch.
There are at most 3*2**(l-1) possible routes from a starting patch, each
with probability <= p**l q**(l-1) by independence. A route implies an
ordinary path of length <= (l+1)*2**(k+b)-1 by using internal shortest
paths, so l >= L = floor(d/2**(k+b)) for original distance d. For L>=1
the sum is at most 6p * 2**(1-L). This bounds total variation of local
records at fixed t exponentially in the recovered distance, uniformly
as K grows. The constants depend on time. No linear speed follows.

uv run --with numpy --with scipy --with sympy --with networkx python tools/rewrite_triangle_distance.py
"""
import json
from collections import Counter, defaultdict
from math import factorial, prod
from pathlib import Path
from random import Random

import networkx as nx

from rewrite_growth_classification import substitute
from rewrite_local_histories import reports


def ancestry(graph):
    """Contract exposed triangles. Only unordered neighbor pairs are needed."""
    graph = nx.relabel_nodes(graph, lambda v: frozenset([v]))
    events, layers = set(), []
    while True:
        triangles = [c for c in nx.enumerate_all_cliques(graph) if len(c) == 3]
        if not triangles:
            break
        replacement = {}
        for triple in triangles:
            family = frozenset.union(*triple)
            events.add(family)
            for node in triple:
                assert node not in replacement
                replacement[node] = family
        layers.append(len(triangles))
        # Only the internal triangle edges disappear. Parallel edges to
        # another patch would violate simplicity of the preceding state.
        previous = nx.Graph()
        for u, v in graph.edges:
            a, b = replacement.get(u, u), replacement.get(v, v)
            if a != b:
                assert not previous.has_edge(a, b)
                previous.add_edge(a, b)
        graph = previous
    orders = factorial(len(events)) // prod((len(e)-1)//2 for e in events)
    return graph, events, layers, orders


def grow(seed, rules, schedule):
    """Keep the actual log separate for comparison after reconstruction."""
    rng = Random(31415)
    state, ancestors = seed, [()] * len(seed)
    count = 0
    for batch in schedule:
        selected = rng.sample(range(len(state)), batch)
        for v in sorted(selected, reverse=True):
            state = substitute(state, v, rng.choice(rules))
            lineage = (*ancestors.pop(v), count)
            ancestors.extend([lineage]*3)
            count += 1
    # Remove any hints from relative row order.
    shuffle = rng.sample(range(len(state)), len(state))
    descendants = defaultdict(set)
    for i, v in enumerate(shuffle):
        for e in ancestors[v]:
            descendants[e].add(i)
    return tuple(state[v] for v in shuffle), set(map(frozenset, descendants.values()))


def run():
    seed = json.loads(Path('data/rewrite-port-collective.json').read_text())['K33_certificate']['state']
    seed = tuple(map(tuple, seed))
    rules = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    growths = [rules[i]['rhs'] for i in (100, 101, 137, 149)]
    records = []
    for schedule in ([1]*10, [6, 7], [6, 18]):
        state, reference = grow(seed, growths, schedule)
        n = len(state)
        bits, _ = reports(state, rules[101]['rhs'])
        # The chronological reconstruction has no access to slot-specific
        # reports. Two growth orders give two words per shared atom.
        assert set(bits.values()) == {2}
        graph = nx.Graph(list(bits))
        assert len(graph) == n
        base, events, layers, orders = ancestry(graph)
        assert nx.is_isomorphic(base, nx.complete_bipartite_graph(3, 3))
        assert events == reference
        sizes = Counter(len(e) for e in events)
        balls = []
        for r in (1, 2, 4):
            counts = [len(nx.single_source_shortest_path_length(graph, v, cutoff=r)) for v in graph]
            balls.append({'radius': r, 'minimum': min(counts), 'maximum': max(counts)})
        records.append({'growths_per_batch': schedule, 'rows': n,
                        'exposed_triangles': layers, 'descendant_sizes': dict(sizes),
                        'orders': orders, 'ball_volumes': balls})
    return records


if __name__ == '__main__':
    results = run()
    Path('data/rewrite-triangle-distance.json').write_text(json.dumps(results, indent=2) + '\n')
    print(json.dumps(results))
