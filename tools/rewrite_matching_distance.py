"""Which geometry can be recovered from counts of disjoint flips?

Start with any finite paired state. There is one site per relationship,
three ports per site and one edge per atom. The observer can address the
sites and distinguish outputs of its own growths. It sees no atom names,
incidence lists, participating rows or flip targets. It may repeat a
preparation. Its reading Z[k] counts sets of k completed flips available
on disjoint rows. Equivalently k! Z[k] counts ordered histories in which
every flip uses only rows present at the start of the flip stage. Such
flips commute up to fresh names. This is a global reading.

Two boundary-transparent growths suffice after one uniform growth:

  101: (x,a,b) -> (x,h,j), (h,a,k), (k,b,j)
   14: (x,a,b) -> (x,a,h), (j,b,k), (j,k,h)
   15: (x,a,b) -> (x,a,h), (j,b,k), (k,h,j)

Rule 101 puts the original ports on distinct rows of an enabled triangle.
All old links are now enabled because both children land in slot 1.
On any of these three rows, switching 14 to 15 rotates only the last
row's parent. Both have exactly two internal flips. Writing A,B,C for
the three outputs, they go from AC,BC to BC,BC (two different atoms).
Every external slot stays the same across the switch. In particular
the port of the ORIGINAL site is on A, whether it was parent or child.

Reconstruct even the ordered pairing using only Z[3]
----------------------------------------------------
Apply a second growth to every row. Write T(S) for Z[3] with the ports
in S switched to 15, the rest using 14. The number of flips is constant.
Label the one changing flip per port by its port, irrespective of which
atom now enables it. Changing flips from different ports never conflict.
Hence a triple's contribution can depend jointly on switches i,j only
if it contains both changing flips and a third fixed flip between their
two patches. The mixed difference is then the product of changes in
compatibility with that fixed flip: +1 on A, -1 on B. All triples of
changing flips are constant. The polynomial T in binary switches has
degree at most two. Z[1] and Z[2] have zero mixed differences.

Every original atom links A to A, contributing +1. Within each original
site the three additional links from rule 101 contribute +1, +1, -1 on
port pairs 01, 02, 12 respectively (AA, BB, BA). Thus for distinct ports

    T({i,j}) - T({i}) - T({j}) + T({}) = [i paired to j] + triangle(i,j).

Even self-pairings are recovered. In fact a mixed difference against a
set of ports reads one bit of the partner's address, after subtracting
the known triangle terms. This needs O(n log n) scalar readings for the
entire ordered state up to atom names, without searching graph layouts.

Distance and multiplicity from just two selected sites
------------------------------------------------------
Instead leave all sites except u,v with only their first growth. Use
14 or 15 together on the three second growths of each selected site.
Let Z_ab(z) = sum_k Z_ab[k] z**k, with a,b the two switches. Then

    Z_00 Z_11 - Z_01 Z_10 = N z**(2d+1) + higher powers,

where d is the original distance and N counts shortest paths including
parallel atoms. For disconnected sites the polynomial is zero.

Proof: give each flip a variable. In log Z a monomial must have support
connected by conflicts (shared rows). Otherwise setting all other variables
to zero factors Z and the logarithm splits. Take the mixed difference of
log Z. This has the same leading term as the determinant above since all
four series have constant term one. A surviving connected term needs a
changing flip at each end. Between them it needs at least d original
links, and between consecutive links at least one internal flip since
the old ports lie on distinct rows. Equality requires a shortest path,
one unique triangle edge at each intermediate site and no repetitions.
Each changing flip touches the respective original link only in option
14. The minimal conflict graph is therefore a path on 2d+1 flips.

For a path on k flips the square-free coefficient in log Z is (-1)**(k-1).
Indeed P_k = P_{k-1} + x_k P_{k-2} for its independent-set polynomial.
The coefficient of x_k in log P_k is P_{k-2}/P_{k-1}. Taking the next
linear coefficient gives -P_{k-3}/P_{k-2}, and so on down to +/-1.
Each shortest path thus contributes exactly +1. This interaction in
counts of competing histories does not require a signal to travel.

uv run --with numpy --with scipy --with sympy --with networkx python tools/rewrite_matching_distance.py
"""
import json
from collections import Counter, deque
from functools import lru_cache
from itertools import combinations
from math import comb
from pathlib import Path

from rewrite_completed_transport import flips
from rewrite_growth_classification import substitute


def prepare(state, rules, switches, sites):
    # Removing row zero repeatedly leaves the outputs in original site
    # order. Descending indices then keep the remaining port addresses valid.
    for _ in state:
        state = substitute(state, 0, rules[101])
    for v in sorted(sites, reverse=True):
        for i in range(3*v + 2, 3*v - 1, -1):
            state = substitute(state, i, rules[15 if i in switches else 14])
    return state


def triples(state):
    """Count independent triples by inclusion-exclusion on conflicting pairs."""
    edges = [e['consumed_vertices'] for e in flips(state)]
    incident = [set() for _ in state]
    for i, (u, v) in enumerate(edges):
        incident[u].add(i)
        incident[v].add(i)
    # Sets count a pair conflicting at both its ends only once.
    adj = [(incident[u] | incident[v]) - {i} for i, (u, v) in enumerate(edges)]
    pairs = sum(map(len, adj)) // 2
    wedges = sum(comb(len(row), 2) for row in adj)
    triangles = sum(len(row & adj[j]) for row in adj for j in row) // 6
    m = len(edges)
    return comb(m, 3) - (m - 2)*pairs + wedges - triangles


def reconstruct(n, read):
    """Use only integer triple counts. No graph or event data enter the inverse."""
    ports = range(3*n)
    zero = read(frozenset())
    single = [read(frozenset([i])) - zero for i in ports]
    partner = [0] * len(ports)
    for bit in range((3*n - 1).bit_length()):
        group = frozenset(j for j in ports if j & (1 << bit))
        total = read(group)
        for i in ports:
            # Toggle i once, comparing it to the same toggle in isolation.
            delta = total - read(group - {i}) if i in group else read(group | {i}) - total
            start = 3*(i//3)
            known = sum(1 if i == start or j == start else -1
                        for j in range(start, start + 3) if j != i and j in group)
            digit = delta - single[i] - known
            assert digit in (0, 1)
            partner[i] |= digit << bit
    assert all(i != j and partner[j] == i for i, j in enumerate(partner))
    return partner


def multiply(a, b):
    result = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i+j] += x*y
    return tuple(result)


def polynomial(state):
    """Full count at every size by deleting a vertex or a matched pair."""
    adj = [[] for _ in state]
    masks = [0] * len(state)
    for event in flips(state):
        u, v = event['consumed_vertices']
        for i, j in ((u, v), (v, u)):
            adj[i].append(j)  # Parallel atoms give distinct raw histories.
            masks[i] |= 1 << j

    @lru_cache(None)
    def count(rows):
        if not rows:
            return (1,)
        component = 0
        frontier = rows & -rows
        choice = None
        while frontier:
            bit = frontier & -frontier
            v = bit.bit_length() - 1
            component |= bit
            neighbors = masks[v] & rows
            frontier = (frontier | neighbors) & ~component
            if choice is None or neighbors.bit_count() < choice[0]:
                choice = neighbors.bit_count(), v
        # Independent components contribute products even when one is a loop remnant.
        if component != rows:
            return multiply(count(component), count(rows ^ component))
        _, v = choice
        rest = rows ^ (1 << v)
        values = list(count(rest))
        for u in adj[v]:
            if rest & (1 << u):
                for k, x in enumerate(count(rest ^ (1 << u)), 1):
                    if k == len(values):
                        values.append(0)
                    values[k] += x
        return tuple(values)

    values = count((1 << len(state)) - 1)
    count.cache_clear()
    return values


def distance(state, rules, u, v):
    """Read the first nonzero term, with no distance cutoff supplied."""
    left, right = [set(range(3*i, 3*i + 3)) for i in (u, v)]
    a, b, c, d = [polynomial(prepare(state, rules, x, (u, v)))
                  for x in (set(), right, left, left | right)]
    plus, minus = multiply(a, d), multiply(b, c)
    for k in range(max(len(plus), len(minus))):
        diff = (plus[k] if k < len(plus) else 0) - (minus[k] if k < len(minus) else 0)
        if diff:
            assert k % 2 == 1 and diff > 0
            return ((k-1)//2, diff)
    return None, 0


def path_counts(partner, start):
    """An independent comparison using the reconstructed port pairing."""
    depths = {start: 0}
    paths = Counter({start: 1})
    queue = deque([start])
    while queue:
        u = queue.popleft()
        for i in range(3*u, 3*u+3):
            v = partner[i]//3
            if v not in depths:
                depths[v] = depths[u] + 1
                queue.append(v)
            if depths[v] == depths[u] + 1:
                paths[v] += paths[u]
    return {v: (depths[v], paths[v]) for v in depths}


def run():
    from rewrite_contact_distance import prepare as grow_path
    from rewrite_vortex_contact import growth

    bank = json.loads(Path('data/rewrite-growth-classification.json').read_text())
    rules = [entry['rhs'] for entry in bank['connected_rules']]
    collective = json.loads(Path('data/rewrite-port-collective.json').read_text())
    seed = ((0, 1, 2), (1, 2, 0))
    states = {
        'seed': seed,
        'K33': tuple(map(tuple, collective['K33_certificate']['state'])),
        'grown': growth(12, 274, rules),
        'disconnected': seed + ((3, 4, 5), (4, 5, 3)),
    }
    results = {}
    for name, state in states.items():
        n = len(state)

        @lru_cache(None)
        def read(switches):
            return triples(prepare(state, rules, switches, range(n)))

        partner = reconstruct(n, read)
        original = [x for row in state for x in row]
        assert all(original[i] == original[j] for i, j in enumerate(partner))
        pairs = Counter()
        for u in range(n):
            reference = path_counts(partner, u)
            for v in range(u+1, n):
                result = distance(state, rules, u, v)
                assert result == reference.get(v, (None, 0))
                pairs[result] += 1
        results[name] = {
            'paired_ports': partner,
            'triple_readings': read.cache_info().misses,
            'responses': [{'distance': d, 'shortest_paths': p, 'site_pairs': k}
                          for (d, p), k in pairs.items()],
        }
        if name == 'seed':
            # Keep one full inversion small enough to follow by hand.
            results[name]['triple_counts'] = [
                {'switches': list(group), 'count': read(frozenset(group))}
                for k in range(3) for group in combinations(range(6), k)]
    results['paths'] = []
    for d in (1, 4, 9, 17):
        readings = []
        for mark in (0, 1):
            state, receiver = grow_path(rules, d, 3, mark)
            readings.append(distance(state, rules, len(state)-2, receiver))
        assert readings == [(d, 1), (d, 1)]
        results['paths'].append({'distance': d, 'first_power': 2*d+1, 'coefficient': 1})
    return results


if __name__ == '__main__':
    record = run()
    Path('data/rewrite-matching-distance.json').write_text(json.dumps(record, indent=2) + '\n')
    print(json.dumps(record))
