"""Can two local records reveal adjacency in unconditioned evolution?

Give each current row a unit clock for growth 101 and each current atom
a unit proposal clock for a completed flip. Blocked proposals do nothing.
Each original row reports a single bit by the end of the observation:

    Was my first event growth, followed by a flip as the first event
    touching any of my three outputs?

The bit is stored once these two events have happened. There is no record
of the flip partner, time, shared event ID or of intervening distant events.
We compare joint reports across independent histories from the same state.
There are no interventions at the selected sites. This observation still
assumes addressable initial occurrences and local event provenance.

After three uniform proposals with growth 101
---------------------------------------------
For distinct i,j both bits can be set only by their two growths in either
order followed by one shared flip. No fresh atom joins the patches. Rule
101 sends the three original ports to distinct rows in slots (0,1,1), so
every original atom shared by i and j now gives exactly one possible flip.
In particular this includes initially blocked child pairs. If there are n
initial rows, h = 5n/2 proposals, and m_ij shared atoms, then

    P(b_i=b_j=1) = 2 m_ij / [h (h+5) (h+10)].

The denominators are constant on just these contributing histories.
Retaining which output was touched instead of one bit gives the pairing
of individual ports across rows. Two leftover ports at a row form a loop.
Thus the coarse observation recovers the incidence multigraph and the
finer one recovers the entire ordered state up to atom names.

Allow all 49 boundary-transparent rules with equal probability
---------------------------------------------------------------
Keep exactly the same bit. The observer is not told the selected rules.
In the catalogue an old first child lands in slot 1 in 38 of 49 choices
and an old second child does so in 11 of 49. Thus each original shared
atom contributes the following probability of enabling the common flip:

    parent at either end                1
    equal child slots      (38**2 + 11**2)/49**2 = 1565/2401
    unequal child slots         2 * 38 * 11/49**2 = 836/2401.

Replace m_ij by the sum w_ij of these weights. Independence is needed
only between growths, not between ports on one row. The possible triples
of edge counts have distinct sums because the shared atoms must be a
partial bijection on three ports. In particular the apparent ambiguity
2401 = 1565 + 836 is impossible: matching both children to children
either respects both slots or exchanges both. The bit therefore reveals
the multiplicity and the number of initially blocked links. With all 152
connected rules the two child weights both become 1/2. A parent link and
two child links then have equal joint counts, although nonzero adjacency
is still detectable.

In continuous time, uniformly in graph size
-------------------------------------------
Let p_ij(t) be the joint probability, allowing arbitrarily many unrelated
events anywhere. Until a local record finishes, its tracked patch has
at most three growth clocks and six incident atom clocks. A first flip
common to both grown patches can only use an original link: without a
prior event touching either patch their shared atoms cannot change.
The rate for such a flip is exactly m_ij once both growths have happened.
Integrate the three ordered hazards over 0 < s1 < s2 < s3 < t. Avoiding
all other local proposals costs at most a factor exp(-18t) in the lower
bound, even conditional on outside activity. Dropping this restriction
gives the upper bound on the common-flip contribution.

Two distinct first flips require four events, in at most six orders,
with respective growth rates 1 and flip rates at most 6 per patch.
Integrating these hazards adds at most 6 * 6**2 * t**4 / 24. Consequently

    exp(-18t) m_ij <= 3 p_ij(t) / t**3 <= m_ij + 27t.

Since m_ij <= 3, rounding the middle expression gives the exact adjacency
for 0 < t <= 1/128. The window is independent of the number of sites.
This assumes exact probabilities. For independent repetitions, estimating
p to absolute error t**3/48 suffices in that window. Since p <= 2t**3,
Bernstein's inequality and a union bound give O(t**-3 log(n/delta))
histories for the whole graph at failure probability delta. This is a
sufficient bound, not a claim of efficient sampling at very small t.

For random growth the bounds hold with w_ij in place of m_ij. Fix the
two independent rule draws in advance and then average the inequalities.
At t <= 1/128 the threshold 1/4 separates absence from presence for
both banks, since 27/128 < 1/4 < exp(-18/128) * 836/2401. For the 49
rules the minimum weight spacing is 107/2401. At t <= 1/4096 the error
is at most 54/4096, less than half that gap. Thus even the finer edge
counts are determined by the exact joint probability at a finite time.

uv run --with numpy --with scipy --with sympy --with networkx python tools/rewrite_local_histories.py
"""
import json
from collections import Counter
from itertools import combinations, permutations, product
from pathlib import Path

from rewrite_completed_transport import flips
from rewrite_growth_classification import substitute


def reports(state, rule):
    """Sum unconditioned contributions. Words of all other shapes contribute zero."""
    n = len(state)
    pairs, outputs = Counter(), Counter()
    for u, v in permutations(range(n), 2):
        grown = substitute(state, u, rule)
        grown = substitute(grown, v - int(v > u), rule)
        # The last six rows are the outputs of the two growths, in order.
        # Ignore the selected atom and inspect only local consumption.
        for event in flips(grown):
            a, b = event['consumed_vertices']
            if n-2 <= a < n+1 <= b:
                pairs[tuple(sorted((u, v)))] += 1
                i, j = 3*u + a-(n-2), 3*v + b-(n+1)
                outputs[tuple(sorted((i, j)))] += 1
    return pairs, outputs


def recover(n, pairs, outputs):
    """Invert the two observations separately. Only reports and n are used."""
    multiplicity = Counter()
    degree = Counter()
    for (i, j), words in pairs.items():
        assert words % 2 == 0
        multiplicity[i, j] = words // 2
        degree[i] += words // 2
        degree[j] += words // 2
    for i in range(n):
        assert degree[i] in (1, 3)
        if degree[i] == 1:
            multiplicity[i, i] = 1
    partner = {}
    for (i, j), words in outputs.items():
        assert words == 2 and i not in partner and j not in partner
        partner[i], partner[j] = j, i
    for i in range(n):
        unused = [p for p in range(3*i, 3*i+3) if p not in partner]
        if unused:
            p, q = unused
            partner[p], partner[q] = q, p
    return multiplicity, [partner[i] for i in range(3*n)]


def growth_weights(rules):
    """Obtain all feasible sums without assuming independence of parallel links."""
    slots = [tuple(next(row.index(x) for row in rule if x in row) for x in range(3))
             for rule in rules]
    weights = [[sum(a[i] == b[j] or min(a[i], b[j]) == 0 for a, b in product(slots, repeat=2))
                for j in range(3)] for i in range(3)]
    bank = {}
    for k in range(4):
        for left in combinations(range(3), k):
            for right in permutations(range(3), k):
                counts = [0, 0, 0]
                score = 0
                for i, j in zip(left, right):
                    counts[0 if min(i, j) == 0 else 1 if i == j else 2] += 1
                    score += weights[i][j]
                bank.setdefault(score, set()).add(tuple(counts))
    return weights, bank


def random_growth(rules):
    weights, bank = growth_weights(rules)
    assert len(bank) == 13 and all(len(x) == 1 for x in bank.values())
    scores = sorted(bank)
    assert min(b-a for a, b in zip(scores, scores[1:])) == 107
    # Count actual shared flips for all nine single-link configurations.
    # Close the other ports through two extra rows so no second atom joins
    # the selected pair. An observer never reads which slot was selected.
    for i, j in product(range(3), repeat=2):
        a, b = [1, 2], [3, 4]
        a.insert(i, 0)
        b.insert(j, 0)
        state = (tuple(a), tuple(b), (1, 3, 5), (2, 4, 5))
        count = 0
        for first in rules:
            one = substitute(state, 0, first)
            for second in rules:
                two = substitute(one, 0, second)
                count += sum(2 <= x < 5 <= y for x, y in
                             (event['consumed_vertices'] for event in flips(two)))
        assert count == weights[i][j]
    return [{'weight_numerator': score, 'parent_equal_unequal': list(next(iter(bank[score])))}
            for score in scores]


def run():
    from rewrite_vortex_contact import growth

    bank = json.loads(Path('data/rewrite-growth-classification.json').read_text())
    rules = [entry['rhs'] for entry in bank['connected_rules']]
    records = []
    for n in (2, 4, 8, 16, 32):
        state = growth(n, 274, rules)
        pairs, outputs = reports(state, rules[101])
        adjacency, partner = recover(n, pairs, outputs)
        raw = [x for row in state for x in row]
        assert all(raw[i] == raw[j] for i, j in enumerate(partner))
        assert adjacency == Counter((i//3, j//3) for i, j in enumerate(partner) if i < j)
        available = Counter(e['consumed_vertices'] for e in flips(state))
        h = 5*n//2
        records.append({
            'rows': n, 'denominator': h*(h+5)*(h+10),
            'joint_word_counts': [[i, j, pairs[i, j]] for i, j in combinations(range(n), 2)
                                  if pairs[i, j]],
            'initially_blocked_between_distinct_rows': sum(
                m - available[i, j] for (i, j), m in adjacency.items() if i != j),
            'loops': sum(adjacency[i, i] for i in range(n)),
        })
    transparent = [entry['rhs'] for entry in bank['connected_rules'] if entry['boundary_transparent']]
    assert len(transparent) == 49
    _, all_rules = growth_weights(rules)
    assert (1, 0, 0) in all_rules[len(rules)**2] and (0, 2, 0) in all_rules[len(rules)**2]
    return {'growth_101': records, 'uniform_49_denominator': len(transparent)**2,
            'uniform_49': random_growth(transparent)}


if __name__ == '__main__':
    data = run()
    Path('data/rewrite-local-histories.json').write_text(json.dumps(data, indent=2) + '\n')
    print(json.dumps(data))
