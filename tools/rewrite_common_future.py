"""How many contemporaries can ever enter the same causal past?

Start at ANY finite paired state. Every row grows at rate one with a
uniform choice of the 49 boundary-transparent rules. Every atom proposes
a completed flip at rate r. An event depends on the rows it consumes,
and all its outputs inherit these dependencies. Write u ~ v if some
future row has BOTH u and v in its causal past. This is a random symmetric
relation, generally not transitive. An event need not retain any useful
information about an ancestor. Counting every dependency gives an upper
bound even for a perfect recorder with unlimited storage in one row.

For 0 <= r < 29/98 there are C finite and b < 1, independent of the seed,
its size, the observation time and the duration of the future, such that

  sum_{v : dist(u,v) >= d} Pr(u ~ v) <= C b**(d-1)           (d >= 1).

Distances count shared-atom steps in the graph at the initial cut. The
sum over destinations is essential. For n rows, if M is the most initial
rows in the past of ANY one future row, E[M(M-1)] <= C n. Indeed all
ordered pairs in such a past must have a common future. Thus the chance
that any one event can ever receive inputs from a fixed positive fraction
of a late cut is O(1/n). On cuts first reaching dyadic sizes, almost surely
M <= n**(1/2+epsilon) eventually for every epsilon > 0 (sum the bounds).
The same argument covers each connected component separately. This is
about causal access to inputs, not inference from correlations established
before the cut. It does not bound an observer allowed to pool disjoint
transcripts externally.

Proof
-----
For a given pair paint their descendants red and blue respectively.
This only traces dependencies. The rules never see colors. Stop as soon
as the colored sets are close, before any mixed event is needed. Until
then, sum x**k over vertex-simple paths from red to blue with k uncolored
internal rows. Count parallel links separately. For 0 < x < 1/2 we get
the following generator upper bound per pre-existing path:

        x**k [ -k delta + (k+1) r (1/x - 1) ],
        delta = 1 - (18 + 22*x + 22*x**2)/49.

* Growth of a colored row preserves every outgoing boundary dart, hence
  its paths. At an uncolored row the two used ports have between them
  a sum of x**(new length minus one), where length counts rows inside
  the replacement. There cannot be two separate visits through three
  ports. The catalogue sums are 18+22*x+22*x**2 for either parent-child
  turn and 9+28*x+28*x**2 for a child-child turn. Thus the expected
  loss is at least delta per internal row, including all new detours.

* A flip internal to one color changes no paths. When red absorbs an
  uncolored row, each newly exposed path is obtained by removing the
  first edge of an old path starting on that flip. Other paths can be
  lost. This costs at most 1/x - 1 per first edge, likewise at blue.

* For a flip on two uncolored rows, group paths by the exterior up to
  first entry and after final exit. Within each such group keep only
  the DIRECT pre-flip route as credit. It weighs x or x**2 locally
  according as those two boundary darts lie on one or two rows. It is
  simple because the retained exterior pieces are disjoint. When both
  darts end on one new row, its only possible local weight is x. On two
  new rows, the direct route weighs x**2, and paths that leave between
  visits weigh in total at most another x**2. Indeed the spare dart at
  each row is forced. Starting at one, an outside excursion to the other
  via l uncolored rows has weight x**l <= 2**(-l). The latter is its
  probability under a uniform nonbacktracking walk stopped on reentry.
  The events are disjoint, also for l=0 (an extra edge within the pair).
  Hence if the old direct route used one row there is no gain, since
  2*x**2 <= x. If it used the old diagonal the factor is at most 1/x.
  Only the k-1 INTERNAL path edges can be charged. This accounts for
  changes of incidence far ahead of either advancing causal past.

Choose x so a = r*(1/x-1) < delta. This is possible up to the stated
strict bound by taking x just below 1/2. Take K=max(1,ceil(a/(delta-a))).
The path sum has nonpositive drift until some path has k < K. At that
stopping time the sum is at least x**(K-1). Stop also at finite time
and finite population, then take increasing limits. The rate of row
growth is linear, so there is no finite-time explosion. The chance of
ever meeting is bounded by the initial sum times x**(1-K), including
when already close. Sum this inequality over destinations. There are
at most 3*2**k simple paths of k+1 edges leaving u, altogether. Hence

        b = 2*x,   C = 3*x**(1-K)/(1-2*x).

The rate bound is sufficient. No transition at 29/98 is claimed.
Exponential order can occur: use the paths in rewrite_contact_distance
with a parent receiver and source 0. Every ordering of the path edges
contracts the through rows and merges both ancestries. With m rows left
in this path the m-1 remaining path edges have total rate (m-1)r and
all proposals touching the path have rate at most m(1+3r). Events off
the path cannot change the designated ports. Multiplying gives
Pr(u ~ v) >= (r/(1+3r))**d/(d+1) at distance d on this family.

uv run --with numpy --with scipy --with sympy --with networkx python tools/rewrite_common_future.py
"""
import json
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import ceil
from pathlib import Path

from rewrite_completed_transport import flips
from rewrite_growth_classification import substitute


def paths(state, colors):
    """Return coefficients by number of internal rows, including multiplicities."""
    adj = [[] for _ in state]
    ends = {}
    for i, row in enumerate(state):
        for atom in row:
            if atom in ends:
                j = ends[atom]
                adj[i].append(j)
                adj[j].append(i)
            else:
                ends[atom] = i
    counts = Counter()

    def visit(v, seen):
        for w in adj[v]:
            if w in seen or colors[w] == 1:
                continue
            if colors[w] == 2:
                counts[len(seen)-1] += 1
            else:
                visit(w, seen | {w})

    for v, c in enumerate(colors):
        if c == 1:
            visit(v, {v})
    return counts


def turn_polynomials(rules):
    result = {}
    for i, j in combinations(range(3), 2):
        total = Counter()
        for rule in rules:
            # Two external terminals make even a single-row route visible.
            total.update(paths([(i,), (j,), *rule], (1, 2, 0, 0, 0)))
        result[f'{i}{j}'] = [total[k] for k in (1, 2, 3)]
    return result


def constants(r, x):
    delta = 1 - (18 + 22*x + 22*x*x)/49
    a = r*(1/x - 1)
    assert 0 < x < Fraction(1, 2) and a < delta
    k = max(1, ceil(a/(delta-a)))
    return delta, a, k, 2*x, 3*x**(1-k)/(1-2*x)


def drift(state, colors, rules, r, x):
    """Independently sum the actual infinitesimal changes, without contracting paths."""
    def value(counts):
        return sum(m*x**k for k, m in counts.items())

    initial = paths(state, colors)
    before = value(initial)
    assert not initial[0]
    change = 0
    for i, c in enumerate(colors):
        target_colors = colors[:i] + colors[i+1:] + (c,)*3
        for rule in rules:
            change += (value(paths(substitute(state, i, rule), target_colors)) - before)/len(rules)
    for event in flips(state):
        i, j = event['consumed_vertices']
        target_colors = tuple(c for v, c in enumerate(colors) if v not in (i, j))
        target_colors += (colors[i] | colors[j],)*2
        change += r*(value(paths(event['target'], target_colors)) - before)
    delta, a, _, _, _ = constants(r, x)
    limit = sum(m*x**k*((k+1)*a - k*delta) for k, m in initial.items())
    assert change <= limit
    return {'path_counts': dict(sorted(initial.items())), 'change_rate': str(change),
            'upper_bound': str(limit)}


def run():
    from rewrite_contact_distance import prepare

    bank = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    rules = [e['rhs'] for e in bank if e['boundary_transparent']]
    turns = turn_polynomials(rules)
    assert turns == {'01': [18, 22, 22], '02': [18, 22, 22], '12': [9, 28, 28]}
    r, x = Fraction(1, 10), Fraction(1, 3)
    _, _, k, b, c = constants(r, x)
    seed = json.loads(Path('data/rewrite-port-collective.json').read_text())['K33_certificate']['state']
    rows = tuple(map(tuple, seed))
    examples = {'K33': drift(rows, (1, 2, 0, 0, 0, 0), rules, r, x)}
    for d in (2, 4, 6):
        state, receiver = prepare([e['rhs'] for e in bank], d, 0, 0)
        colors = tuple(1 if i == receiver else 2 if i == len(state)-2 else 0
                       for i in range(len(state)))
        examples[f'path_{d}'] = drift(state, colors, rules, r, x)
    return {'growth_turn_coefficients': turns, 'sufficient_rate_supremum': str(Fraction(29, 98)),
            'example': {'flip_rate': str(r), 'x': str(x), 'K': k, 'b': str(b), 'C': str(c),
                        'initial_drifts': examples}}


if __name__ == '__main__':
    result = run()
    Path('data/rewrite-common-future.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result))
