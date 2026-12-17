"""How soon can one growth choice change a distant contact law?

Use the paired, ordered relationships of rewrite_completed_transport.
Compare two equal-size substitutions at one occurrence u of a fixed state.
Retain the three old atoms. Growth then stops, and every atom has a unit
proposal clock. A blocked proposal keeps the state. The receiver records
only the first consumption of its original relationship v.

Locality for arbitrary paired states
------------------------------------
Couple the two evolutions by indexing the proposal clocks by initial atoms.
When an atom is replaced, give its clock to the fresh diagonal. Memoryless
clocks and equivariance under fresh names give precisely the original law.
Couple new atoms inside u in any fixed order. Regard the rows produced at
u as a single initial site for this comparison.

Draw just the ORIGINAL edges whose clocks have rung. Each current row
belongs to one component of this graph. An unproposed edge still has its
two darts in the components of their original sites: a flip moves a dart
only within the union of the two components it joins. A reused clock acts
within one component. Induction therefore couples every component away
from u identically up to fresh names. This includes all local event records
there, even though individual raw rows can have been replaced many times.
Reading global name counters, tracing whole faces or conditioning on
global outcomes would not be a local observation.

Thus TV of the two receiver laws by time t is bounded by the probability
that u and v connect under independent bond percolation on the original
incidence multigraph of relationships, with p = 1-exp(-t). After k uniform
proposals it is zero for k < graph distance d. This accounts for changes
to the graph during evolution. The clocks specify a probe, not physical time.

The continuous-time bound also holds with ongoing independent unit-rate
growth on every row, as in rewrite_local_histories. Couple all growths on
unchanged components with the same rule draws. A single-row growth keeps
the old darts within that component. Give its new internal atoms fresh
clocks. They cannot join components until their respective components
have already merged via an old edge. The number of rows increases by two
at total rate equal to the number of rows, so it stays finite at finite
times. The same induction now applies. The percolation parameter still
uses only the original atom clocks, regardless of the amount of growth.

A sharp family of local readings
--------------------------------
From ((0,1,2),(1,2,0)) grow occurrence 0 by catalogue rule 1:
  (x,a,b) -> (x,a,h), (h,b,j), (k,j,k).
Keep the last row as receiver. Repeatedly grow the middle row, then the
first row of the latest output, with the same rule. Each step inserts
one through row (incoming parent, outgoing first child) and a side loop
between the next source and the receiver. After d growths, substitute
rule 0 or 3 at the source. Their only changed exterior slot is the child
facing the receiver, 1 versus 2. There are d bridges to cross and m=3d+6
atoms. Any shorter word has identical local consequences.

At length d all bridges must be proposed once. The receiver edge must be
last to distinguish the choices: if earlier, its component is still
identical, and the receiver gets no second opportunity. Consider the
remaining path as a word of through rows. An interior bridge at slots
(1,0) contracts two consecutive through rows to a single through row.
Indeed (x,h,c),(h,a,b) -> (x,a,f),(f,b,c). At the source end the same
move transmits slot 1. For slot 2 the output of (x,c,h),(h,a,b) is
(x,f,b),(f,c,a), transmitting slot 2. The discarded side rows are never
needed. Thus EVERY permutation of the other d-1 bridges transmits the
distinction. The last child-child proposal succeeds only for slot 1.
For survival S after exactly d proposals,

    S_3(d) - S_0(d) = (d-1)! / m**d.

The first differing coefficient of the continuous-time survival is
t**d/d, since the proposal count is Poisson(mt). More precisely, writing
Delta = S_3(t)-S_0(t), the same coupling yields, for t >= 0,

    |Delta - exp(-mt) t**d/d| <= (1-exp(-t))**d - exp(-mt) t**d.

The remainder consists of all words longer than d touching every bridge.
In particular Delta >= t**d/(2d) for 0 < t <= 1/(2m(d+1)), using exp(-x)
>= 1-x. The leading term rules out any uniform bound C (c t)**d / d!
with fixed C,c at small times in this initial metric. Shortening the path
before the source acts matters. This does not imply fast typical travel.

Replacing only the first growth by rule 0 rotates the receiver's parent
mark onto the bridge with the same incidence graph. Its other two darts
make a self-loop. While it survives, the bridge always has a partner on
a distinct row and a parent matches every slot. Survival is exactly
(1-1/m)**k or exp(-t) in both preparations, at every distance.

uv run --with numpy --with scipy --with sympy --with networkx python tools/rewrite_contact_distance.py
"""
import json
from functools import lru_cache
from math import factorial
from pathlib import Path

from rewrite_completed_transport import flips
from rewrite_growth_classification import substitute


def prepare(rules, distance, source_rule, receiver_rule):
    seed = ((0, 1, 2), (1, 2, 0))
    state = substitute(seed, 0, rules[receiver_rule])
    observer = len(state) - 1
    site = len(state) - 2
    for _ in range(1, distance):
        state = substitute(state, site, rules[1])
        observer -= int(site < observer)
        site = len(state) - 3
    return substitute(state, site, rules[source_rule]), observer - int(site < observer)


def survival_counts(initial, observer, depth):
    """Count raw proposal words. The observer is an occurrence, independent of atom names."""
    atoms = len(initial) * 3 // 2

    @lru_cache(None)
    def visit(state, marked, remaining):
        if not remaining:
            return (1,)
        totals = [0] * remaining
        blocked = atoms
        for event in flips(state):
            blocked -= 1
            consumed = event['consumed_vertices']
            if marked in consumed:
                continue
            new_mark = marked - sum(v < marked for v in consumed)
            for k, value in enumerate(visit(event['target'], new_mark, remaining - 1)):
                totals[k] += value
        # Blocked clocks still spend a proposal. Dropping them would make
        # the time normalization depend on events far from the receiver.
        if blocked:
            for k, value in enumerate(visit(state, marked, remaining - 1)):
                totals[k] += blocked * value
        return (1, *totals)

    result = visit(initial, observer, depth)
    visit.cache_clear()
    return result


def run():
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())
    rules = [entry['rhs'] for entry in catalogue['connected_rules']]
    records = []
    for distance in range(1, 6):
        atoms = 3 * distance + 6
        counts = {}
        for receiver in (1, 0):
            for source in (0, 3):
                state, observer = prepare(rules, distance, source, receiver)
                assert state[observer] == ((5, 4, 5) if receiver else (4, 5, 5))
                assert len(state) * 3 == 2 * atoms
                counts[receiver, source] = survival_counts(state, observer, distance)
        baseline = tuple((atoms - 1)**k for k in range(distance + 1))
        assert counts[0, 0] == counts[0, 3] == baseline
        difference = [b - a for a, b in zip(counts[1, 0], counts[1, 3])]
        assert difference == [0] * distance + [factorial(distance - 1)]
        records.append({
            'distance': distance, 'atoms': atoms,
            'surviving_proposal_words_from_depth_zero': {
                'child_receiver_source_0': counts[1, 0],
                'child_receiver_source_3': counts[1, 3],
                'parent_receiver_either_source': baseline,
            },
        })
    return records


if __name__ == '__main__':
    result = run()
    Path('data/rewrite-contact-distance.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
