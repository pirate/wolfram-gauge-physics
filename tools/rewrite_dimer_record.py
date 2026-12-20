"""Can the loop parity of rewrite_dimer_holonomy become a local record?

All examples start at ((0,1,2),(1,2,0)). For a dimer with one child link
back to itself, the loop bit is visible in the two rows: can they flip on
their shared child? In the zero case the ends occupy unlike child slots
(possibly the same row). In the one case they occupy like slots. The
parent flip replaces both rows and flips both slots, preserving the bit.
The extra child flip available in the one case also replaces both rows
and the child atom, preserving the bit. Hence ANY sequence of internal
events preserves it. The next possible internal events actually depend
on it. No name, side label, transcript, potential or new rule is used.
Growth or contact with the outside can change the record.

Spontaneous production and erasure
----------------------------------
Inside ANY one row grow by rule 10 and grow its first output by rule 0.
Write the three old atoms as 0,1,2 and fresh ones in order starting at
3. The resulting dimer 4 has a blocked loop 5. Flip on 4,3,5,7,8 in
that order. The same dimer, now 9, has an enabled loop 10. It surrounds
one unpaired row. Every step is internal to the patch and reversible
after growth: the newly produced diagonal gives the inverse. The first
three ports may even coincide in pairs. Subdividing the loop with rule
82 repeatedly inserts a dimer that the loop turns through. Hence the
parity law holds on separating examples of unbounded perimeter. Growing
the enclosed rows can also change the volume without changing the bit.

This is more than existence of a prescribed word. Under unit growth
with the 49 rules and atom rate r>0, the completed write in a time t
has probability at least

    p = exp(-(5+9r)t) * r**5 * t**7 / (49**2 * 7!).

Require just the indicated events in the patch and no proposal on its
three original atoms throughout. At most 5 growth and 9 atom clocks are
involved. Integrate over the ordered times. A greedy independent set of
at least n/4 rows has disjoint initial atoms. Give each private patch its
own independent clocks for its fresh rows and atoms. On the specified
events there is no outside contact, so these sufficient events can be
tested independently, even as everything else evolves. The number of
written dimers at time t thus dominates Binomial(ceil(n/4),p). The count
of rows then has mean n exp(2t) and variance O_t(n) by independent
linear birth growth. Consequently a positive fraction carry a record
with high probability as n grows at fixed t,r. This is a small lower
bound, not a typical frequency estimate. After a write, the chance of
no external contact or local growth for another s is >= exp(-(2+2r)s).
Internal activity requires no protection during that time.

Transmission without an external archive
----------------------------------------
Grow twice by rule 149. Keep the dimer 8 as receiver. Stretch each of
its four legs by d dimers. The two histories now differ by seven flips
on the far side only. In one the two returning arms meet the same row
at dimer 5. In the other they occupy opposite darts of its successor.
The receiver and all four intervening strings coincide. The initial
loop has 2d+2 links. Its bit is respectively zero or one.

At the receiver, each incoming arm traverses a row with two children
on the path. A flip at the near end of that row imports its other child
into the SAME receiver slot, shortening the loop by one. The bit is
unchanged: a flippable edge was removed and the imported end switched
slots. Repeat on both arms in any interleaving. Now perform the SAME
contact, two parent flips and renewed contact in both histories. The
receiver alone contains a self-link with precisely the original loop
bit. It admits a further child flip only in the second history. The
observer does not need to identify any other site to read the result.
Here the odd example is nonseparating. Locally its bit is the same as
the bit from a separating loop enclosing one unpaired row.

These transmission words give positive probability at every finite
distance, not reliable long-range communication. One can also compare
the unconditioned local laws. Look only for d+1 child flips in succession
touching the receiver by time t, before any other local event. At order
t**(d+1) every event must be such a flip. To encounter a difference all
d intervening rows on ONE arm must be passed, so the first d flips have
to follow that arm without backtracking. The four terminal proposals are
eligible on {6,7} or {6} respectively. No other arm or word contributes
a difference. Thus the probability in the first history minus the second
is (rt)**(d+1)/(d+1)! + O(t**(d+2)) for fixed d. The leading difference
requires no control of either growth or flip schedules.

uv run --with numpy --with scipy --with sympy --with networkx python tools/rewrite_dimer_record.py
"""
import json
from collections import Counter
from functools import lru_cache
from pathlib import Path

from rewrite_completed_transport import flips
from rewrite_dimer_holonomy import dimer_links, inside_counts
from rewrite_growth_classification import substitute


SEED = ((0, 1, 2), (1, 2, 0))


def move(state, atom):
    event, = flips(state, atom=atom)
    return event['target'], event['fresh_atom']


def read(state, parent):
    """Only the two current rows participate in the reading."""
    local = tuple(row for row in state if row[0] == parent)
    assert len(local) == 2
    (edge, (_, _, bit)), = dimer_links(local).items()
    assert bit == int(any(flips(state, atom=edge)))
    return edge, bit


def write(rules):
    state = substitute(substitute(SEED, 0, rules[10]), 1, rules[0])
    initial = state
    assert read(state, 4) == (5, 0)
    inverse = []
    for atom in (4, 3, 5, 7, 8):
        state, fresh = move(state, atom)
        inverse.append(fresh)
    assert read(state, 9) == (10, 1)
    written = state
    for atom in reversed(inverse):
        state, parent = move(state, atom)
    assert read(state, parent)[1] == 0
    return initial, written, state


def surround(state, parent, length, rules):
    edge, bit = read(state, parent)
    loop = [edge]
    for _ in range(length-1):
        # A new row carries the old slot-1 end. The inserted link goes
        # from the old slot 1 to a new slot 2, contributing zero.
        i = next(i for i, row in enumerate(state) if row[0] == parent and row[1] == loop[-1])
        state = substitute(state, i, rules[82])
        loop.append(state[-3][1])
    sides = inside_counts(state, loop)
    a = dimer_links(state)
    active = sum(a[e][2] for e in loop)
    assert sides is not None and {n % 2 for n in sides} == {active % 2} == {bit}
    return {'length': length, 'unpaired_by_side': sides, 'enabled_on_loop': active}


def prepare(rules, d, change):
    state = substitute(substitute(SEED, 0, rules[149]), 2, rules[149])
    arms = {}
    for end, slot in ((6, 1), (2, 2), (4, 1), (7, 2)):
        leg = end
        chain = []
        for _ in range(d):
            i, = [i for i, row in enumerate(state) if row[0] == 8 and row[slot] == leg]
            state = substitute(state, i, rules[89 if slot == 1 else 10])
            leg = state[-3][slot]
            chain.append(leg)
        arms[end] = chain[::-1]
    source = 5
    if change:
        # Values >=9 refer to the local creation order in this word.
        # They stay independent of the number of inserted relationships.
        names = list(range(9))
        for local in (5, 1, 9, 3, 0, 11, 12):
            state, fresh = move(state, names[local])
            names.append(fresh)
        source = names[14]
    return state, arms, source


def receive(state, arms, source):
    for atom in arms[6] + arms[7]:
        state, _ = move(state, atom)
    state, diagonal = move(state, 6)
    state, _ = move(state, source)
    state, parent = move(state, 8)
    state, _ = move(state, diagonal)
    return state, parent


@lru_cache(None)
def local_words(state, depth):
    """Count minimum-length words of successful child flips at the receiver."""
    if not depth:
        return 1
    return sum(local_words(e['target'], depth-1) for e in flips(state)
               if e['kind'] == 'child_child'
               and any(state[v][0] == 8 for v in e['consumed_vertices']))


def run():
    import numpy as np
    from rewrite_cycle_persistence import grow

    bank = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    rules = [e['rhs'] for e in bank]
    initial, written, erased = write(rules)
    loops = [surround(state, p, length, rules) for length in (1, 4, 23)
             for state, p in ((initial, 4), (written, 9))]
    transmission = []
    for d in (0, 1, 2, 3, 4, 12, 31):
        results = []
        for change in (False, True):
            state, arms, source = prepare(rules, d, change)
            loop = arms[6] + [6] + arms[7] + [7]
            links = dimer_links(state)
            parity = sum(links[e][2] for e in loop) % 2
            target, parent = receive(state, arms, source)
            edge, bit = read(target, parent)
            assert bit == parity == int(change)
            record = {'initial_parity': parity, 'receiver_bit': bit,
                      'receiver_rows': [v for v in target if v[0] == parent]}
            if d <= 4:
                record['local_words'] = local_words(state, d+1)
                local_words.cache_clear()
            results.append(record)
        if d <= 4:
            assert results[0]['local_words'] - results[1]['local_words'] == 1
        transmission.append({'arm_insertions': d, 'loop_length': len(loop), 'outcomes': results})

    # Unselected histories under the full equal-rate rule bank, sampled
    # at the same size. Count every self-link, including inactive ones.
    transparent = [e['rhs'] for e in bank if e['boundary_transparent']]
    spontaneous = []
    for seed in range(6):
        state, _, _ = grow(transparent, 1024, np.random.default_rng(seed))
        bits = Counter(a for u, v, a in dimer_links(state).values() if u == v)
        spontaneous.append({'seed': seed, 'blocked': bits[0], 'enabled': bits[1]})
    return {'before': initial, 'written': written, 'erased': erased,
            'separating_loops': loops, 'transmission': transmission,
            'equal_rates_1024_rows': spontaneous}


if __name__ == '__main__':
    result = run()
    Path('data/rewrite-dimer-record.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result))
