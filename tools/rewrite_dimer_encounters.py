"""What do two persistent pairs register in an unselected history?

One history per (seed, rate, initial graph). Start from ((0,1,2),(1,2,0))
except in the matched planar comparison in part 5. Every row
has a unit growth clock with uniform choice of the 49 transparent rules.
Every atom has a flip clock of rate r, including blocked proposals.
Nothing is attached to the initial state. The passive labels below
never enter a rule, a random choice or a reading.

1. What happens when two previously written bits meet?

Consider two dimers of rewrite_dimer_holonomy, each with a single
self-link, blocked (bit 0) or enabled (bit 1). A connected universe
larger than the four rows leaves exactly one shared link at contact:
a second would close off the pair. The contact must be a child flip.
It renews the common link, still enabled. Each participating row gives
its other child to the opposite dimer, switching that child's slot.
Thus a loop crossing the two rows becomes another link BETWEEN the
dimers, with its eligibility inverted. A loop on a single row stays
there, blocked. If s loops crossed rows and b of them were enabled,
there are now 1+s shared links and 1+s-b are enabled. In particular

  some but not all shared links enabled  <=>  first bit OR second bit.

The OR is visible on the new shared links alone. The frustration of
the whole patch already existed. Two zero inputs still permit a flip
at the instant of contact, but some resolution blocks all child flips.

A stronger invariant holds for ANY number of dimers. A blocking choice
assigns one resolution bit per dimer making every internal child link
inactive. A parent flip just complements one coordinate of this set.
At a child flip between two dimers every such candidate must give them
opposite bits, since the selected link was enabled and its replacement
also is. The two children that change dimers also change slots. These
changes cancel for that assignment, including on links to other sites.
The inverse proves equality of solution sets. A child flip inside one
dimer leaves an enabled self-link, impossible to block before and after.
Thus the existence of a blocking choice is conserved through all internal
flips. In the frustrated case, a child interaction remains available in
every resolution. Growth and outside contacts can end this protection.

2. What can be learned from outside a four-row patch?

In each r=1 run at N take EVERY adjacent pair of blank dimers sharing
one link. Blank means no self-link, distinct from a stored zero. Given
its two slot numbers their four rows are identical up to naming. The
hidden question is whether an outside row touches both dimers, giving
a second route of length two. Count a dimer as a site and leave every
outside row uncontracted. At 2N read whether a second direct link is
present. Count separated pairs as negative. Compare with the existence
of either individual memory, and separately remove all cases where a
two-step route still exists. At 4N censor any still-unobserved first
event touching either dimer after 2N. The population cuts, identity
tracking and probability estimates belong to the experimenter. The
physical record is just the connectivity and enabled events in four
rows. A single pair receives no simulation clock or trained decoder.

Exact instantaneous implication: two blank dimers with a single link
can gain a second link only by a flip on a row of one dimer and an
outside row carrying a link to the other. Growth never imports such an
end, and a flip confined to the patch cannot increase its internal edge
count. The outside two-step route therefore had to exist immediately
before acquisition. A route need not be imported. At a later snapshot
the double link may also have other origins, which the blind census
counts without conditioning on the earlier four rows.

There is an exact bit about the geometry BEFORE import. Write a,b for
the slots of the old link at dimers A,B. An outside row X connects slot
s of A back to slot t of B. The flip at A-X must leave a on A's other
row, or it would export the old link. For a child-child flip X supplies
its other child, for a neutral flip it supplies child s. Either way
the new A-B link occupies s,t. Thus the new loop parity is

    [a=b] XOR [s=t] = [a=s] XOR [b=t].

In the cyclic order 1,2,1,2 equal slots are opposite legs. The right
side says that the old route went straight through exactly one dimer.
Even knowing a,b,s and the kind of flip, the four original rows cannot
say which free leg t returns via X. The left side is readable inside
the four resulting rows. This statement concerns the route actually
imported, which can be one of several. It needs no embedding or clock.

When B already has a self-link, its two remaining legs are opposite
iff that bit is one. Hence a returning route on A writes the XOR of
B's old bit and the straight passage at A. The old self-link survives.
The matrices count every such return (loaded), those retaining an
earlier traceable reading (successive), and the subset of these with
a different neighbor (different). The algebra permits both old bits.
The input distribution matters for interpreting this as a comparison.

The separate prospective count starts at the SAME cut, allowing any
number of events that maintain blank adjacency. It ends at separation,
a self-link, acquisition of a double link or the final cutoff. After
acquisition, follow internal flips until any external event or growth.
Also follow the same connected pair for a return to blank adjacency
and first reacquisition without separation. The later bit can differ.
This is repeatable sensing. It does not establish improved accuracy
with experience or the accumulation of a map. Counts within one history
can share sites and are descriptive, not independent trials.

3. When can a joint record fit into one dimer?

A double link is a circle with four other legs. Their split between
the two sides, 0+4, 1+3 or 2+2, is intrinsic to the ribbon patch and
unchanged by internal disk flips: its two boundary components retain
the same exterior darts. Its parity is the binary loop obstruction.
If the loop becomes a self-link, at least three external legs are on
the same side (the other dimer hangs off one leg). A 2+2 loop can
therefore NEVER be localized by internal flips, even after a long wait.

For the other splits one can also compute exact chances before the
first exterior proposal. Count even blocked exterior proposals here,
whereas the trajectory census interrupts on actual exterior events.
There are four growth and four external atom clocks. Each dimer meets
the circle on the same row S, on different rows with different slots D,
or opposite slots in the cyclic order O (equal child slots). A parent
flip interchanges S and D and preserves O. For 0+4, SS and DD give two
blocked links, SD gives two active links, either of which localizes the
bit. For 1+3, SO has one localizing move, DO has one move to OD. These
are the complete possibilities by cyclic order. Dropping self-transitions
from the competing clocks gives the equations solved below. No chosen
rewrite sequence or artificial signal drives any history.

4. Do two earlier readings ever interact?

Follow ALL imports from blank pairs from birth to the end of the run,
independent of the cuts above. Count straight passages before the flip
and parity after it. Stop tracing a joint bit at the first growth or
outside interaction on either dimer. On localization follow just the
owner through every internal flip up to its next external event. Its
enabled self-flip can actually fire (sensed_read), and its next contact
can involve another recorded bit (sensed_combined). Two traceable
inputs (both_sensed) might come from one flip. Count those from two
different events (distinct) and, more strictly, two disjoint sets of
three sites (disjoint). Count a paired X as its whole dimer. This is
disjointness at acquisition, not independent causal pasts.

Each encounter episode ends on the first exterior event on either
participant. Within an episode count further shared flips (met) and
whether each dimer has undergone a two-row replacement of its own.
Each tally counts an episode once even if the event recurs. Counts
are censored by the population cutoff. Entries indexed by bit are in
order 0,1 and use the OR for encounters. A blocked input is common.
No result presupposes that both truth values arise equally often.

The rate comparison keeps the final population fixed across r=1,4,16,64.
Faster clocks also give more proposals before the cutoff. The two
longer r=64 histories follow up the rare encounters in that comparison.
No individual event sequence, location or outcome is selected.

5. Can four rows say something certain about the whole surface?

Suppose B has a self-link and two links to A. The old bit of B is
exactly the genus of this two-dimer patch, with its free legs left
open. Indeed the self-link and the two-edge circle freely generate
its cycle space. Their ends alternate at B iff its bit is one.
That is one mod-two intersection, so in that case the patch is a
punctured torus. Otherwise the intersection form vanishes and it
is a sphere with three holes. Equivalently, V-E = 2-3 = -1 and
there are one or three boundary cycles. Both counts use only the
current four rows. An isolated one cannot make this distinction.

The crossing persists in the capped ambient surface. In particular
no planar continuation can realize the four rows with a one. Internal
flips preserve the patch surface relative to its boundary, even when
the self-link disappears. The two rows at EACH parent may be replaced.
The bound g >= 1 remains locally readable in the boundary permutation.
It is a lower bound on the global genus, not a measurement of all of it.

Vertex-disjoint occurrences contribute mutually orthogonal pairs of
intersecting cycles. There can be at most g simultaneously. Two such
patterns sharing a dimer would exhaust their legs and form a closed
component (the dimer with a self-link already has all four legs used).
The seed's two unpaired rows persist, so connectedness excludes this.
The seed has one face, two vertices and three edges, hence genus one.
Every transparent growth adds two rows, three edges and a face. The
flips are disk replacements. Thus this local pattern can occur at
most once at a time in this entire family, no matter how large it grows.

This explains why looking only in a few large graphs can miss the
effect. Count the first such self-link with a return in each history
up to 256 rows, including all misses. Split the initial search from
the next 8192 seeds. A return via an outside row (cause 2) is a strict
acquisition: the old four rows had one self-link and one shared link,
so their own surface had genus zero. Causes 0 and 1 count growth and
other flips. After detection allow every internal rewrite until the
first exterior interaction or growth on either dimer. The first
appearance of this pattern need not be the first handle in the graph.

For the second r=64 batch, compare ((0,1,2),(1,0,2)), whose three
faces give genus zero. The two initial parent connections and all
proposal draws agree. An enabled self-link can occur on either surface.
Also take snapshots just before growth from 8,16,32,64,128 rows. The
population cuts are external, the predicate uses just the four rows.
The short runs with the same (seed, rate) as a long run are prefixes,
not independent histories.

uv run --with numpy python tools/rewrite_dimer_encounters.py
"""
import json
import os
import re
import subprocess
from fractions import Fraction
from math import log2
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np


CUT = 2**23


def localization():
    # 0+4: A = (2 + 2 B)/12, B = 2 A/10.  1+3: S = (1 + D)/10, D = S/9.
    active = Fraction(2, 12) / (1 - Fraction(2, 12) * Fraction(2, 10))
    same = Fraction(1, 10) / (1 - Fraction(1, 10) * Fraction(1, 9))
    return {'0+4': {'SD': str(active), 'SS_or_DD': str(active/5)},
            '1+3': {'SO': str(same), 'DO': str(same/9)}, '2+2': '0'}


def information(slots, hidden, reading):
    """Empirical conditional mutual information in bits within one history."""
    total = 0.
    for s in (2, 3, 4):
        idx = slots == s
        n = int(idx.sum())
        for a in (False, True):
            for b in (False, True):
                joint = int((idx & (hidden == a) & (reading == b)).sum())
                if joint:
                    left = int((idx & (hidden == a)).sum())
                    right = int((idx & (reading == b)).sum())
                    total += joint * log2(joint*n/(left*right))
    return total/len(slots)


def cohort(pairs):
    (initial, slot, distance, links, memories, parity, active, later_distance,
     next_event, bit, internal, local, renewed, used, stage, reset, second, side) = pairs.T
    # Only the data below this mask are used for the prospective geometry
    # measurement. No post-event variable determines membership.
    blank = initial == 0
    hidden, response = distance == 2, links >= 2

    def table(mask):
        return [[int(np.sum(mask & (hidden == h) & (response == y))) for y in (False, True)]
                for h in (False, True)]

    def by_origin(mask):
        return {'pairs': int(mask.sum()), 'with_detour': int((mask & hidden).sum())}

    result = {
        'initial_blank': by_origin(blank),
        'double_or_more': by_origin(blank & response),
        'individual_loop_present': by_origin(blank & (memories > 0)),
        'double_and_detour_gone': by_origin(blank & response & (later_distance != 2)),
        'separated': by_origin(blank & (links == 0)),
        'tables_rows_absent_present_columns_below_two_at_least_two': {
            'all': table(blank), 'no_current_detour': table(blank & (later_distance != 2)),
            **{f'slots_{s}': table(blank & (slot == s)) for s in (2, 3, 4)},
            'both_previously_written': table(initial >= 5),
        },
        'conditional_information_bits': {
            label: information(slot[blank], hidden[blank], reading[blank]) for label, reading in
            [('double_or_more', response), ('individual_loop_present', memories > 0)]},
    }
    joint = blank & (links == 2) & (memories == 0)
    assert np.all((active[joint] == 1) == parity[joint])
    result['next_event_by_number_enabled'] = {}
    for k in range(3):
        events = next_event[joint & (active == k)]
        result['next_event_by_number_enabled'][str(k)] = {
            'contact': int(sum(events == 1)), 'other': int(sum(events == 0)),
            'censored': int(sum(events < 0))}
    acquired = blank & (bit >= 0)
    assert np.all((side[acquired] % 2) == bit[acquired])
    result['acquired_before_exit'] = by_origin(acquired)
    result['localized'] = by_origin(acquired & (local > 0))
    result['by_exterior_split'] = {}
    for k in range(3):
        idx = acquired & (side == k)
        result['by_exterior_split'][f'{k}+{4-k}'] = {
            'count': int(idx.sum()), 'internal_event': int(sum(internal[idx] > 0)),
            'localized': int(local[idx].sum()), 'localized_then_replaced': int(renewed[idx].sum()),
            'localized_then_child_flip': int(used[idx].sum()),
            'interrupted': int(sum(stage[idx] == -2))}
    result['blank_again_before_separation'] = int(reset.sum())
    result['first_then_second_parity'] = [
        [int(sum((bit == i) & (second == j))) for j in range(2)] for i in range(2)]
    return result


def summarize(lines, seed, rate, end):
    totals, contact, records = {}, {}, []
    matrices = {key: [] for key in ('slots', 'loaded', 'successive', 'different')}
    origin = [[0, 0, 0] for _ in range(3)]
    for line in lines:
        name, *fields = line.split()
        row = list(map(int, fields))
        if name == 'contact':
            # Absence and the two physical realizations of a blocked loop
            # remain separate, so a missing loop is never called a zero bit.
            labels = ('empty', 'same_row', 'split_blocked', 'enabled')
            contact['+'.join(labels[i] for i in row[:2])] = row[-1]
        elif name == 'origin':
            for k, count in enumerate(row[-3:]):
                origin[row[0]][k] += count
        elif name == 'pair':
            if end == 4*CUT:
                records.append(row)
        elif name in matrices:
            matrices[name].append(row)
        else:
            totals[name] = row
    assert all(totals['writes'][k] == sum(totals[key][k] for key in
               ('sent', 'stored', 'lost', 'other')) for k in (0, 1))
    straight = totals.pop('straight')
    slots = matrices.pop('slots')
    # Within each class the old local input, including the leg selected
    # at A and the flip type, agrees. The returning leg at B is hidden.
    assert len(slots) == 16
    assert [sum(col) for col in zip(*slots)] == [straight[0]+straight[2], straight[1]]
    inputs = {'distinct': totals.pop('separate_inputs'), 'disjoint': totals.pop('inputs')}
    for label, (zero, one, two) in inputs.items():
        assert totals[label] == [zero, one+two]
    events = totals.pop('events')
    assert 2+2*events[0] == end
    result = {'seed': seed, 'rate': rate, 'end': end, 'growth_flip_blocked': events,
              'imports_by_straight_passages': straight,
              'slot_classes_with_both_parities': sum(min(col) > 0 for col in slots),
              'contacts_by_number_of_one_inputs': inputs,
              'old_bit_by_straight_passage': matrices,
              'counts_by_bit': totals}
    if records:
        result['all_contacts'] = contact
        result['blind_double_links_by_split'] = {
            f'{i}+{4-i}': dict(zip(('growth', 'outside_detour', 'other_flip'), row))
            for i, row in enumerate(origin)}
        result['prospective'] = cohort(np.array(records, dtype=np.int32))
    return result


def surface(lines):
    # Each line represents a full history. The cohort includes histories
    # with no hit, including ones with no interacting memories at all.
    rate, seed, size, cause, met, renewed, fired, planar, one, snapshots = np.loadtxt(lines, dtype=int).T
    results = []
    for genus in (1, 0):
        batches = [(r, s) for r in (1, 4, 16, 64) for s in (0, 8192)] if genus else [(64, 8192)]
        for r, start in batches:
            batch = (rate == r) & (seed >= start) & (seed < start+8192) & (planar == 1-genus)
            assert np.array_equal(seed[batch], np.arange(start, start+8192))
            hit = batch & (size > 0)
            imported = hit & (cause == 2)
            results.append({
                'rate': r, 'seed_genus': genus, 'first_seed': start, 'histories': int(batch.sum()),
                'ever_enabled_self_link': int(one[batch].sum()),
                'visible_before_growth_from': {str(n): int(np.count_nonzero(snapshots[batch] & n))
                                               for n in (8, 16, 32, 64, 128)},
                'absent': int((batch & ~hit).sum()), 'present': int(hit.sum()),
                'first_by_growth_other_flip_return': np.bincount(cause[hit], minlength=3).tolist(),
                'first_at_most_rows': {str(n): int((hit & (size <= n)).sum())
                                       for n in (8, 16, 32, 64, 128, 256)},
                'after_return': {
                    'further_contact': int(met[imported].sum()),
                    'both_replaced': int(renewed[imported].sum()),
                    'self_flip': int(fired[imported].sum()),
                    'all_three': int((met[imported] & renewed[imported] & fired[imported]).sum())}})
    return results


def study(history, short_histories):
    # Keep each history separate. Seeds 0 and 1 were exploratory runs.
    return {'initial_cut': CUT, 'reading_at': 2*CUT,
            'localization_before_exterior_proposal_at_unit_rate': localization(),
            'histories': [history(seed, 1, 4*CUT) for seed in range(2, 8)],
            'rate_comparison': [history(seed, r, 2**21)
                                for seed in range(8, 12) for r in (1, 4, 16, 64)],
            'longer_histories': [history(seed, 64, 2**23) for seed in (12, 13)],
            'first_self_link_with_handle_by_256_rows': surface(short_histories)}


def run():
    bank = json.loads(Path('data/rewrite-growth-classification.json').read_text())
    rules = [e['rhs'] for e in bank['connected_rules'] if e['boundary_transparent']]
    assert len(rules) == 49 and all(rule[0][0] == 0 for rule in rules)
    raw = ' '.join(str(a) for rule in rules for row in rule for a in row)
    with TemporaryDirectory() as work:
        exe = Path(work) / 'encounters'
        subprocess.run([os.environ.get('CXX', 'c++'), '-std=c++17', '-O3',
                        str(Path(__file__).with_suffix('.cpp')), '-o', str(exe)], check=True)
        def history(seed, rate, end):
            trial = subprocess.run([str(exe), str(end), str(seed), str(rate)], check=True,
                                   input=raw, capture_output=True, text=True)
            report = summarize(trial.stdout.splitlines(), seed, rate, end)
            print(seed, rate, report['contacts_by_number_of_one_inputs'], flush=True)
            return report
        short = subprocess.run([str(exe), 'surface'], check=True, input=raw,
                               capture_output=True, text=True)
        return study(history, short.stdout.splitlines())


def save(result):
    # Keep each count vector on one line so the two outcomes stay together.
    text = json.dumps(result, indent=2)
    text = re.sub(r'\[[\d,\s]+\]', lambda m: json.dumps(json.loads(m[0])), text)
    Path('data/rewrite-dimer-encounters.json').write_text(text+'\n')


if __name__ == '__main__':
    save(run())
