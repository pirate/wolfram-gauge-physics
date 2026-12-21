"""Does a dimer improve its predictions of the surrounding graph?

Run from ((0,1,2),(1,2,0)), unit growth at every row with all 49
transparent rules equally likely, atom proposals at rate r. Use the
same sampler as rewrite_dimer_encounters. No action depends on the
observation, and the scores never enter the graph.

What counts as a prediction
----------------------------
Contract the shared parent of a dimer. Of its four cyclically ordered
legs, the two pairs in the same row are locally closer than the pairs
across the parent. The one alternative resolution, its actual parent
flip, exchanges the two pairings. Ask whether this *existing* grouping
predicts which two neighboring legs will meet the same exterior row.
Calling this a forecast is our operational interpretation. No rule
labels a prediction as correct or calculates an accuracy.

Open a window at birth or just after ANY proposal touching either row,
including null proposals, if all four legs meet distinct outside rows.
Read just BEFORE the next incident proposal. Only the outside can have
changed in between. A single new shared outside row on adjacent legs
makes a decisive comparison. Same row inside = hit, different rows =
miss. The alternative scores exactly the reverse. Count no returns,
opposite legs and multiple returns separately. A window still open at
the population cutoff has no outcome. This measures which pair closes
conditional on a decision, not whether a return will happen at all.

An obstruction to feedback on the same inputs
---------------------------------------------
Mark the two boundary occurrences of a decisive return. Follow each
through the usual disk boundary identification until it ceases to
belong to the dimer or ceases to be exterior. No atom name suffices:
a flip can exchange both ends of the same atom. Only the passive
accounting uses the marks.

While both inputs survive, a blank dimer stays blank and ONLY a
parent flip can change whether they are grouped together.

* A boundary flip consumes one leg of the participating row and exports
  the other. To keep both marks they must both be on the untouched row.
  The new diagonal is exterior. A new self-link would have to use one
  of those two untouched marks, ending its exposure.
* Growth's output at the old parent keeps at most one old child, always
  in the same slot. Its children are distinct if the inputs are. It
  cannot import a self-link from a different row.
* Outside events cannot move the two inside ends. The parent flip
  rotates the four ports one step and toggles the grouping. No other
  internal flip is available on a blank dimer.

In particular the switch clock has rate r after either outcome, even
if the rest of the universe contains other records. At a local proposal
the switch probability is r/(2+5r). Conditioning on later survival can
hide this symmetry. Growth alone drops an input at rate 1 when grouped
and 2*31/49 when split. Each marked row is also vulnerable to boundary
flips. The two input configurations do not have equal lifetimes.

For any fixed elapsed time t, write z=+1 for an initial hit, -1 for a
miss. The probability of keeping both inputs exposed AND grouping them
together at t, given the entire past, is at most

    exp(-t) (1 + z exp(-2rt))/2.

Indeed one can run the parent clock independently forever. Conditional
on its path, growth loss has hazard at least one until either mark
is lost. Dropping the additional losses gives the exponential factor.
On survival the grouping is fixed by the parity of that clock, giving
the other factor. After a miss the bound maximizes at log(1+2r)/(2r)
and is strictly below 1/2. This is a retention bound at a fixed time,
not a bound conditional on seeing the same task recur.

Where a recorded miss goes
--------------------------
A flip on the returning row can import the second returning leg. On a
miss this writes a blocked self-link across the two rows: the two slots
differ because the legs were adjacent. On a hit the second leg was on
the very row being updated, so this write is impossible. This is a real
asymmetry in how the graph responds. Does it correct the mismatch?

Trace the written link until it first ceases to be internal. Call its
two states D (different rows) and S (same row), starting in D. A
parent flip exchanges them. A boundary flip cannot remove it in S.
In D every boundary flip exports an end, even if another link comes
in. The new diagonal occupies the old self-link slot and leads to the
outside row that just received the exported end. This is necessarily
a new return ACROSS the parent. A third leg might also meet that row,
so the immediate score through it, same minus across, is -1 or 0.

For growth count returns via the two new rows, excluding inherited
routes. The calculation below enumerates the 49 choices. In S only
growth on the loop row releases it, always, with 27 same-row returns.
In D each row has 31 releasing rules, 3 with a same-row and 19 with an
across-parent return. Growth retaining the loop preserves its state.

Let D and S now denote expected times in those states until release.
The growth hazard of release is at least one. Balancing entries into
and exits from S gives rD=(r+1)S, independent of exterior activity.
Thus for the immediate score R on the releasing rows

    E[R | growth release] = (27 S - 32 D)/(49 S + 62 D)
                          = -(5r+32)/(111r+62).

The total flip-release rate in D is at most 2r. Since release occurs
almost surely, 1 <= S + (62/49+2r)D. Consequently

    E[R] <= -(5r+32)/(98r^2+209r+62) < 0.

Both formulas hold conditional on any history at writing, with
unlimited follow-up. This score concerns the immediate local effect
of release. It is NOT a score on the next fresh prediction window.
Finite runs report unfinished records separately.

Separating experience, age and selection
----------------------------------------
Each seed and rate gives one uninterrupted history, not repeated
preparations of an observer. Seed 32 was exploratory. We report:

* The first dimer born, even if it never has a decisive return.
* Equal first and second blocks for every dimer reaching 2,4,...,64
  decisions. Later blocks select repeaters. The separate birth cohort
  takes everyone born at populations in [N/16,N/8), follows three
  population doublings from each birth, and includes inactive sites.
* Immediately after a decision, the mark audit counts parent switches
  and losses before any later selection. For consecutive decisions
  it distinguishes recurrence on the same two exposed inputs.
* The first decision per dimer by N/2 where one returning leg meets
  an outside parent and the other an incompatible child. Conditional
  on this geometry, the proposal on the first leg (contact), second
  leg (blocked) and shared parent (toggle) each have probability
  r/(2+5r). On a miss the contact necessarily writes the loop. This
  compares spontaneous assignments, not schedules constructed for
  an effect. All other draws are counted. Keep the assigned denominator
  for the next three decisions. A difference of hits minus misses per
  assignment scores absent decisions zero. Later decisions can involve
  new inputs, and different sites in one history can share causes.

A spontaneous change after a miss is insufficient to infer adaptation.
In particular a parent flip may be useful after an error while occurring
just as often after success. None of these bounds rules out a larger
observer with different ports for retaining inputs and recording outcomes.

Feedback between two sites
--------------------------
Can a previous interaction stabilize a future match? Give each of
two dimers just one end of a shared child link. The actual slot
at either end must match the other for a child flip. This second
experiment measures synchronization, a prerequisite for contact.
It does not equate synchronizing the two ends with predicting an
independently changing exterior.

Count every occasion where the link is enabled and both dimers have
self-links, one enabled and one blocked. The blocked loop can occupy
the same row (S) or different rows (D). The proposal on the shared
link renews the diagonal. The equally likely proposal on the blocked
loop does nothing. These are two natural draws from precisely the same
eligible geometry. Include all occurrences of both draws, with possible
overlap. A new diagonal replacing the marked one continues the channel.
Stop at the loss of either endpoint to growth or another interaction.
Also record the first three subsequent proposals on the channel, whether
they succeed or fail. A lost channel cannot make another prediction.

There are four row clocks and seven atom clocks touching this patch.
For the next such proposal, shared-link repetition is equally likely
in both groups. So is loss by growth, at rate 2*31/49. Each of two
parent clocks toggles one slot. Before contact the enabled self-loop
adds a third toggle clock. Contact consumes that loop, replacing it
with a blocked shared link. The toggle rate drops from 3r to 2r.

What happens to the other loop matters. In D it becomes an enabled
shared link touching one marked row. This introduces a new loss clock
of rate r, exactly cancelling the gain in immediate availability.
In S it stays on its own row. A free child moves to the other marked
row and changes slots. Let c0,c1 be 0 or 1 according as this free
child's contact is disabled or enabled before and after that move,
using the exterior just before the next local proposal. Until then
the same outside events are possible. The change in probability of
still being available at that step in S is

    r (1 + c0 - c1) / (4 + 7r) >= 0.

The immediate effect need not last. Even a second contact on the
same diagonal without intervening changes reverses the first one.
Compare readiness after one proposal with success at the next actual
attempt. Report losses and censoring against the original denominator.
For later attempts the risk set consists of survivors of the previous
attempt. Seed 41 was exploratory. Seeds 46-49 repeat the comparison
after observing the first four runs.

Run from the repository root with python3 tools/rewrite_dimer_feedback.py
"""
import json
import os
import re
import subprocess
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory


def catalogue():
    bank = json.loads(Path('data/rewrite-growth-classification.json').read_text())
    rules = [e['rhs'] for e in bank['connected_rules'] if e['boundary_transparent']]
    assert len(rules) == 49
    return rules


def growth_effect(rules):
    """Read the exterior endpoints of the legs at the parent after growth."""
    single = Counter()
    split = [Counter(), Counter()]
    for rule in rules:
        _, a, b = rule[0]
        assert a != b and a not in (0, 2) and b not in (0, 1)
        assert a >= 3 or b >= 3

        def outside(atom):
            # An old leg that stayed in the row goes to old surroundings.
            return next((j for j in (1, 2) if atom in rule[j]), None)

        # In S the original children were the two ends of the same atom.
        u = outside(a if a >= 3 else 3-a)
        v = outside(b if b >= 3 else 3-b)
        assert u and v
        single['same' if u == v else 'neither'] += 1
        for s in (1, 2):
            # In D the untouched row has the loop in slot 3-s, adjacent
            # across the parent to s. The other untouched leg is exterior.
            if s in (a, b):
                split[s-1]['retained'] += 1
                continue
            left, right = outside(a), outside(b)
            if left == right:
                key = 'same'
            elif outside(s) == (left if s == 1 else right):
                key = 'across'
            else:
                key = 'neither'
            split[s-1][key] += 1
    assert single == {'same': 27, 'neither': 22}
    assert split[0] == split[1] == {'retained': 18, 'same': 3, 'across': 19, 'neither': 9}
    return {'same_row': single, 'split_per_row': split[0]}


def summarize(text, seed, rate, end):
    rows = defaultdict(list)
    for line in text.splitlines():
        key, *values = line.split()
        if key == 'first':
            first = ''.join(values)
        else:
            rows[key].append(list(map(int, values)))
    windows, = rows['windows']
    writes, pending = rows['writes'][0]
    assert writes == pending + sum(map(sum, rows['release']))
    assert windows[3:] == [row[0] for row in rows['initial']]

    paired = {}
    for j, block in enumerate(rows['block']):
        table = rows['paired'][2*j:2*j+2]
        n = sum(map(sum, table))
        if n:
            paired[2**j] = {'sites': n, 'first_last': table, 'hits': block[:2],
                            'improved_declined': block[2:]}
    assignment = {}
    for k, outcome in enumerate(('miss', 'hit')):
        counts = rows['eligible'][k]
        record = {'other': counts[-1]}
        for a, label in enumerate(('contact', 'blocked', 'toggle')):
            offset = 9*k+3*a
            record[label] = {'assigned': counts[a], 'next_three_miss_hit_absent': [
                [m, h, counts[a]-m-h] for m, h in rows['later'][offset:offset+3]]}
        assignment[outcome] = record

    return {
        'seed': seed, 'rate': rate, 'end': end, 'born': rows['born'][0][0],
        'first_site_hits_in_order': first,
        'windows_none_opposite_multiple_miss_hit': windows,
        'first_later_by_previous_proposal': {
            event: rows['source'][2*j:2*j+2]
            for j, event in enumerate(('blocked', 'parent', 'boundary', 'growth', 'birth'))},
        'by_block_length': paired,
        'birth_cohort': {
            'proposals_clear_miss_hit_by_doubling': rows['phase'],
            'net_hits_down_equal_up': rows['cohort'][0]},
        'marked_inputs': {
            'switch_probability': str(Fraction(rate, 5*rate+2)),
            'proposals_switches_losses_after_miss_and_hit': rows['initial'],
            'proposals_switches_losses_until_next_decision_or_loss': rows['clock'],
            'next_other_miss_hit_same_miss_hit': rows['repeat']},
        'feedback': assignment,
        'recorded_misses': {
            'writes': writes, 'unfinished': pending,
            'release_neither_same_across_both': dict(zip(
                ('flip', 'same_row_growth', 'split_growth'), rows['release'])),
            'infinite_followup_mean_if_growth': str(Fraction(-5*rate-32, 111*rate+62)),
            'infinite_followup_mean_upper_bound': str(Fraction(-5*rate-32, 98*rate**2+209*rate+62))}}


def contacts(text, seed):
    result = {'seed': seed, 'rate': 256, 'end': 2**20}
    rows = [list(map(int, line.split())) for line in text.splitlines()]
    assert len(rows) == 4
    for i, state in enumerate(('same_row', 'split')):
        groups = result[state] = {}
        for j, proposal in enumerate(('blocked', 'contact')):
            n, *data = rows[2*i+j]
            first = data[:4]
            later = [data[k:k+4] for k in (4, 8, 12)]
            assert sum(first) <= n and sum(later[0]) == n
            assert all(sum(y) == sum(x[:2]) for x, y in zip(later, later[1:]))
            groups[proposal] = {
                'assigned': n,
                'first_blocked_ready_lost_repeat_censored': first+[n-sum(first)],
                'attempts_blocked_success_lost_censored': later}
    return result


def study(run):
    # The longer-lived observers get more flips per growth. Keep each
    # rate separate because changing that ratio also changes the physics.
    result = {'growth': growth_effect(catalogue()), 'histories': []}
    for seed in range(33, 41):
        end = 2**21 if seed <= 36 else 2**16
        for rate in (1, 4, 16, 64) if seed <= 36 else (1024,):
            report = summarize(run(seed, rate, end), seed, rate, end)
            result['histories'].append(report)
            print(seed, rate, report['windows_none_opposite_multiple_miss_hit'][-2:], flush=True)
    result['two_sites'] = [contacts(run(seed, 256, 2**20, 'contacts'), seed)
                           for seed in range(42, 50)]
    return result


def save(result):
    text = json.dumps(result, indent=2)
    text = re.sub(r'\[[\d,\s]+\]', lambda m: json.dumps(json.loads(m[0])), text)
    Path('data/rewrite-dimer-feedback.json').write_text(text+'\n')


if __name__ == '__main__':
    raw = ' '.join(str(a) for rule in catalogue() for row in rule for a in row)
    with TemporaryDirectory() as work:
        exe = Path(work) / 'feedback'
        subprocess.run([os.environ.get('CXX', 'c++'), '-std=c++17', '-O3',
                        str(Path(__file__).with_suffix('.cpp')), '-o', str(exe)], check=True)

        def run(seed, rate, end, *args):
            return subprocess.run([str(exe), str(end), str(seed), str(rate), *args],
                                  input=raw, capture_output=True, text=True, check=True).stdout

        save(study(run))
