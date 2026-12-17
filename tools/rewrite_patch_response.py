"""What does conditioning reveal, and what can a neighbor actually read?

The four flat growth subsets of the reachable K3,3 form a binary code.
The cut rank of its indicator matrix counts distinct nonempty sets of
compatible completions: two rows have identical or disjoint supports by
subgroup translation. Under uniform sampling on the code, log2(rank) is
the mutual information because all blocks have the same size. See also
Arithmetic tensor geometry, Appendix A, https://github.com/openai/math
for the code tensor interpretation. Here this is a classical selection
effect. With all 64 choices retained every cut has rank one.

For the two grown patches use only the chance of no cross-patch flip by
proposal n, with growth switched off. S_n(i,j) counts surviving proposal
words starting from the ordered pair (i,j). Two preparations give the
ordered pair of probabilities S_n(i,j), S_n(j,i) divided by 9**n.
Forgetting which side was chosen with equal probability gives their mean.
Each depth below uses only that depth, without earlier readings, exit
channels, contact targets, or tracking the labels of internal atoms.

Distinguishing point preparations is weaker than identifying mixtures.
Rank seven at depth four allows 49 different rows but cannot separate all
probability distributions on them. Across depths and both roles the
response has full row rank at nine. This follows by concatenating integer
matrices: the known denominator in each block has no effect on rank.

uv run --with sympy python tools/rewrite_patch_response.py
"""
import json
from collections import Counter
from itertools import combinations, product
from pathlib import Path

import sympy as sp


def data(name):
    return json.loads(Path(f"data/rewrite-{name}.json").read_text())


def cut_rank(words, side):
    # One row per local word and one column per complementary word.
    # The matrix tests whether the two partial choices fit together.
    other = sorted(set(range(6)) - set(side))
    matrix = sp.zeros(8, 8)
    for word in words:
        row = sum(word[v] << i for i, v in enumerate(side))
        column = sum(word[v] << i for i, v in enumerate(other))
        matrix[row, column] = 1
    return matrix.rank()


def flatness():
    record = data("port-collective")
    example = record["K33_certificate"]
    allowed = [tuple(int(i in subset) for i in range(6))
               for subset in record["flat_actual_growth_subsets"]]
    assert set(allowed) == {(a, a, a, b, b, b) for a, b in product(range(2), repeat=2)}
    # This binary code describes the support of the flat growth choices.
    # The underlying port connection still takes values modulo three.
    results = Counter()
    for pair in combinations(range(1, 6), 2):
        side = (0, *pair)
        atoms = Counter(a for v in side for a in example["state"][v])
        crossing = sum(n == 1 for n in atoms.values())
        results[crossing, cut_rank(allowed, side)] += 1
    assert results == {(9, 1): 1, (5, 4): 9}
    return [{'crossing_edges': edges, 'flatness_rank': rank, 'cuts': number}
            for (edges, rank), number in results.items()]


def first_contact():
    record = data("patch-composition")
    patches = record["patches"]
    indices = range(len(patches))
    bank = next(b for b in data("boundary-response")["banks"] if len(b["allowed_kinds"]) == 3)
    assert patches == data("boundary-response")["patches"]
    internal = sp.Matrix(bank["internal_event_matrix"])
    generator = internal - sp.diag(*[sum(row) for row in internal.tolist()])
    exits = sp.zeros(len(patches))
    for event in record["cross_patch_events"]:
        i, j = event["source_patch_indices"]
        exits[i, j] += 1
    reference = next(i for i in indices if patches[i]["catalogue_index"] == 101)
    assert patches[reference]["rhs"] == data("vortex-strip")["rhs"]
    atoms = len({a for row in record["three_to_five_port_witness"]["initial_state"] for a in row})
    assert atoms == 9
    counts = sp.ones(len(patches))
    levels = []
    responses = []
    catalogue = [patch["catalogue_index"] for patch in patches]
    for depth in range(1, 10):
        # Each proposal picks one of nine current atoms uniformly. Blocked
        # choices keep the state. A cross-patch flip terminates survival.
        # Internal transitions on opposite sides act on rows and columns.
        counts = (atoms * counts + generator * counts + counts * generator.T
                  - exits.multiply_elementwise(counts))
        pairs = [[(counts[i, j], counts[j, i]) for i in indices] for j in indices]
        paired = Counter(len(set(column)) for column in pairs)
        # A fair coin assigns the sides once, before any proposals. Forget
        # the coin, so that only the probability of survival is reported.
        pooled = [[left + right for left, right in column] for column in pairs]
        responses.extend([counts, counts.T])
        levels.append({
            'proposals': depth,
            'ordered_survival_rank': counts.to_DM().rank(),
            'rank_through_depth_both_roles_all_neighbors': sp.Matrix.hstack(*responses).to_DM().rank(),
            'reference_counts_by_distinct_pairs': dict(paired),
            'rule_101_distinct_means': len(set(pooled[reference])),
        })
        if depth == 4:
            # Record full catalogue numbers so patch 40 in the restricted
            # bank is recognizable as the strip's growth rule 101.
            fourth = {
                'references_separating_all_by_mean': [
                    catalogue[j] for j in indices if len(set(pooled[j])) == len(patches)],
                'rule_101_denominator': 2 * atoms**depth,
                'rule_101_numerators': {catalogue[i]: int(pooled[reference][i]) for i in indices},
            }
    assert [row['reference_counts_by_distinct_pairs'] for row in levels[:4]] == [
        {k: 49} for k in (4, 13, 37, 49)]
    assert levels[3]['ordered_survival_rank'] == 7
    assert levels[3]['rule_101_distinct_means'] == 49
    assert [row['rank_through_depth_both_roles_all_neighbors'] for row in levels[-2:]] == [45, 49]
    return {'levels': levels, 'four_proposals': fourth}


if __name__ == "__main__":
    result = {'balanced_cuts': flatness(), 'no_contact': first_contact()}
    Path('data/rewrite-patch-response.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
