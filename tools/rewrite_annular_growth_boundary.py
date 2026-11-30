#!/usr/bin/env python3
"""Exact growth kick from a stationary pair of marked neutral annuli."""
import json
from fractions import Fraction
from itertools import product
from pathlib import Path

from rewrite_annular_growth import diagnose


def observables(state):
    row = diagnose(state)
    counts = row['one_sided_size_counts']
    return {
        'parent_loops': Fraction(row['parent_loops']),
        'equilibrium_parent_loops': sum((Fraction(m, 2*m-1)*n for m, n in counts.items()), Fraction()),
        'core_total': Fraction(row['one_sided_core_total']),
        'equilibrium_core_total': sum((Fraction(2*m, m+1)*n for m, n in counts.items()), Fraction()),
    }


def run():
    component = json.loads(Path('data/rewrite-annular-kinetics.json').read_text())['one_sided_annulus_examples'][1]
    # Protected attachment ends 0 and 1 remain marked. Each factor has
    # three equiprobable shapes; use disjoint internal atom names.
    shapes = component['states']
    sources = [tuple(map(tuple, a))+tuple(tuple(x if x < 2 else x+2 for x in row) for row in b)
               for a, b in product(shapes, repeat=2)]
    initial = {key: sum(observables(s)[key] for s in sources)/len(sources)
               for key in observables(sources[0])}
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    result = {'scope': 'Exact single growth from the stationary product of two two-vertex neutral annuli, with marked protected attachments. No growth equilibrium assumed.',
              'source_states': sources, 'source_weights': '1/9',
              'initial_means': {k: str(v) for k, v in initial.items()}, 'rule_banks': []}
    for bank, rules in (('full', catalogue), ('transparent', [r for r in catalogue if r['boundary_transparent']])):
        sums = {key: Fraction() for key in initial}
        cases = 0
        for source in sources:
            for v in range(len(source)):
                for rule in rules:
                    names = list(source[v])+[6, 7, 8]
                    target = source[:v]+source[v+1:]+tuple(tuple(names[a] for a in row) for row in rule['rhs'])
                    for key, value in observables(target).items():
                        sums[key] += value
                    cases += 1
        means = {k: v/cases for k, v in sums.items()}
        record = {'rule_bank': bank, 'equally_weighted_growth_cases': cases,
                  'post_growth_means': {k: str(v) for k, v in means.items()},
                  'post_growth_parent_loop_deviation': str(means['parent_loops']-means['equilibrium_parent_loops']),
                  'post_growth_core_total_deviation': str(means['core_total']-means['equilibrium_core_total']),
                  'mean_loop_relaxation_correction': str(means['equilibrium_parent_loops']-means['parent_loops']),
                  'mean_loop_increment_after_full_relaxation': str(means['equilibrium_parent_loops']-initial['parent_loops'])}
        result['rule_banks'].append(record)
        print(json.dumps(record), flush=True)
    Path('data/rewrite-annular-growth-boundary.json').write_text(json.dumps(result, indent=2)+'\n')


if __name__ == '__main__':
    run()
