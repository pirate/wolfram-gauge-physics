#!/usr/bin/env python3
"""Third hidden-return layer; keep its result separate from earlier depths."""
import json
from fractions import Fraction
from pathlib import Path

from fiber_source_capacity import experiment


if __name__ == '__main__':
    result = {'runs': []}
    for side, seed in ((4, None), (4, 'twist10'), (4, 'twist01'), (4, 'twist11')):
        row = experiment(side, 3, seed)
        assert sum(row['exact_equitable_quotient']['source']) == 1
        gamma = Fraction(row['exact_equitable_quotient']['slowdown_coefficient_exact'])
        row['visible_occupation_before_exit_exact'] = str((gamma-1)/48)
        row['return_before_exit_probability_exact'] = str(1-3/(gamma-1))
        result['runs'].append(row)
        Path('data/fiber-source-deeper-returns.json').write_text(json.dumps(result, indent=2)+'\n')
        print(json.dumps({k: row[k] for k in ('side', 'sign_seed', 'depth',
              'retained_hyperplanes', 'source_slowdown_variational_coefficient',
              'return_before_exit_probability_exact')}), flush=True)
