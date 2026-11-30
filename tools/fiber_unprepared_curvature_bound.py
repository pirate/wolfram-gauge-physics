#!/usr/bin/env python3
"""Exact finite sums for an all-time curvature bound, not a trajectory fit.

The initial measure is the uniform full-image sector conditioned on K=0.
All calculations use integer weights and rational arithmetic. Floating
output is only for displaying the resulting exact finite-sum quantities.
"""
import json
import math
from fractions import Fraction
from pathlib import Path


def prime_at_least(value):
    candidate = max(3, value | 1)
    while any(candidate % d == 0 for d in range(3, math.isqrt(candidate)+1, 2)):
        candidate += 2
    return candidate


def population_weights(F, p, rotation_count):
    """The usual sector weights, or weights excluding a rotation window."""
    current = p**F
    out = [current-1]
    for k in range(F//2-1):
        numerator = current*(F-2*k)*(F-2*k-1)*rotation_count
        denominator = (k+1)**2*p*p
        current, remainder = divmod(numerator, denominator)
        assert remainder == 0
        out.append(current)
    return out


def bounds(F, p, window=1, alpha=1):
    assert F >= 8 and F % 2 == 0 and 1 <= window <= (p-1)//2
    weights = population_weights(F, p, p-1)
    excluded = population_weights(F, p, p-1-2*window)
    W, w0 = sum(weights), weights[0]
    M1 = sum(k*w for k, w in enumerate(weights))
    KR = sum(k*(F-2*k)*w for k, w in enumerate(weights))
    F3 = F*(F-1)*(F-2)
    # The removed proper-image configurations have no birth; restoring
    # the k=0 rate normalization contributes the final F3 here.
    R3 = sum((F-2*k)*(F-2*k-1)*(F-2*k-2)*w for k, w in enumerate(weights))+F3
    window_fraction = Fraction(2*window, p-1)
    pi0 = Fraction(w0, W)
    reference_units = window_fraction*Fraction(M1, W)
    reference_presence = Fraction(W-sum(excluded), W)
    forward_flux = Fraction(72*F*(p-1)*R3, p*p*F3*W)
    backward_flux = Fraction(72*F*sum(k*k*(F-2*k)*w for k, w in enumerate(weights)), F3*W)
    assert forward_flux == backward_flux
    unit_birth_flux = window_fraction*forward_flux
    angular_entry_flux = (Fraction(12*alpha*KR, (p-1)*(F-1)*W)
                          if window < (p-1)//2 else Fraction(0))
    U = reference_units/pi0
    B = unit_birth_flux/pi0
    J = angular_entry_flux/pi0
    return {'faces': F, 'p': p, 'window_edges': window, 'alpha_for_entry_bound': alpha,
            'F_squared_over_p': F*F/p,
            'stationary_all_reflection_probability': float(pi0),
            'density_ceiling_relative_to_stationarity': float(1/pi0),
            'stationary_mean_pairs': float(Fraction(M1, W)),
            'stationary_mean_window_rotations': float(reference_units),
            'stationary_probability_any_window_rotation': float(reference_presence),
            'all_time_mean_window_rotations_upper_bound': float(U),
            'all_time_probability_any_window_rotation_upper_bound': min(1., float(reference_presence/pi0)),
            'all_time_mean_window_birth_rate_upper_bound': float(B),
            'all_time_mean_angular_entry_rate_upper_bound': float(J),
            'expected_window_births_by_time_F_upper_bound': float(F*B),
            'probability_any_window_visit_by_time_F_upper_bound': min(1., float(F*(B+J))),
            'unclipped_window_entry_count_by_time_F_upper_bound': float(F*(B+J)),
            'expected_time_averaged_window_count_upper_bound': float(U),
            'mean_first_window_birth_time_lower_bound': float(1/(2*B)),
            'F_squared_times_occupancy_bound': float(F*F*U),
            'F_cubed_times_birth_rate_bound': float(F**3*B)}


if __name__ == '__main__':
    result = {'scope': 'Uniform full-image all-reflection starts; exact all-time '
                       'Markov domination and stationary finite sums; no mixing assumption',
              'runs': []}
    for F in (32, 128, 512, 2048):
        p = prime_at_least(F*F//4)
        row = bounds(F, p)
        result['runs'].append(row)
        print(json.dumps(row), flush=True)
    zeta = 4.
    term, partition, first_moment_numerator = 1., 1., 0.
    for k in range(1, 100):
        term *= zeta/(k*k)
        partition += term
        first_moment_numerator += k*term
    result['few_defect_limit'] = {
        'zeta': zeta, 'I0_2_sqrt_zeta': partition,
        'sqrt_zeta_I1_2_sqrt_zeta': first_moment_numerator,
        'unit_window_F_squared_occupancy_bound_limit': 2*zeta*first_moment_numerator,
        'unit_window_F_cubed_birth_rate_bound_limit': 144*zeta*zeta*partition,
        'alpha_one_F_squared_angular_entry_rate_bound_limit': 12*zeta*first_moment_numerator}
    Path('data/fiber-unprepared-curvature-bound.json').write_text(json.dumps(result, indent=2)+'\n')
