"""Reproduce the finite strip winding calculations from the transparent growth bank.

Face 0 belongs to the toroidal seed. Each growth creates one new face, named
by its birth step. Rule 101 is the zero-based catalogue entry. The continuation
word selects which of its three output relationships grows next. Atom 3*k is
the first fresh atom at growth step k. After flipping it, the inverse move is
on the newly created diagonal, so its raw name must be tracked.

On the 72-growth strip with continuation (1,1,2,1,2,2), select k=12,18,...,54.
Relative to the unchanged strip, flipping that diagonal contributes +1 at
face k-1 and -1 at face k-7 in all 256 assignments tested. Interior signs
cancel along a consecutive run. The end caps have their own winding. A
37-growth preparation admits zero winding everywhere after its six selected
diagonals are flipped. Starting from there, undoing two consecutive flips
and restoring the first transports the isolated pair one cell forward.

These finite replays use prescribed eligible matches. A proof for arbitrary
strip lengths and the rate of transport under unrestricted flips remain open.

uv run --with numpy --with scipy --with sympy --with networkx python tools/rewrite_vortex_strip.py
"""
import hashlib
import json
from collections import Counter
from pathlib import Path

from rewrite_completed_transport import flips
from rewrite_face_perimeter_growth import patch
from rewrite_face_vortices import vertex_phases, vortices
from rewrite_growth_classification import substitute
from rewrite_vortex_local_readout import observe, vertex_adjacency
from rewrite_vortex_time_correlations import carry


WORD = (1, 1, 2, 1, 2, 2)


def grow(rule, count, word, first_child=None):
    state = ((0, 1, 2), (1, 2, 0))
    corners = [(0, 0, 0)] * 2
    site = 0
    shape, _ = patch(rule)
    for step in range(1, count + 1):
        old = corners.pop(site) + (step,)
        state = substitute(state, site, rule)
        corners.extend(tuple(old[p] for p in row) for row in shape)
        child = first_child if step == 1 and first_child is not None else word[(step - 1) % len(word)]
        site = len(state) - 3 + child
    return state, {(v, p): face for v, row in enumerate(corners) for p, face in enumerate(row)}


def flip(state, owner, atom):
    event, = flips(state, atom=atom)
    return event['target'], carry(owner, event), event['fresh_atom']


def fields(state, owner):
    w, current, _ = vortices(state)
    # Surviving darts identify faces across rewrites, even when the routine
    # that traces the new boundaries enumerates them in a different order.
    material = {}
    for dart, f in current.items():
        face = material.setdefault(f, owner[dart])
        assert face == owner[dart]
    return {material[f]: sign for f, sign in enumerate(w) if sign}


def boundary_atoms(state, owner, face):
    return {state[v][p] for (v, p), label in owner.items() if label == face}


def trajectory(state, owner, diagonals, steps, fixed=None):
    fixed = fixed or {}
    previous = fields(state, owner)
    records = []
    for site in steps:
        atom = diagonals[site]
        old_state, old_owner = state, owner
        state, owner, diagonals[site] = flip(state, owner, atom)
        current = fields(state, owner)
        assert all(current.get(f) == x for f, x in fixed.items())
        active = {f: x for f, x in current.items() if f not in fixed}
        assert sorted(active.values()) == [-1, 1]
        paths, _, _, _, _ = vertex_phases(state)
        adjacency = vertex_adjacency(state)
        readings = {}
        crossed = {}
        for face, sign in active.items():
            path, = (p for p in paths if owner[p[0]] == face)
            reading = observe(state, path, adjacency, 5)
            readings[face] = reading
            if reading is not None:
                assert reading['winding'] == sign
            old_faces = [f for f, x in previous.items() if x == sign and f not in fixed]
            if old_faces and old_faces != [face]:
                old_face, = old_faces
                # A material edge must separate these same two faces both
                # before and after the event to certify a crossing.
                shared = (boundary_atoms(old_state, old_owner, old_face)
                          & boundary_atoms(old_state, old_owner, face)
                          & boundary_atoms(state, owner, face)
                          & boundary_atoms(state, owner, old_face))
                assert shared
                crossed[sign] = min(shared)
        records.append({'diagonal': site, 'removed_atom': atom, 'winding': active,
                        'crossed_surviving_atom_by_sign': crossed, 'local_readings': readings})
        previous = current
    return records


def assignments(rule):
    state, owner = grow(rule, 72, WORD)
    base = fields(state, owner)
    sites = list(range(12, 55, 6))
    digest = hashlib.sha256()
    examples = []
    for mask in range(1 << len(sites)):
        current, labels = state, owner
        expected = Counter(base)
        for i, site in enumerate(sites):
            if mask & (1 << i):
                current, labels, _ = flip(current, labels, 3 * site)
                expected[site - 1] += 1
                expected[site - 7] -= 1
        measured = fields(current, labels)
        assert measured == {f: x for f, x in expected.items() if x}
        winding = sorted(measured.items())
        digest.update((json.dumps(winding) + '\n').encode())
        if mask in (0, 2, 4, 6, 254, 255):
            examples.append({'mask': mask, 'signed_faces': winding})
    return {'growth_steps': 72, 'sites_in_bit_order': sites, 'assignments': 1 << len(sites),
            'winding_sha256_in_mask_order': digest.hexdigest(), 'examples': examples}


def run():
    catalogue = json.loads(Path('data/rewrite-growth-classification.json').read_text())['connected_rules']
    assert catalogue[101]['boundary_transparent']
    rule = catalogue[101]['rhs']
    caps = []
    for count in range(36, 42):
        state, owner = grow(rule, count, WORD)
        diagonals = {}
        for site in range(6, count + 1, 6):
            state, owner, diagonals[site] = flip(state, owner, 3 * site)
        caps.append({'growth_steps': count, 'signed_faces': fields(state, owner)})
        if count == 37:
            assert not fields(state, owner)
            neutral_path = trajectory(state, owner, diagonals, [18, 24, 18])
            assert [r['winding'] for r in neutral_path] == [{11: 1, 17: -1}, {11: 1, 23: -1}, {17: 1, 23: -1}]
            assert all(reading is not None for r in neutral_path for reading in r['local_readings'].values())

    # Preserve the earlier flat-bulk example too. In two of its events both
    # signs move; the period-six example above resolves the moves individually.
    state, owner = grow(rule, 30, (2,), first_child=1)
    state, owner, _ = flip(state, owner, 90)
    assert not fields(state, owner)
    diagonals = {k: 3*k for k in range(8, 16)}
    for site in (10, 13, 14):
        state, owner, diagonals[site] = flip(state, owner, diagonals[site])
    before = fields(state, owner)
    flat = trajectory(state, owner, diagonals, [8, 11, 12, 10, 15, 13, 12, 8])
    assert flat[-1]['winding'] == {f+1: x for f, x in before.items()}

    word = (0, 0, 2, 1, 2, 1, 2)
    state, owner = grow(rule, 77, word)
    fixed = fields(state, owner)
    state, owner, inverse = flip(state, owner, 53)
    seven = trajectory(state, owner, {53: inverse, 74: 74}, [74, 53], fixed)
    return {'catalogue_index': 101, 'rhs': rule, 'continuation': WORD,
            'finite_assignments': assignments(rule), 'all_selected_diagonals_flipped': caps,
            'neutral_strip': {'growth_steps': 37, 'events': neutral_path},
            'flat_bulk': {'growth_steps': 30, 'initial_winding': before, 'events': flat},
            'period_seven': {'growth_steps': 77, 'continuation': word, 'fixed_winding': fixed, 'events': seven}}


if __name__ == '__main__':
    result = run()
    Path('data/rewrite-vortex-strip.json').write_text(json.dumps(result, indent=2) + '\n')
