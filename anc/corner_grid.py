"""Exact integer lower sums for stable orbits at the flat corner."""

import argparse
import json
from pathlib import Path

import numpy as np


def vector(*values):
    return np.array(values, dtype=np.int64)


ZERO = vector(0, 0, 0, 0, 0, 0, 0)
RHO = vector(0, 1, 0, 0, 0, 0, 0)


def times_rho(p):
    """Basis: 1, rho, tau, rho*u, rho*tau, rho**2, rho**2*u."""
    c, r, t, ru, rt, rr, rru = p
    assert rt == rr == rru == 0
    return vector(0, c, 0, 0, t, r, ru)


def endpoint_gaps(word):
    """All upper-minus-lower differences, scaled by 2*len(word)*rho*(1+rho)."""
    scale = 2 * len(word)
    rotation, sum_angles = ZERO, ZERO
    orientation = 1
    holonomy = [0, 0, 0, 0]
    steps = []
    for offset, side, length in word:
        sigma = orientation
        delta = sigma if side == 2 else -sigma
        change = 0 if length % 2 == 0 else 3 - 2 * side
        orientation = sigma if length % 2 else -sigma
        cap_angle = rotation + sigma * vector(-2 * offset, 0, 2, 0, 0, 0, 0)
        next_angle = cap_angle + delta * vector(0, length + change, 0, -1, 0, 0, 0)
        sum_angles = sum_angles + rotation + cap_angle
        steps.append((rotation, cap_angle, next_angle, sigma, delta, orientation, side, length))
        rotation = next_angle
        for i, h in enumerate((sigma, sigma * offset, delta, delta * (length + change))):
            holonomy[i] += h
    assert orientation == 1 and holonomy == [0, 0, 0, 0]
    assert not rotation.any()

    high, low = [], []

    def record(height, side):
        (high if side == 1 else low).append(height)

    yb = ZERO
    for start, after_cap, after_fan, sigma, delta, new_sigma, side, length in steps:
        start, after_cap, after_fan = (
            scale * angle - sum_angles for angle in (start, after_cap, after_fan)
        )
        unit = scale * RHO
        ya = yb + after_cap + times_rho(after_cap)
        next_b = ya + after_fan + times_rho(after_fan)
        cap_c = yb + sigma * unit + times_rho(after_cap)
        record(yb, -sigma)
        record(yb + sigma * unit - times_rho(start), sigma)
        record(cap_c, sigma)
        first_cap_a = yb - start - times_rho(start)
        first_cap_a = first_cap_a + vector(2 * sigma * scale, 2 * sigma * scale, 0, 0, 0, 0, 0)
        last_cap_a = ya + vector(2 * sigma * scale, 2 * sigma * scale, 0, 0, 0, 0, 0)
        record(first_cap_a, sigma)
        record(last_cap_a, sigma)
        record(ya, delta)
        if side == 2:
            record(cap_c - 2 * sigma * unit, -delta)
        else:
            record(yb + 2 * sigma * (unit + times_rho(unit)), -delta)
        last_ab = (side == 2) == bool(length % 2)
        if last_ab:
            record(next_b, -delta)
            record(ya + after_fan - delta * unit, -delta)
        else:
            record(ya + after_fan + new_sigma * unit, -delta)
            record(next_b - 2 * delta * (unit + times_rho(unit)), -delta)
        yb = next_b
    assert not yb.any()
    return np.unique([a - b for a in high for b in low], axis=0)


def word_roster(path, maximum_shift):
    with path.open(encoding="utf-8") as stream:
        families = json.load(stream)
    words = {}
    for name, offsets, fans in families:
        assert len(offsets) == len(fans)
        shifts = range(maximum_shift + 1) if any(mult for _, mult, _ in fans) else (0,)
        for shift in shifts:
            word = tuple((d, s, c - 2 * mult * shift) for d, (s, mult, c) in zip(offsets, fans))
            words.setdefault(word, (name, shift))
    return words


def certified_u_intervals(gaps, i, n):
    """Inclusive u-cell index ranges on each tau cell in the rho slab i."""
    c, r, t, ru, rt, rr, rru = gaps.T

    def evaluate(j):
        return np.array((c * n * n + r * j * n + rr * j * j,
                         t * n * n + rt * j * n,
                         ru * j * n + rru * j * j))

    left, right = evaluate(i), evaluate(i + 1)
    middle = left + right - np.array((rr, np.zeros_like(rr), rru))
    a, t, u = np.concatenate((2 * left, middle, 2 * right), axis=1)
    indices = np.arange(n, dtype=np.int64)
    # For each coefficient the worst tau endpoint is the same for every u.
    intercept = a[:, None] * n + t[:, None] * (indices + (t[:, None] < 0))
    slope = 2 * u
    bad = np.any(intercept[slope == 0] <= 0, axis=0)
    positive, negative = slope > 0, slope < 0
    lower = np.max((-intercept[positive]) // slope[positive, None] + 1,
                   axis=0, initial=0)
    upper = np.min((intercept[negative] - 1) // (-slope[negative, None]) - 1,
                   axis=0, initial=n - 1)
    return lower, np.where(bad, -1, upper)


def certify(n, maximum_shift, path):
    assert 1 <= n <= 256 and 0 <= maximum_shift <= 48
    roster = [(endpoint_gaps(word), name) for word, name in word_roster(path, maximum_shift).items()]
    # This also bounds every signed intermediate below 2**63.
    assert max(int(abs(gaps).max()) for gaps, _ in roster) < 100_000
    by_rho = []
    u_indices = np.arange(n)
    for i in range(1, n):
        covered = np.zeros((n, n), dtype=bool)
        for gaps, _ in roster:
            lower, upper = certified_u_intervals(gaps, i, n)
            covered |= (u_indices >= lower[:, None]) & (u_indices <= upper[:, None])
        by_rho.append(int(covered.sum()))
    return len(roster), [0] + by_rho


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", type=int, default=128)
    parser.add_argument("--maximum-shift", type=int, default=12)
    args = parser.parse_args()
    rosters, counts = certify(args.grid, args.maximum_shift, Path(__file__).with_name("corner_words.json"))
    total, volume = sum(counts), args.grid**3
    print(f"{rosters} words, {total}/{volume} certified boxes ({total / volume:.8%})")
    print("Counts by aspect-ratio slab:", counts)


if __name__ == "__main__":
    main()
