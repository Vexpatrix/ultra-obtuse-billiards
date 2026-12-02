"""Reproduce the exact sheared-cell lower bound and its two disk bounds."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from functools import cache
import json
from math import floor
from pathlib import Path

import numpy as np

from corner_grid import endpoint_gaps


HERE = Path(__file__).resolve().parent


def canonical(word):
    return min(word[i:] + word[:i] for i in range(len(word)))


@cache
def gaps_for(word):
    assert 2 <= len(word) <= 24
    assert all(side in (1, 2) and abs(cap) < 100 and abs(length) < 10_000
               for cap, side, length in word)
    return endpoint_gaps(word)


def roster(include_low_ratio_families):
    old = json.loads((HERE / "corner_words.json").read_text(encoding="utf-8"))
    mined = json.loads((HERE / "mined_words.json").read_text(encoding="utf-8"))
    atlas = json.loads((HERE / "halton_words.json").read_text(encoding="utf-8"))
    later = set(atlas["later_indices"])
    families = set()
    fixed = set()
    shifted_families = mined["shifted_families"]
    if include_low_ratio_families:
        shifted_families = shifted_families + mined["low_ratio_families"]
    for _, caps, fans in old + shifted_families:
        if any(m for _, m, _ in fans):
            families.add((tuple(caps), tuple(map(tuple, fans))))
            families.add((tuple(caps), tuple((3 - s, m, c) for s, m, c in fans)))
        else:
            fixed.add(canonical(tuple((d, s, l) for d, (s, _, l) in zip(caps, fans))))
    examples = [
        word for index, word in enumerate(atlas["words"])
        if word is not None and index not in later and len(word) <= 24
    ]
    for word in examples + mined["fixed_words"]:
        fixed.add(canonical(tuple(map(tuple, word))))
    return tuple(sorted(families)), tuple(sorted(fixed))


@cache
def shifted(family, j):
    caps, fans = family
    return canonical(tuple((d, s, c - 2 * m * j) for d, (s, m, c) in zip(caps, fans)))


def candidates(families, fixed, shifts):
    return sorted(set(fixed) | {shifted(fam, m) for fam in families for m in shifts})


def bernstein(gaps, a, b, den, chart):
    # chart is 2*tau = c0+c1*rho + w*(w0+w1*rho).
    c0, c1, w0, w1 = chart
    c, r, t, ru, rt, rr, rru = gaps.T
    p0 = 2*c + c0*t
    p1 = 2*r + c0*rt + c1*t
    p2 = 2*rr + c1*rt
    v0 = w0*t
    v1 = w0*rt + w1*t
    v2 = w1*rt
    u1, u2 = 2*ru, 2*rru

    def evaluate(x):
        return (p0*den**2 + p1*x*den + p2*x*x,
                v0*den**2 + v1*x*den + v2*x*x,
                u1*x*den + u2*x*x)

    left, right = evaluate(a), evaluate(b)
    square = (b-a)**2
    coeffs = tuple(np.concatenate((2*l, l+r-q*square, 2*r))
                   for l, r, q in zip(left, right, (p2, v2, u2)))
    return coeffs


def slabs(a, b, den, sheared):
    if not sheared:
        yield ((0, 0, 2, 0), range(0, min(20, (2*den)//a+4)))
        return
    # The total number of complete strips cannot exceed 2/rho_high.
    n = 2*den // b
    bottom, top = (n+1)//2, n//2
    for j in range(bottom):
        yield ((0, j, 0, 1), range(max(0, j-3), j+4))
    for j in range(top):
        yield ((2, -j, 0, -1), range(max(0, j-3), j+4))
    yield ((0, bottom, 2, -n), range(max(0, min(bottom, top)-3), max(bottom, top)+5))


def word_intervals(gaps, a, b, den, chart, nw, nu):
    """Return an inclusive integer u interval for each feasible w row."""
    magnitude = int(np.max(np.abs(gaps)))
    chart_size = max(map(abs, chart))
    assert 100 * (1 + magnitude) * (1 + chart_size) * den**2 < 2**62
    offset, w, u = bernstein(gaps, a, b, den, chart)
    max_offset, max_w, max_u = (int(np.max(np.abs(axis))) for axis in (offset, w, u))
    assert (1 + max_offset + max_w + 2 * max_u) * nw * nu < 2**62
    upper = offset + 2 * np.maximum(u, 0)
    if np.any((w == 0) & (upper <= 0)):
        return None
    inc, dec = w > 0, w < 0
    first = int(np.max((-upper[inc] * nw) // w[inc] + 1, initial=0))
    last = int(np.min((upper[dec] * nw - 1) // (-w[dec]) - 1, initial=nw - 1))
    if first > last:
        return None
    j = np.arange(first, last + 1, dtype=np.int64)
    intercept = offset[:, None] * nw + w[:, None] * (j + (w[:, None] < 0))
    slope = 2 * nw * u
    zero = slope == 0
    bad = np.any(intercept[zero] <= 0, axis=0)
    pos, neg = slope > 0, slope < 0
    lo = np.max((-intercept[pos] * nu) // slope[pos, None] + 1, axis=0, initial=0)
    hi = np.min((intercept[neg] * nu - 1) // (-slope[neg, None]) - 1,
                axis=0, initial=nu - 1)
    return first, last, lo, np.where(bad, -1, hi)


def interval_union(words, a, b, den, chart, nw, nu):
    lower = np.full((len(words), nw), nu, dtype=np.int64)
    upper = np.full((len(words), nw), -1, dtype=np.int64)
    used = 0
    for word in words:
        result = word_intervals(gaps_for(word), a, b, den, chart, nw, nu)
        if result is None:
            continue
        first, last, lo, hi = result
        valid = lo <= hi
        if not np.any(valid):
            continue
        lower[used, first:last + 1] = np.where(valid, lo, nu)
        upper[used, first:last + 1] = np.where(valid, hi, -1)
        used += 1
    if not used:
        return 0
    order = np.argsort(lower[:used], axis=0)
    lo = np.take_along_axis(lower[:used], order, axis=0)
    hi = np.take_along_axis(upper[:used], order, axis=0)
    previous = np.vstack((np.full((1, nw), -1), np.maximum.accumulate(hi, axis=0)[:-1]))
    return int(np.maximum(hi - np.maximum(lo - 1, previous), 0).sum())


def endpoint_window(word, a, den):
    """Necessary tau-bin range at the left rho endpoint, in bins of 1/(2D)."""
    gaps = gaps_for(word)
    assert 20 * (1 + int(np.max(np.abs(gaps)))) * den**3 < 2**62
    c, r, t, ru, rt, rr, rru = gaps.T
    offset = c * den**2 + r * a * den + rr * a**2
    slope = t * den**2 + rt * a * den
    upper = offset + 2 * np.maximum(ru * a * den + rru * a**2, 0)
    if np.any((slope == 0) & (upper <= 0)):
        return 1, 0
    inc, dec = slope > 0, slope < 0
    first = int(np.max((-upper[inc] * (2 * den)) // slope[inc], initial=0))
    last = int(np.min((upper[dec] * (2 * den) - 1) // (-slope[dec]), initial=2 * den - 1))
    return first, last


def filter_by_window(words, windows, chart, a, den):
    c0, c1, w0, w1 = chart
    left = c0 * den + c1 * a
    right = left + w0 * den + w1 * a
    first, last = min(left, right), max(left, right)
    kept = []
    for word in words:
        if word not in windows:
            windows[word] = endpoint_window(word, a, den)
        lo, hi = windows[word]
        # Include the adjacent bin at either end to handle closed cells.
        if lo <= hi and lo <= last and hi >= first - 1:
            kept.append(word)
    return kept


def extra_shifts(chart, shifts, b, den):
    """Try complementary shift indices from the opposite end of the cap phase."""
    _, j, w0, w1 = chart
    if w0 or abs(w1) != 1:
        return shifts
    complement = (2 * den) // b - abs(j) - 1
    return tuple(sorted(set(shifts) | set(range(max(0, complement - 3), complement + 4))))


# Limits, rho denominator, widths for sheared and other charts, and u resolution.
BANDS = (
    (Q(1, 256), Q(1, 64), 256, 64, 64, 2048),
    (Q(1, 64), Q(1, 8), 128, 120, 128, 8192),
    (Q(1, 8), Q(1, 2), 256, 160, 256, 8192),
    (Q(1, 2), Q(1), 512, 384, 384, 8192),
)
BAND_VOLUMES = (
    Q(10972937, 2147483648),
    Q(13384344029, 257698037760),
    Q(275195065327, 1374389534720),
    Q(556847725, 1610612736),
)


def certify_band(index):
    low, high, den, shear_width, axis_width, nu = BANDS[index]
    families, fixed = roster(include_low_ratio_families=high <= Q(1, 2))
    rows = []
    pending = Q(0)
    for a in range(int(low * den), int(high * den)):
        b = a + 1
        available = Q(0)
        windows = {}
        for chart, shifts in slabs(a, b, den, 2 * b <= den):
            _, _, w0, w1 = chart
            if index in (1, 2):
                shifts = extra_shifts(chart, shifts, b, den)
            assert (den * w0 + w1 * a) * (den * w0 + w1 * b) >= 0
            measure = Q(abs(2 * den * w0 + w1 * (a + b)), 4 * den**2)
            available += measure
            nw = axis_width if w0 else shear_width
            words = candidates(families, fixed, shifts)
            if index == 0:
                words = filter_by_window(words, windows, chart, a, den)
            count = interval_union(words, a, b, den, chart, nw, nu)
            pending += measure * Q(count, nw * nu)
        assert available == Q(1, den)
        right = Q(b, den)
        if (16 * right).denominator == 1 or right == high:
            rows.append((right, pending))
            pending = Q(0)
    total = sum(volume for _, volume in rows)
    assert total == BAND_VOLUMES[index]
    print(f"rho in [{low}, {high}]: {total}", flush=True)
    return rows


def print_lower_bounds(rows):
    total = sum(volume for _, volume in rows)
    assert total == Q(165755527699, 274877906944) and total > Q(3, 5)
    # The weights are decreasing. Use pi < 355/113 and sqrt(3) > 265/153.
    plane = sum(volume / (1 + right**2) for right, volume in rows) * Q(452, 355)
    angles = sum(volume / (1 + right + right**2) for right, volume in rows)
    angles *= Q(113 * 3 * 265, 355 * 153)
    for name, bound, expected in (
        ("larger acute angle", total, Q("0.603015")),
        ("disk in the two acute-angle coordinates", plane, Q("0.570306")),
        ("disk in the three-angle plane", angles, Q("0.552796")),
    ):
        assert bound >= expected
        digits = floor(100 * 10**9 * bound)
        print(f"{name}: at least {digits // 10**9}.{digits % 10**9:09d}%")
    # The first bin includes the omitted interval below 1/256 at zero volume.
    bins = [rows[0][1] + rows[1][1], *(volume for _, volume in rows[2:])]
    assert len(bins) == 16
    print("Percent within each 1/16 bin (rounded down):")
    print(" ".join(f"{n // 1000}.{n % 1000:03d}"
                   for n in (floor(1_600_000 * volume) for volume in bins)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, choices=range(1, 5), default=4)
    args = parser.parse_args()
    if args.jobs == 1:
        results = list(map(certify_band, range(len(BANDS))))
    else:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            results = list(pool.map(certify_band, range(len(BANDS))))
    print_lower_bounds([row for band in results for row in band])


if __name__ == "__main__":
    main()
