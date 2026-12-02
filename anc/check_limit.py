"""Exact checks of the corrected limit maps. Uses only the standard library."""

import json
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import floor
from pathlib import Path


def fan_step(state, parameters):
    """Return a strict one-fan step and its integer bounce offsets."""
    b, r, sign = state
    rho, tau, u = parameters
    Y = 1 + sign * ((1 + rho) * b - rho * r)
    phase = tau + sign * rho * r + Y / 2
    d = floor(phase)
    eta = phase - d
    ra = r - 2 * sign * (d - tau) / rho
    a = b + ra
    if not (0 < Y < 2 and sign * b < 0 and eta and a):
        return None

    delta = 1 if a > 0 else -1
    s = 2 if sign == delta else 1
    center = (1 + rho) * abs(a) + delta * ra - u
    m = -floor((center + 1) / 2)
    next_r = ra + delta * (2 * m - u)
    next_b = a + next_r
    normalized = delta * next_b + rho * abs(a)
    if not (-1 < normalized < 1 and next_b):
        return None

    last_ab = delta * next_b < 0
    next_sign = delta if last_ab else -delta
    odd = (s == 2) == last_ab
    eps = 3 - 2 * s if odd else 0
    dL = 2 * m - eps
    assert bool(dL % 2) == odd
    return (next_b, next_r, next_sign), (d, s, dL), (sign, sign * d, delta, 2 * m * delta)


def tail_reversor(state, rho, tau):
    Y, X = state
    m = floor(tau + rho * X + Y / 2)
    return Y + 2 * (tau + rho * X - m), -X + 2 * (m - tau) / rho


def other_reversor(state, u):
    Y, X = state
    next_Y = (Y - 2 * X - u) % 2
    return next_Y, X + next_Y - Y


def tail_step(state, parameters):
    rho, tau, u = parameters
    return other_reversor(tail_reversor(state, rho, tau), u)


def find_periodic_example():
    params = Q(1, 2), Q(1, 4), Q(1, 4)
    for b, r in product(range(-12, 0), range(-24, 16)):
        start = Q(b, 8), Q(r, 8), 1
        state = start
        H = [0, 0, 0, 0]
        word = []
        states = [start]
        for _ in range(12):
            step = fan_step(state, params)
            if step is None:
                break
            state, block, increment = step
            states.append(state)
            word.append(block)
            H = [a + b for a, b in zip(H, increment)]
            if state == start:
                if not any(H):
                    return params, states, word
                break
    return None


def check_orientation(word, k, N0):
    signed_count = Counter()
    index = 0
    for cap_offset, start, offset in word:
        blocks = [(2, 1)] * (k + cap_offset) + [(start, N0 + offset)]
        for edge, length in blocks:
            signed_count[0] += (-1) ** index
            index += 1
            for _ in range(length):
                signed_count[edge] += (-1) ** index
                index += 1
                edge = 3 - edge
    assert index % 2 == 0 and not any(signed_count.values())


def check_glider(params, start, period, drift):
    rho, tau, u = params
    Y, X = start
    for _ in range(period):
        assert 0 < Y < 2 and (tau + rho * X + Y / 2) % 1
        assert (tau + rho * X) % 1
        Y, X = tail_step((Y, X), params)
    assert (Y, X) == (start[0], start[1] + drift)
    partner = tail_reversor(start, rho, tau)
    state = partner
    for _ in range(period):
        state = tail_step(state, params)
    assert state == (partner[0], partner[1] - drift)
    return partner


def count_cycles(p, q, a, b, denominator):
    """Enumerate the offset rational lattice by scaled integer involutions."""
    M = p * q * denominator
    size = 2 * M * M
    image = [0] * size
    drift = [0] * size
    reversor = [0] * size
    for j in range(2 * M):
        for l in range(M):
            index = j * M + l
            phase = a * p * q + p * l
            m = (2 * phase + j) // (2 * M)
            j_i = j + 2 * (phase - m * M)
            l_i = -l + 2 * q * (m * denominator - a)
            reversor[index] = j_i * M + l_i % M
            j_next = (j_i - 2 * q * l_i - b * p * q) % (2 * M)
            l_next = l_i + (j_next - j_i) // q
            assert (j_next - j_i) % q == 0
            image[index] = j_next * M + l_next % M
            drift[index] = l_next - l
    owners = [-1] * size
    cycles = []
    for index in range(size):
        if owners[index] >= 0:
            continue
        current = index
        length = displacement = 0
        while owners[current] < 0:
            owners[current] = len(cycles)
            length += 1
            displacement += drift[current]
            current = image[current]
        assert current == index and displacement % M == 0
        cycles.append((index, length, displacement))
    for index, length, displacement in cycles:
        _, partner_length, partner_displacement = cycles[owners[reversor[index]]]
        assert partner_length == length and partner_displacement == -displacement
    gliders = sum(displacement != 0 for _, _, displacement in cycles)
    return size, len(cycles), gliders


def audit_input_roster():
    slopes = [(1, 2), (1, 3), (2, 3), (1, 4), (3, 4), (1, 5), (2, 5), (3, 5)]
    general = [(1, 2, 2), (1, 3, 2), (1, 1, 3), (1, 2, 3), (2, 3, 3), (2, 4, 3)]
    roster = [(p, q, a, b, d) for p, q in slopes for a, b, d in general]
    roster += [
        (p, q, a, s * d - a, d)
        for p, q in slopes
        for d in (4, 5, 7)
        for a in range(1, d)
        for s in (1, 2)
        if 2 * (p * q * d) ** 2 <= 25000
    ]
    per_triple = {}
    rosters_with_gliders = 0
    for record in roster:
        p, q, a, b, d = record
        key = Q(p, q), Q(a, d), Q(b, d)
        has_glider = count_cycles(*record)[2] > 0
        rosters_with_gliders += has_glider
        per_triple.setdefault(key, set()).add(has_glider)
    assert len(roster) == 256 and rosters_with_gliders == 43
    return (
        len(roster), rosters_with_gliders, len(per_triple),
        sum(True in results for results in per_triple.values()),
        [str(key) for key, results in per_triple.items() if len(results) > 1],
    )


def radical_inverse(n, base):
    out = Q(0)
    denominator = base
    while n:
        n, digit = divmod(n, base)
        out += Q(digit, denominator)
        denominator *= base
    return out


def halton_point(index):
    n = index + 1
    rho, tau, half_u = (Q(1, 50) + Q(24, 25) * radical_inverse(n, base) for base in (2, 3, 5))
    return rho, tau, 2 * half_u


def itinerary_width(parameters, itinerary):
    """Solve b,r periodicity along fixed strict branches and return b-interval width."""
    rho, tau, u = parameters
    sign = 1
    r = 0
    vertical_shift = 0
    H = [0, 0, 0, 0]
    frames = []
    for d, s, ell in itinerary:
        delta = sign if s == 2 else -sign
        shift = 3 - 2 * s if ell % 2 else 0
        last_ab = (s == 2) == bool(ell % 2)
        next_sign = delta if last_ab else -delta
        ra = r - 2 * sign * (d - tau) / rho
        next_r = ra + delta * (ell + shift - u)
        frames.append((vertical_shift, r, ra, next_r, sign, delta, last_ab))
        vertical_shift += ra + next_r
        r = next_r
        H = [old + inc for old, inc in zip(H, (sign, sign * d, delta, delta * (ell + shift)))]
        sign = next_sign
    assert not any(H) and r == 0 and sign == 1
    r0 = -vertical_shift / (2 * len(itinerary))
    low = high = None

    def positive(a, b):
        nonlocal low, high
        if a > 0:
            bound = -b / a
            low = bound if low is None else max(low, bound)
        else:
            assert a < 0
            bound = -b / a
            high = bound if high is None else min(high, bound)

    for i, ((d, _, _), frame) in enumerate(zip(itinerary, frames)):
        b, r, ra, r_out, sign, delta, last_ab = frame
        b += 2 * i * r0
        r += r0
        ra += r0
        r_out += r0
        a = b + ra
        b_out = a + r_out
        Y0 = 1 + sign * ((1 + rho) * b - rho * r)
        Y1 = sign * (1 + rho)
        eta0 = tau + rho * sign * r + Y0 / 2 - d
        eta1 = Y1 / 2
        h = -delta if last_ab else delta
        endpoint0 = delta * (b_out + rho * a)
        endpoint1 = delta * (1 + rho)
        positive(-sign, -sign * b)
        positive(Y1, Y0)
        positive(-Y1, 2 - Y0)
        positive(eta1, eta0)
        positive(-eta1, 1 - eta0)
        positive(delta, delta * a)
        positive(h, h * b_out)
        positive(endpoint1, 1 + endpoint0)
        positive(-endpoint1, 1 - endpoint0)
    assert low is not None and high is not None
    width = high - low
    if width > 0:
        start = state = (low + high) / 2, r0, 1
        for expected in itinerary:
            state, block, _ = fan_step(state, parameters)
            assert block == tuple(expected)
        assert state == start
    return width


def check_cap_return():
    rho, tau, u = Q(1, 2), Q(1, 4), Q(1, 2)
    states = (
        (Q(-23, 12), Q(-13, 2), 1),
        (Q(-17, 12), Q(-6), 1),
        (Q(1, 12), Q(-3, 2), -1),
        (Q(-17, 12), Q(-3), 1),
    )
    word = ((-3, 2, -11), (-2, 2, -4), (1, 1, -4), (-2, 2, -11))
    balance = [0, 0, 0, 0]
    for index, (state, leg) in enumerate(zip(states, word)):
        end, found, increment = fan_step(state, (rho, tau, u))
        assert end == states[(index + 1) % len(states)] and found == leg
        if index % 2 == 0:
            _, angle, sign = state
            assert angle == sign * (leg[0] - tau) / rho
        balance = [left + right for left, right in zip(balance, increment)]
    assert len(set(states)) == 4 and balance == [2, -8, 4, -32]
    return balance


def check_halton_atlas():
    path = Path(__file__).resolve().with_name("halton_words.json")
    atlas = json.loads(path.read_text(encoding="utf-8"))
    words = atlas["words"]
    later = atlas["later_indices"]
    assert len(words) == 200
    minimum = None
    missing = []
    for index, word in enumerate(words):
        if word is None:
            missing.append(index)
            continue
        width = itinerary_width(halton_point(index), word)
        assert width > 0, (index, width)
        minimum = width if minimum is None else min(width, minimum)
    assert missing == [1, 87, 88, 91, 178]
    assert len(set(later)) == len(later) == 5
    assert all(0 <= index < len(words) and words[index] is not None for index in later)
    lengths = [len(words[index]) for index in later]
    assert min(lengths) == 54 and max(lengths) == 516
    count = len(words) - len(missing)
    assert count - len(later) == 190
    return count, minimum, dict(zip(later, lengths))


def main():
    example = find_periodic_example()
    assert example is not None
    params, states, word = example
    for k in range(3, 10):
        check_orientation(word, k, 4 * (k + 1))
    print("Limit example:", params, states, word)

    resonant_params = Q(1, 2), Q(1, 4), Q(1)
    resonant_start = Q(-11, 8), Q(-5, 2), 1
    resonant_step = fan_step(resonant_start, resonant_params)
    assert resonant_step == (resonant_start, (-1, 2, -3), (1, -1, 1, -4))
    print("Regular fixed point with nonzero integer rotation vector:", resonant_step)

    # The audited grid point (jY, kr)=(2, 0), with L_Y=6, lies on a switching
    # seam later in its cycle. A positive offset removes every seam exactly.
    params = Q(1, 2), Q(1, 3), Q(1, 3)
    start = Q(1, 3) + Q(1, 100), Q(-100)
    print("Glider partner:", check_glider(params, start, 4, 4))
    rho, tau, u = params
    shifted = tail_step(start, params)
    I_shifted = tail_reversor(shifted, rho, tau)
    shift_drift = shifted[1] - start[1]
    reverse_drift = tail_step(I_shifted, params)[1] - I_shifted[1]
    assert shift_drift != -reverse_drift
    print("One-step drifts over paired edges:", shift_drift, reverse_drift)
    print("Tail lattice inputs, with gliders; distinct triples, with gliders:", audit_input_roster())
    print("Period-four cap-to-cap rotation balance:", check_cap_return())
    count, minimum, additions = check_halton_atlas()
    print(f"Halton sample: {count}/200 exact positive widths. Smallest width: {minimum}")
    print("Additional Halton certificates (index: number of legs):", additions)


if __name__ == "__main__":
    main()
