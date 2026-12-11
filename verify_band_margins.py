#!/usr/bin/env python3
"""
verify_band_margins.py
======================
Exact rational verification of the infinite-tail band and exceptional-line margins
(h >= 151, 3h < d < 200h) and Theorem 2 short-distance counts (1 <= d <= 3h) for:
  - Theorem 1 (OEIS A400044 / Conjecture 6 & arXiv:2605.14229 Problem 4a):
      g_0(n) = A006463(n) = L(n + 1) - 2n  for all n >= 2
  - Theorem 2 (arXiv:2605.14229 Problem 4b):
      G(g_0(n) - 1, g_0(n) - 1 + n) = g_0(n) + 2n - 2  for all n >= 3

Supports two modes with zero third-party dependencies:
  1. Standalone first-principles replay (default):
       python3 verify_band_margins.py
     Compiles the exact AW schedule row/point event tables from scratch (matching
     Ariel Williams's middle_events.py, doi:10.5281/zenodo.24362078) and evaluates
     exact fractions.Fraction upper bounds across all 1,576 odd + 1,576 even bands
     and all 6 exceptional lines, plus verifies the Theorem 2 short-distance
     analytic counts (1 <= d <= 3h) across k = 5..60.

  2. Direct verification against Williams's MIDDLE_CERTIFICATE.json:
       python3 verify_band_margins.py --certificate path/to/MIDDLE_CERTIFICATE.json
     Additionally reads MIDDLE_CERTIFICATE.json from doi:10.5281/zenodo.24362078,
     cross-checks every single band's upper bound and budget against the
     first-principles replay, and verifies minimum rational margin 22/453 (band 48)
     for Theorem 1 and 19/453 (band 48) for Theorem 2.
"""

from __future__ import annotations

import argparse
import json
import math
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from itertools import accumulate, product

MAX_RUN = 199
FIRST_HEIGHT = 151
P = Fraction(1, FIRST_HEIGHT)
FIRST_BAND, LAST_BAND = 24, 1599
Affine = tuple[int, int, int, int]


@dataclass(frozen=True)
class RowEvent:
    coefficients: Affine
    minimum_row: int
    index_trim: int | None = None
    maximum_row_offset: int = 0


@dataclass(frozen=True)
class PointEvent:
    slope: int
    constant: int
    weight_h: int
    weight_constant: int


def _sum(x: Affine, y: Affine) -> Affine:
    return (x[0] + y[0], x[1] + y[1], x[2] + y[2], x[3] + y[3])


def _difference(x: Affine, y: Affine) -> Affine:
    return (x[0] - y[0], x[1] - y[1], x[2] - y[2], x[3] - y[3])


def _block_sum(eta: int, count: int) -> Affine:
    return (4 * count, 2 * count, 0, (4 + eta) * count)


def _phase(eta: int, phase: int, row_factor: int = 0, index_factor: int = 0, offset: int = 0) -> Affine:
    if phase == 0:
        return (0, 0, 0, 0)
    if phase == 1:
        return (1, 1, 0, 1)
    return (phase, phase - 1 - row_factor, -index_factor, phase + eta - 1 - offset)


def _prefix(eta: int, length: int) -> Affine:
    blocks, phase = divmod(length, 4)
    return _sum(_block_sum(eta, blocks), _phase(eta, phase, offset=blocks))


def _ordinary_suffix(eta: int, length: int) -> Affine:
    last, last_phase = divmod(-eta, 4)
    first, first_phase = divmod(-eta - length, 4)
    ends = _phase(eta, last_phase, row_factor=1, offset=last)
    starts = _phase(eta, first_phase, row_factor=1, offset=first)
    return _sum(_block_sum(eta, last - first), _difference(ends, starts))


def _row_prefix(eta: int, length: int) -> Affine:
    if eta:
        return _prefix(eta, length)
    return _sum((1, 0, 0, 1), _prefix(eta, length - 1))


def _fixed_suffix(eta: int, points: Counter, max_gaps: int) -> None:
    owners: list[int] = []
    offsets: list[int] = []
    for a in range(52, 0, -1):
        row = [] if eta else [1]
        for b in range(1, a + 1):
            row.extend((1 + a, 1 + eta - b, 1 + a))
            if not (eta and b == a):
                row.append(1 + b)
        owners.extend([a] * len(row))
        offsets.extend(row)
    if not eta:
        owners.append(0)
        offsets.append(1)
    first_tail_gap = len(owners)
    offsets.extend([1 + eta] * max_gaps)
    owners.extend([-1] * max_gaps)
    sums = [0]
    for value in offsets:
        sums.append(sums[-1] + value)
    for start in range(first_tail_gap):
        source = owners[start]
        for length in range(1, max_gaps + 1):
            end = start + length
            target = owners[end - 1]
            if target > 0 and target >= source - 1:
                continue
            tail_length = max(0, end - first_tail_gap)
            points[length + tail_length, sums[end] - sums[start]] += 1


@cache
def compile_events(parity: str, max_gaps: int = MAX_RUN):
    """Compile exact AW schedule row and point event multiplicities (Williams 2026)."""
    eta = int(parity == "even")
    upper = eta - 1
    rows: Counter = Counter()
    points: Counter = Counter()
    for length in range(1, max_gaps + 1):
        for start in range(4):
            step, end = divmod(start + length, 4)
            change = _difference(
                _phase(eta, end, index_factor=1, offset=step),
                _phase(eta, start, index_factor=1),
            )
            distance = _sum(_block_sum(eta, step), change)
            trim = (eta + start + length + 3) // 4
            rows[RowEvent(distance, max(1, trim), trim, upper)] += 1
        if not eta:
            minimum = max(1, (length - 1 + 3) // 4)
            rows[RowEvent(_row_prefix(0, length), minimum, None, upper)] += 1
        for left in range(1, length):
            right = length - left
            next_minimum = max(2, 1 + (right + 2 * eta - 1 + 3) // 4)
            h_coef, a_coef, _, const = _row_prefix(eta, right)
            prefix = (h_coef, a_coef, 0, const - a_coef)
            distance = _sum(_ordinary_suffix(eta, left), prefix)
            minimum = max(next_minimum, (left + eta + 3) // 4)
            rows[RowEvent(distance, minimum, None, upper)] += 1
            if not eta and left % 4 == 1:
                a = (left - 1) // 4
                if a >= next_minimum:
                    complete = _sum(_row_prefix(0, left), prefix)
                    points[complete[0], complete[1] * a + complete[3]] += 1
    _fixed_suffix(eta, points, max_gaps)
    closed = Counter(
        {PointEvent(slope, const, 0, 1): count for (slope, const), count in points.items()}
    )
    for length in range(1, max_gaps + 1):
        closed[PointEvent(2 * length, (1 + eta) * length, 2, 1 + eta - length)] += 1
    return rows, closed


def _bands(lower: Fraction, upper: Fraction):
    return range(max(FIRST_BAND, math.ceil(8 * lower) - 1), min(LAST_BAND, math.floor(8 * upper)) + 1)


def _rectangle(band: int):
    return list(product((Fraction(band, 8), Fraction(band + 1, 8)), (Fraction(0), P)))


def _support(event: RowEvent):
    A, B, C, E = event.coefficients
    return (
        min(A, A + B, A + B + C) + min(0, E * P),
        max(A, A + B, A + B + C) + max(0, E * P),
    )


def _bounds_at_vertices(event: RowEvent, vertices):
    A, B, C, E = event.coefficients
    residual = [u - A - E * p for u, p in vertices]
    ps = [p for _, p in vertices]
    lower = [[event.minimum_row * p for p in ps]]
    upper = [[1 + event.maximum_row_offset * p for p in ps]]
    guards = []
    trim = event.index_trim
    if C == 0:
        xs = [value / B for value in residual]
        guards.extend(([x - lo for x, lo in zip(xs, lower[0])], [hi - x for hi, x in zip(upper[0], xs)]))
        weights = [ps] if trim is None else [[x + (1 - trim) * p for x, p in zip(xs, ps)]]
    else:
        conditions = (
            (C * B, [C * v for v in residual]),
            (-1 - C * B, [-C * v - trim * p for v, p in zip(residual, ps)]),
        )
        for coeff, vals in conditions:
            if coeff == 0:
                guards.append(vals)
            else:
                (upper if coeff > 0 else lower).append([v / coeff for v in vals])
        weights = [[hi - lo + p for hi, lo, p in zip(right, left, ps)] for right, left in product(upper, lower)]
    if len(vertices) == 4:
        return Fraction(0) if any(max(g) < 0 for g in guards) else max(Fraction(0), min(map(max, weights)))
    first, last = Fraction(0), Fraction(1)
    for v, w in guards:
        if v < w:
            first = max(first, -v / (w - v))
        elif v > w:
            last = min(last, -v / (w - v))
        elif v < 0:
            return Fraction(0)
    if last <= 0 or first > last:
        return Fraction(0)
    return max(Fraction(0), min(max(v + (w - v) * first, v + (w - v) * last) for v, w in weights))


def compute_schedule_margins(parity: str):
    """Return per-band upper bounds, budgets, and exceptional-line margins for a parity."""
    rows, points = compile_events(parity)
    ordinary = {}
    lines = defaultdict(lambda: [0, 0])
    for event, n in rows.items():
        A, B, C, E = event.coefficients
        if B or C:
            ordinary[event] = n
        else:
            wt = lines[A, E]
            wt[0] += n
            wt[1] += n * (1 + event.maximum_row_offset - event.minimum_row)
    for point, n in points.items():
        wt = lines[point.slope, point.constant]
        wt[0] += n * point.weight_h
        wt[1] += n * point.weight_constant
    heavy = {(s, c) for (s, c), (t, _) in lines.items() if t and 3 <= s <= 8}

    changes = [0] * (LAST_BAND + 2)
    totals = [Fraction(0)] * (LAST_BAND + 1)
    verts = {j: _rectangle(j) for j in range(FIRST_BAND, LAST_BAND + 1)}
    for event, n in ordinary.items():
        A, B, C, E = event.coefficients
        lo, hi = _support(event)
        if C == 0 and event.index_trim is None:
            ends = [(A, B * event.minimum_row + E), (A + B, B * event.maximum_row_offset + E)]
            left, right = ends if B > 0 else reversed(ends)
            lo = max(lo, left[0] + min(0, left[1] * P))
            hi = min(hi, right[0] + max(0, right[1] * P))
            idx = _bands(lo, hi)
            if idx:
                changes[idx.start] += n
                changes[idx.stop] -= n
        else:
            for j in _bands(lo, hi):
                totals[j] += n * _bounds_at_vertices(event, verts[j])
    for j, n in enumerate(accumulate(changes[: LAST_BAND + 1])):
        totals[j] += n * P
    all_pts = [Fraction(0)] * (LAST_BAND + 1)
    singles = defaultdict(list)
    for (s, c), (t, w) in lines.items():
        if (s, c) in heavy:
            continue
        if t == 0:
            singles[s].append((c, w))
        else:
            for j in _bands(min(s, s + c * P), max(s, s + c * P)):
                all_pts[j] += t + max(0, w * P)
    for s, evs in singles.items():
        lo = s + min(0, min(c for c, _ in evs) * P)
        hi = s + max(0, max(c for c, _ in evs) * P)
        for j in _bands(lo, hi):
            all_pts[j] += max(0, max(w for _, w in evs)) * P

    band_table = {}
    for j in range(FIRST_BAND, LAST_BAND + 1):
        upper = totals[j] + all_pts[j]
        budget = Fraction(j, 8) - P
        e_pad = Fraction(j + 1, 4) * P
        m1 = budget - upper - e_pad
        m2 = m1 - P
        band_table[j] = (upper, budget, m1, m2)

    line_table = {}
    for s, c in sorted(heavy):
        v_line = [(Fraction(s), Fraction(0)), (s + c * P, P)]
        t, w = lines[s, c]
        upper = t + max(w * P, 0) + sum(n * _bounds_at_vertices(ev, v_line) for ev, n in ordinary.items())
        budget = s + min(Fraction(0), (c - 1) * P)
        u_max = s + max(Fraction(0), c * P)
        m1 = budget - upper - 2 * u_max * P
        m2 = m1 - P
        line_table[(s, c)] = (upper, budget, m1, m2)

    return band_table, line_table


def aw_core(kp1: int) -> list[int]:
    eta = 1 if (kp1 % 2 == 0) else 0
    h = (kp1 - 1) // 2 if (kp1 % 2 == 1) else (kp1 - 2) // 2
    H_val, R = h + 1, h - 1 + eta
    w: list[int] = []
    for a in range(R, 0, -1):
        Ga = H_val + a
        if eta == 0:
            w.append(H_val)
            for b in range(1, a + 1):
                w.extend([Ga, H_val + eta - b, Ga, H_val + b])
        else:
            for b in range(1, a):
                w.extend([Ga, H_val + eta - b, Ga, H_val + b])
            w.extend([Ga, H_val + eta - a, Ga])
    if eta == 0:
        w.append(H_val)
    return w


def verify_short_distances_thm2(max_k: int = 60) -> None:
    """Verify the exact Theorem 2 short-distance counts (1 <= d <= max(K, 3h)) across k = 5..max_k."""
    checked = 0
    for k in range(5, max_k + 1):
        K = k + 1
        h = (K - 1) // 2 if (K % 2 == 1) else (K - 2) // 2
        H = [k]
        for g in aw_core(K):
            H.append(H[-1] + g)
        max_d = max(K, 3 * h)
        H_set = set(H)
        r_base = {d: sum(1 for x in H if (x + d) in H_set) for d in range(1, max_d + 1)}
        for t in range(k):
            if t > 0:
                h_new = H[-1] + K
                for d in range(1, max_d + 1):
                    if (h_new - d) in H_set:
                        r_base[d] += 1
                H.append(h_new)
                H_set.add(h_new)
            e1 = k if t <= k - 2 else K
            M = H[-1] + e1
            is_L = (K % 2 == 1) or (t == 0)
            x_star = (K - 2) if is_L else (H[-1] + 2)
            for d in range(1, min(M, max_d) + 1):
                r_H = r_base[d]
                E_H = sum(1 for x in H[:6] if x < d) + sum(1 for x in H[-6:] if x > M - d)
                rho = (1 if (x_star + d) in H_set else 0) + (1 if (x_star - d) in H_set else 0)
                ind = (1 if x_star < d else 0) + (1 if x_star > M - d else 0)
                assert r_H + E_H + rho + ind <= d, f"Failed at k={k}, t={t}, d={d}"
                if 1 <= d <= K - 1:
                    assert E_H == 0 and r_H == (0 if d == 1 else d - 1) and rho + ind <= 1
                elif d == K:
                    assert r_H + E_H == t + 2 - (1 if t == K - 2 else 0)
                    assert rho + ind == (2 if (is_L and K % 2 == 0) else 1)
                elif K + 1 <= d <= 3 * h:
                    assert E_H == 2 and ind == 1 and rho <= 1
                    if K % 2 == 0 and d == K + 1:
                        assert rho == 0
            checked += 1
    print(f"[1/2] Theorem 2 exact short-distance analytic counts (1 <= d <= 3h) verified across {checked} schedules (k = 5..{max_k}).")


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify rational band margins and short-distance counts for Theorems 1 & 2.")
    parser.add_argument(
        "--certificate",
        type=str,
        default=None,
        help="Optional path to Williams's MIDDLE_CERTIFICATE.json (doi:10.5281/zenodo.24362078) for direct cross-check.",
    )
    args = parser.parse_args()

    verify_short_distances_thm2(60)

    print("[2/2] Computing exact rational band & exceptional-line margins for h >= 151 (3h < d < 200h)...")
    mc_data = json.load(open(args.certificate, "r", encoding="utf-8")) if args.certificate else None

    for parity in ("odd", "even"):
        band_table, line_table = compute_schedule_margins(parity)
        min_m1 = min((vals[2], j) for j, vals in band_table.items())
        min_m2 = min((vals[3], j) for j, vals in band_table.items())
        assert min_m1 == (Fraction(22, 453), 48), f"Unexpected {parity} Theorem 1 min: {min_m1}"
        assert min_m2 == (Fraction(19, 453), 48), f"Unexpected {parity} Theorem 2 min: {min_m2}"

        if mc_data is not None:
            sched = mc_data["schedules"][parity]
            assert len(sched["bands"]) == len(band_table) == 1576
            for entry in sched["bands"]:
                j = entry["band"]
                up_mc = Fraction(entry["upper"])
                bud_mc = Fraction(entry["budget"])
                up_fp, bud_fp, m1, m2 = band_table[j]
                assert up_mc == up_fp and bud_mc == bud_fp, f"Band {j} mismatch against MIDDLE_CERTIFICATE.json"

        min_line1 = min((vals[2], sc) for sc, vals in line_table.items())
        min_line2 = min((vals[3], sc) for sc, vals in line_table.items())
        assert min_line1[0] > 0 and min_line2[0] > 0
        print(
            f"  PASS {parity:4s} schedule (1,576 bands + 3 exceptional lines): "
            f"min band margin Thm1 = {min_m1[0]} (j={min_m1[1]}), Thm2 = {min_m2[0]}; "
            f"min line margin Thm1 = {min_line1[0]} ({float(min_line1[0]):.4f}) at {min_line1[1]}, "
            f"Thm2 = {min_line2[0]} ({float(min_line2[0]):.4f})"
        )
        if mc_data is not None:
            print(f"       -> 1,576/1,576 bands matched MIDDLE_CERTIFICATE.json identically.")

    print("ALL RATIONAL BAND, EXCEPTIONAL-LINE, AND SHORT-DISTANCE CERTIFICATES PASSED 100%.")


if __name__ == "__main__":
    main()
