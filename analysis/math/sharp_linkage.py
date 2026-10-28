"""Exact sharp bounds for anonymous cross-day matchings and finite controls."""

import argparse
from collections import Counter
import csv
from fractions import Fraction
from functools import cache
from itertools import combinations, product
import json
from math import comb
from pathlib import Path
from time import perf_counter
import tracemalloc


def choose(n, k):
    return comb(n, k) if 0 <= k <= n else 0


@cache
def conditional_probability(size, left, right, matches):
    """Inclusion-exclusion for a set of disjoint matched pairs."""
    avoid = sum(
        (-1) ** j * choose(matches, j) * choose(size - j, left - j)
        * choose(size - j, right - j)
        for j in range(min(matches, left, right) + 1)
    )
    return 1 - Fraction(avoid, choose(size, left) * choose(size, right))


def allocations(depth):
    quota, odd = divmod(depth, 2)
    return [(quota, quota + odd, Fraction(1, 2)), (quota + odd, quota, Fraction(1, 2))] if odd else [(quota, quota, Fraction(1))]


@cache
def quota_probability(size, depth, matches):
    return sum(weight * conditional_probability(size, left, right, matches)
               for left, right, weight in allocations(depth))


def extremizers(centers, size, matches):
    packed = [[0] * centers for _ in range(centers)]
    blocks, tail = divmod(matches, size)
    for i in range(blocks):
        packed[i][i] = size
    if tail:
        packed[blocks][blocks] = tail

    base, remainder = divmod(matches, centers**2)
    balanced = [[base] * centers for _ in range(centers)]
    for index in range(remainder):
        diagonal, i = divmod(index, centers)
        balanced[i][(i + diagonal) % centers] += 1
    return packed, balanced


def pooled_probability(centers, size, matches, depth):
    cells = 2 * centers * size
    avoid = sum(2**selected * choose(matches, selected) * choose(cells - 2*matches, depth - selected)
                for selected in range(min(matches, depth) + 1))
    return 1 - Fraction(avoid, choose(cells, depth))


@cache
def matrix_probability(histogram, centers, size, depth):
    return sum(count * quota_probability(size, depth, matches) for matches, count in histogram) / centers**2


def histogram(matrix):
    return tuple(sorted(Counter(value for row in matrix for value in row).items()))


def valid(matrix, size, matches):
    return sum(map(sum, matrix)) == matches and all(
        sum(group) <= size for group in [*matrix, *zip(*matrix)]
    )


def moment_alternatives(centers, size, matches, depth):
    """Equal-information bounds using only class assumptions and t, s, C."""
    packed, balanced = extremizers(centers, size, matches)
    choose_two_packed = sum(choose(value, 2) for row in packed for value in row)
    balanced_hist = histogram(balanced)
    mean = Fraction(0)
    bonferroni = second_moment = discrete_second = count_only = hunter = Fraction(0)
    for a, b, weight in allocations(depth):
        p = Fraction(a*b, size**2)
        q = Fraction(choose(a, 2)*choose(b, 2), choose(size, 2)**2) if size > 1 else Fraction(0)
        mu = matches * p / centers**2
        intersection_sum_upper = choose_two_packed * q / centers**2
        mean += weight*mu
        count_only += weight * mu / (a*b) if a*b else 0
        bonferroni += weight * max(Fraction(0), mu - intersection_sum_upper)
        second_upper = mu + 2*intersection_sum_upper
        second_moment += weight * (mu**2 / second_upper if mu else 0)
        integer_ratio = second_upper//mu if mu else 1
        discrete_second += weight * (((2*integer_ratio+1)*mu-second_upper) / (integer_ratio*(integer_ratio+1)))
        hunter += weight * sum(multiplicity * min(Fraction(1), r*p - max(0, r-1)*q)
                               for r, multiplicity in balanced_hist) / centers**2
    return {"mean_pairs": mean, "count_lower": count_only, "union_upper": min(Fraction(1), mean),
            "bonferroni_lower": bonferroni, "second_moment_lower": second_moment, "discrete_second_lower": discrete_second,
            "hunter_upper": hunter}


def compatible_matrix_controls():
    """Enumerate complete feasible spaces of labelled integer matrices."""
    controls = ((1, 1), (1, 4), (2, 1), (2, 2), (2, 3), (2, 4), (2, 5), (3, 1), (3, 2))
    results = []
    for centers, size in controls:
        extrema = {}
        feasible = 0
        for values in product(range(size+1), repeat=centers**2):
            matrix = [values[start:start+centers] for start in range(0, len(values), centers)]
            matches = sum(values)
            if not valid(matrix, size, matches):
                continue
            feasible += 1
            signature = histogram(matrix)
            for depth in range(0, 2*size+1):
                probability = matrix_probability(signature, centers, size, depth)
                key = (matches, depth)
                lo, hi = extrema.get(key, (probability, probability))
                extrema[key] = (min(lo, probability), max(hi, probability))
        for (matches, depth), empirical in extrema.items():
            layouts = extremizers(centers, size, matches)
            assert all(valid(layout, size, matches) for layout in layouts)
            claimed = tuple(matrix_probability(histogram(layout), centers, size, depth) for layout in layouts)
            assert claimed == empirical, (centers, size, matches, depth, claimed, empirical)
            comp = moment_alternatives(centers, size, matches, depth)
            assert comp['count_lower'] <= claimed[0]
            assert max(comp['bonferroni_lower'], comp['second_moment_lower']) <= comp['discrete_second_lower'] <= claimed[0]
            assert claimed[1] <= comp['hunter_upper'] <= comp['union_upper']
        results.append({"centers_per_day": centers, "cells_per_center": size,
                        "feasible_linkage_matrices": feasible, "endpoints_checked": 2 * len(extrema)})
    return results


def cells_from_matrix(matrix, size):
    """Give each edge two cells with the same anonymous label, then pad with uniques."""
    centers = len(matrix)
    day_one = [[] for _ in range(centers)]
    day_two = [[] for _ in range(centers)]
    label = 0
    for i, row in enumerate(matrix):
        for j, count in enumerate(row):
            for _ in range(count):
                day_one[i].append(label)
                day_two[j].append(label)
                label += 1
    for block in day_one + day_two:
        while len(block) < size:
            block.append(label)
            label += 1
    return day_one, day_two


def brute_split(day_one, day_two, depth):
    probability = Fraction(0)
    outcome_count = 0
    low, odd = divmod(depth, 2)
    choices = [(low, depth-low)] if not odd else [(low, depth-low), (depth-low, low)]
    for a, b in choices:
        hits = trials = 0
        for left, right in product(day_one, day_two):
            for first in combinations(left, a):
                for second in combinations(right, b):
                    trials += 1
                    hits += bool(set(first).intersection(second))
        probability += Fraction(hits, trials * len(choices))
        outcome_count += trials
    return probability, outcome_count


def brute_subset_controls():
    subset_outcomes = 0
    layouts_checked = 0
    for centers, size in [(2, 2), (2, 3), (3, 2)]:
        for matches in range(centers * size + 1):
            for matrix in extremizers(centers, size, matches):
                first, second = cells_from_matrix(matrix, size)
                signature = histogram(matrix)
                pool = [cell for block in first + second for cell in block]
                assert Counter(Counter(pool).values()) == Counter({2: matches, 1: len(pool)-2*matches})
                for depth in range(2*size + 1):
                    empirical, outcomes = brute_split(first, second, depth)
                    subset_outcomes += outcomes
                    assert empirical == matrix_probability(signature, centers, size, depth)
                    pool_hits = sum(len(set(subset)) != depth for subset in combinations(pool, depth))
                    subset_outcomes += choose(len(pool), depth)
                    assert Fraction(pool_hits, choose(len(pool), depth)) == pooled_probability(centers, size, matches, depth)
                layouts_checked += 1
    return {"layouts_checked": layouts_checked, "subset_and_design_outcomes": subset_outcomes}


def rows():
    scenarios = [(4, 10, 40), (4, 10, 16), (4, 10, 8), (4, 10, 1), (4, 10, 0),
                 (8, 10, 80), (20, 10, 200), (4, 20, 80)]
    for centers, size, matches in scenarios:
        packed, spread = extremizers(centers, size, matches)
        for depth in range(1, min(20, 2*size)+1):
            lower = matrix_probability(histogram(packed), centers, size, depth)
            upper = matrix_probability(histogram(spread), centers, size, depth)
            pooled = pooled_probability(centers, size, matches, depth)
            baseline = moment_alternatives(centers, size, matches, depth)
            comparable = baseline['discrete_second_lower']
            assert comparable <= lower <= upper <= baseline['hunter_upper']
            yield {"centers_per_day": centers, "cells_per_center": size, "cross_matches": matches, "depth": depth,
                   "pooled": pooled, "sharp_lower": lower, "sharp_upper": upper, "sharp_width": upper-lower,
                   "strong_comparator_width": baseline['hunter_upper']-comparable,
                   "width_reduction": baseline['hunter_upper']-comparable-(upper-lower),
                   "lower_optimization_gap": Fraction(0), "upper_optimization_gap": Fraction(0),
                   "rank_reversal_possible": lower < pooled < upper, **baseline}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    output = parser.parse_args().output
    output.mkdir(exist_ok=True, parents=True)
    start = perf_counter()
    tracemalloc.start()
    matrices = compatible_matrix_controls()
    subsets = brute_subset_controls()
    evidence = list(rows())
    elapsed = perf_counter()-start
    _, peak_bytes = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    records = []
    for row in evidence:
        record = {}
        for key, value in row.items():
            record[key] = str(value)
            if isinstance(value, Fraction):
                record[key+"_decimal"] = float(value)
        records.append(record)
    with (output / 'sharp_linkage_depth.csv').open('w', encoding='utf-8', newline='') as csv_file:
        writer = csv.DictWriter(csv_file, records[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(records)
    examples = [record for record in records if record['centers_per_day'] == '4'
                and record['cells_per_center'] == '10' and record['cross_matches'] == '40'
                and record['depth'] in ('2', '8', '12', '20')]
    receipt = {"matrix_controls": matrices, "subset_controls": subsets, "table_rows": len(records),
               "headline_examples": examples, "seconds_with_tracemalloc": elapsed, "traced_peak_bytes": peak_bytes}
    (output / 'sharp_linkage_receipt.json').write_text(json.dumps(receipt, indent=2) + '\n', encoding='utf-8')
    print(json.dumps(receipt, indent=2))


if __name__ == '__main__':
    main()
