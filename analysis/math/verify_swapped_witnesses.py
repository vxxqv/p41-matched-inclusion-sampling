"""Check whole-block swap certificates by exact Euler-derivative coefficient recovery."""

import argparse
from collections import Counter, defaultdict
import csv
from fractions import Fraction
from functools import cache
from hashlib import sha256
import json
from math import comb
from pathlib import Path
from time import perf_counter


SPECTRA_HASH = '8b0b4ac5446a5de28d47f45b6e7ee52719c844f1b7dfae89aa802d14c2f576c0'


def frame_signature(blocks):
    counts = Counter()
    for block in blocks:
        for protein, genotypes in block:
            assert genotypes and len(set(g for g, _ in genotypes)) == len(genotypes)
            for genotype, quantity in genotypes:
                assert isinstance(protein, int) and protein >= 0
                assert isinstance(genotype, int) and genotype >= 0
                assert isinstance(quantity, int) and quantity > 0
                counts[protein, genotype] += quantity
    grouped = defaultdict(list)
    for (protein, _), quantity in counts.items():
        grouped[protein].append(quantity)
    return (counts.total(), len(grouped), len(counts),
            tuple(sorted(Counter(tuple(sorted(sizes)) for sizes in grouped.values()).items())))


def saved_signature(entry):
    patterns = Counter()
    for row in entry['patterns']:
        patterns[tuple(sorted(row['genotype_sizes']))] += row['protein_groups']
    return (entry['cell_count'], entry['protein_count'], entry['genotype_count'], tuple(sorted(patterns.items())))


def validate(snapshot, layout):
    assert len(layout) == 2
    for day, blocks in zip(('d15', 'd20'), layout):
        assert all(len({protein for protein, _ in block}) == len(block) for block in blocks)
        actual = Counter(frame_signature([block]) for block in blocks)
        expected = Counter(saved_signature(entry) for entry in snapshot['by_center'] if entry['day'] == day)
        assert actual == expected
        assert frame_signature(blocks) == saved_signature(next(entry for entry in snapshot['by_day'] if entry['day'] == day))
    assert frame_signature(layout[0] + layout[1]) == saved_signature(snapshot['pooled'])
    return sum(map(len, layout)) + 3


def block_profiles(left, right):
    answer = Counter()
    for p in left.keys() | right.keys():
        a, b = left.get(p, {}), right.get(p, {})
        pairs = tuple(sorted((a.get(g, 0), b.get(g, 0)) for g in a.keys() | b.keys()))
        answer[pairs] += 1
    return tuple(sorted(answer.items()))


def choose(n, k):
    return comb(n, k) if 0 <= k <= n else 0


@cache
def euler_log_factor(sizes, a, b):
    """Divide (x d/dx + y d/dy)F by F in the truncated coefficient ring."""
    factor = []
    for i in range(min(a, max(x for x, _ in sizes))+1):
        for j in range(min(b, max(y for _, y in sizes))+1):
            if i or j:
                coefficient = sum(choose(x, i) * choose(y, j) for x, y in sizes)
                if coefficient:
                    factor.append((i, j, coefficient))
    polynomial = {(i, j): c for i, j, c in factor}
    quotient = [[0] * (b+1) for _ in range(a+1)]
    nonzero = []
    for i in range(a+1):
        for j in range(b+1):
            coefficient = (i+j) * polynomial.get((i, j), 0) - sum(
                value * quotient[i-x][j-y] for x, y, value in factor if x <= i and y <= j
            )
            quotient[i][j] = coefficient
            if coefficient:
                nonzero.append((i, j, coefficient))
    return tuple(nonzero)


@cache
def clear_count(signature, a, b):
    logarithm = Counter()
    for sizes, multiplicity in signature:
        for x, y, value in euler_log_factor(sizes, a, b):
            logarithm[x, y] += multiplicity * value
    rows = [[] for _ in range(a+1)]
    for (x, y), value in sorted(logarithm.items()):
        if value:
            rows[x].append((y, value))
    clear = [[0] * (b+1) for _ in range(a+1)]
    clear[0][0] = 1
    for i in range(a+1):
        for j in range(b+1):
            if i == j == 0:
                continue
            weighted = 0
            for x in range(i+1):
                values = clear[i-x]
                for y, coefficient in rows[x]:
                    if y > j:
                        break
                    weighted += coefficient * values[j-y]
            count, remainder = divmod(weighted, i+j)
            assert remainder == 0 and count >= 0
            clear[i][j] = count
    return clear[a][b]


def allocate(depth, first, second):
    target = Fraction(depth*first, first+second)
    down = target.numerator // target.denominator
    remainder = target-down
    return [(down, depth-down, 1-remainder)] + (
        [(down+1, depth-down-1, remainder)] if remainder else []
    )


def split_risk(layout, allocations):
    decoded = [[(sum(n for _, block in center for _, n in block),
                 {p:dict(block) for p, block in center}) for center in day] for day in layout]
    first, second = decoded
    day_sizes = (sum(size for size, _ in first), sum(size for size, _ in second))
    clear = Fraction(0)
    for n, left in first:
        for m, right in second:
            profile = block_profiles(left, right)
            center_probability = Fraction(n*m, day_sizes[0]*day_sizes[1])
            for a, b, quota_probability in allocations:
                denominator = choose(n, a) * choose(m, b)
                count = clear_count(profile, a, b)
                assert 0 <= count <= denominator
                clear += center_probability * quota_probability * Fraction(count, denominator)
    return 1-clear, len(first)*len(second)*len(allocations)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--frozen', type=Path, required=True)
    cli.add_argument('--witnesses', type=Path, required=True)
    cli.add_argument('--output', type=Path, required=True)
    args = cli.parse_args()
    raw = (args.frozen / 'inputs/cohort_spectra.json').read_bytes()
    assert sha256(raw).hexdigest() == SPECTRA_HASH
    snapshot = json.loads(raw)
    days = sorted(snapshot['by_day'], key=lambda d: d['day'])
    quotas = allocate(20, *(entry['cell_count'] for entry in days))
    expected = list(csv.DictReader((args.witnesses / 'witnesses.csv').read_text(encoding='utf-8').splitlines()))
    records = []
    for row in expected:
        start = perf_counter()
        witness = (args.witnesses / row['layout_file']).read_bytes()
        layout = json.loads(witness)
        histograms = validate(snapshot, layout)
        risk, terms = split_risk(layout, quotas)
        assert risk == Fraction(row['risk_exact'])
        assert histograms == int(row['histograms_checked']) and terms == int(row['weighted_terms'])
        records.append({'layout_file': row['layout_file'], 'layout_sha256':sha256(witness).hexdigest(),
                        'histograms_checked': histograms, 'weighted_terms':terms, 'risk_exact':str(risk),
                        'risk_decimal':float(risk), 'wall_seconds':perf_counter()-start})
    low, high = sorted(Fraction(record['risk_exact']) for record in records)
    receipt = {'method': 'formal bivariate Euler logarithmic derivative, integer coefficient recovery',
               'spectrum_sha256': SPECTRA_HASH, 'quota': [(a,b,str(p)) for a,b,p in quotas],
               'witnesses': records, 'difference_exact':str(high-low), 'difference_decimal':float(high-low)}
    args.output.write_text(json.dumps(receipt, indent=2)+'\n', encoding='utf-8')
    print(json.dumps(receipt, indent=2))


if __name__ == '__main__':
    main()
