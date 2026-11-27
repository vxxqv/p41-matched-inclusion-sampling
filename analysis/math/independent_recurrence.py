"""Check P41 detection probabilities with an independent integer recurrence."""

import argparse
from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from hashlib import sha256
import importlib.util
from itertools import combinations
import json
from math import comb, expm1
from pathlib import Path
from statistics import median
import sys
from time import perf_counter
import tracemalloc


SPECTRA_HASH = '8b0b4ac5446a5de28d47f45b6e7ee52719c844f1b7dfae89aa802d14c2f576c0'


def choose(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def independent_risks(profile, maximum):
    derivative = [0] * maximum
    for row in profile['patterns']:
        sizes, multiplicity = row['genotype_sizes'], row['protein_groups']
        factor = [1] + [sum(choose(size, j) for size in sizes) for j in range(1, maximum + 1)]
        quotient = []
        for j in range(maximum):
            coefficient = (j+1)*factor[j+1] - sum(factor[k]*quotient[j-k] for k in range(1, j+1))
            quotient.append(coefficient)
            derivative[j] += multiplicity * coefficient
    no_event = [1]
    risks = [F(0)]
    for depth in range(1, maximum + 1):
        weighted = sum(derivative[j] * no_event[depth-1-j] for j in range(depth))
        result, remainder = divmod(weighted, depth)
        denominator = choose(profile['cell_count'], depth)
        assert not remainder and 0 <= result <= denominator
        no_event.append(result)
        risks.append(1-F(result, denominator))
    return risks


def graph_summary(profile):
    edges = wedges = active = 0
    for row in profile['patterns']:
        sizes, copies = row['genotype_sizes'], row['protein_groups']
        total = sum(sizes)
        active += copies if len(sizes) > 1 else 0
        edges += copies * (total**2 - sum(size**2 for size in sizes)) // 2
        wedges += copies * sum(size*choose(total-size, 2) for size in sizes)
    return profile['cell_count'], edges, wedges, active


def methods(summary, depth):
    n, edges, wedges, active = summary
    p2, p3, p4 = (F(choose(depth, order), choose(n, order)) if n >= order else F(0) for order in (2, 3, 4))
    mean = edges * p2
    intersection = wedges * p3 + (choose(edges, 2) - wedges) * p4
    second = mean + 2*intersection
    hunter = mean - (edges-active)*p3 - max(0, active-1)*p4
    ratio = second // mean if mean else 1
    return {'mean': mean, 'second': second, 'bonferroni': max(F(0), mean-intersection),
            'second_moment': mean**2/second if second else F(0),
            'discrete_second': ((2*ratio+1)*mean-second)/(ratio*(ratio+1)),
            'union': min(F(1), mean), 'hunter': min(F(1), hunter), 'poisson': -expm1(-float(mean))}


def synthetic_profile(cells):
    groups = defaultdict(Counter)
    for protein, genotype in cells:
        groups[protein][genotype] += 1
    signatures = Counter(tuple(sorted(row.values())) for row in groups.values())
    return {'cell_count': len(cells), 'protein_count': len(groups), 'genotype_count': sum(map(len, groups.values())),
            'patterns': [{'genotype_sizes': list(sizes), 'protein_groups': copies}
                         for sizes, copies in sorted(signatures.items())]}


def brute(cells, depth):
    edge_counts = []
    for subset in combinations(cells, depth):
        edge_counts.append(sum(a == b and x != y for (a, x), (b, y) in combinations(subset, 2)))
    n = len(edge_counts)
    return (n, F(sum(x > 0 for x in edge_counts), n),
            F(sum(edge_counts), n), F(sum(x*x for x in edge_counts), n))


def synthetic_controls(reference):
    fixtures = {
        'singleton': [[(0, 0)]],
        'zero': [[(0, 0)]*2, [(1, 0)]*3],
        'complete': [[(0, i) for i in range(5)]],
        'cross_center_only': [[(0, 0)]*4, [(0, 1)]*4],
        'one_active_center': [[(0, i) for i in range(4)], [(1, 0)]*4],
        'uneven_center_sizes': [[(0, 0), (0, 1), (1, 0)],
                                [(0, 0), (0, 2), (0, 2), (1, 0), (1, 1), (2, 0)]],
        'four_binary_labels': [[(i, j) for i in range(4) for j in range(2)]],
        'uneven_genotype_counts': [[(0, i) for i in (0, 0, 0, 0, 1, 1, 2, 3)]],
    }
    trials = comparisons = 0
    records = []
    for name, centers in fixtures.items():
        population = [cell for center in centers for cell in center]
        specs = [synthetic_profile(cells) for cells in [population, *centers]]
        for depth in range(len(population)+1):
            outcomes = []
            for cells, spec in zip([population, *centers], specs):
                if depth > len(cells):
                    continue
                n, risk, mean, second = brute(cells, depth)
                trials += n
                comparisons += 1
                old = reference.Profile.create(spec, depth)
                assert old.evaluate(depth)[0] == independent_risks(spec, depth)[depth] == risk
                other = methods(graph_summary(spec), depth)
                assert (mean, second) == (other['mean'], other['second'])
                assert max(other['bonferroni'], other['second_moment']) <= other['discrete_second'] <= risk <= other['hunter']
                outcomes.append(F(len(cells), len(population))*risk)
            one_center = sum(outcomes[1:]) if len(outcomes) == len(specs) else ''
            records.append({'fixture': name, 'depth': depth, 'pooled': outcomes[0],
                            'one_center': one_center, 'contrast': one_center-outcomes[0] if one_center != '' else '',
                            'status': 'complete' if one_center != '' else 'one_center_infeasible'})
    return records, {'subset_outcomes': trials, 'profile_depth_exact_checks': comparisons,
                     'infeasible_cases_retained': sum(row['status'] != 'complete' for row in records)}


def profile_benchmarks(specs, depth, reference):
    def original():
        return [[profile.evaluate(m)[0] for m in range(depth+1)]
                for profile in [reference.Profile.create(spec, depth) for spec in specs]]

    def comparators():
        return [[methods(summary, m) for m in range(depth+1)] for summary in map(graph_summary, specs)]

    methods_to_time = {
        'integer_log_derivative': lambda: [independent_risks(spec, depth) for spec in specs],
        'frozen_reference_product_with_existing_extra_metrics': original,
        'moment_hunter_and_poisson': comparators,
    }
    receipt, output = {}, {}
    for name, calculate in methods_to_time.items():
        times = []
        for _ in range(3):
            start = perf_counter()
            output[name] = calculate()
            times.append(perf_counter()-start)
        tracemalloc.start()
        repeated = calculate()
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        assert repeated == output[name]
        receipt[name] = {'seconds_all_three': times, 'median_seconds': median(times), 'traced_peak_bytes': peak}
    exact = output['integer_log_derivative']
    assert exact == output['frozen_reference_product_with_existing_extra_metrics']
    return exact, output['moment_hunter_and_poisson'], receipt


def archive_benchmark(snapshot, reference, archived, depth=20):
    specs = [snapshot['pooled'], *snapshot['by_day'], *snapshot['by_center']]
    exact, baselines, receipt = profile_benchmarks(specs, depth, reference)
    rows, contrasts = [], []
    for i, label in enumerate(('pooled', 'd15', 'd20')):
        eligible = [j for j, entry in enumerate(specs[3:], 3) if label == 'pooled' or entry['day'] == label]
        weights = [F(specs[j]['cell_count'], specs[i]['cell_count']) for j in eligible]
        assert sum(weights) == 1
        for m in range(1, depth+1):
            p, p_others = exact[i][m], baselines[i][m]
            c = sum(w*exact[j][m] for j, w in zip(eligible, weights))
            c_others = {key: sum(w*baselines[j][m][key] for j, w in zip(eligible, weights)) for key in p_others}
            marginal = -expm1(-float(c_others['mean']))
            frozen_row = archived[label, m]
            assert p == F(frozen_row['pool_detect']) and c == F(frozen_row['one_center_detect'])
            for design, truth, comparators, marginal_poisson in (
                ('pool', p, p_others, p_others['poisson']), ('one_center', c, c_others, marginal)
            ):
                lower = max(comparators['second_moment'], comparators['bonferroni'])
                assert lower <= comparators['discrete_second'] <= truth <= comparators['hunter'] <= comparators['union']
                rows.append({'population': label, 'cells': specs[i]['cell_count'], 'centers':len(eligible),
                             'depth': m, 'design': design, 'exact': truth, **comparators,
                             'marginal_poisson': marginal_poisson, 'poisson_signed_error':comparators['poisson']-float(truth),
                             'marginal_poisson_signed_error':marginal_poisson-float(truth),
                             'original_moment_width':comparators['union']-lower,
                             'refined_moment_width':comparators['hunter']-comparators['discrete_second']})
            contrast = c-p
            mixed = c_others['poisson']-p_others['poisson']
            unmixed = marginal-p_others['poisson']
            contrasts.append({'population':label, 'depth':m, 'exact_contrast':contrast,
                              'center_conditioned_poisson_contrast':mixed, 'center_conditioned_poisson_error':mixed-float(contrast),
                              'marginal_poisson_contrast':unmixed, 'marginal_poisson_error':unmixed-float(contrast)})
    return rows, contrasts, {'profiles':len(specs), 'individual_profile_depth_equalities':len(specs)*(depth+1),
                             'archived_design_depth_equalities':len(rows), 'runtime':receipt}


def write_table(target, rows):
    fraction_columns = {key for row in rows for key, value in row.items() if isinstance(value, F)}
    records = []
    for row in rows:
        record = {}
        for key, value in row.items():
            record[key] = str(value)
            if key in fraction_columns:
                record[key+'_decimal'] = float(value) if value != '' else ''
        records.append(record)
    with target.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, records[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(records)


def main():
    sys.set_int_max_str_digits(0)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--frozen', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    spectra = (args.frozen / 'inputs/cohort_spectra.json').read_bytes()
    assert sha256(spectra).hexdigest() == SPECTRA_HASH
    manifest = json.loads((args.frozen / 'manifest.json').read_bytes())
    paths = ['code/pair_mechanism.py', 'reference/mechanism/mechanism_by_depth.csv']
    for path in paths:
        expected = next(row['sha256'] for row in manifest['members'] if row['path'] == path)
        assert sha256((args.frozen / path).read_bytes()).hexdigest() == expected
    spec = importlib.util.spec_from_file_location('frozen_pair_mechanism', args.frozen / paths[0])
    reference = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = reference
    spec.loader.exec_module(reference)
    with (args.frozen / paths[1]).open(encoding='utf-8', newline='') as stream:
        archived = {(row['population'], int(row['depth'])):row for row in csv.DictReader(stream)}
    toy_rows, toy_receipt = synthetic_controls(reference)
    rows, contrasts, archive_receipt = archive_benchmark(json.loads(spectra), reference, archived)
    write_table(args.output / 'independent_exact_controls.csv', toy_rows)
    write_table(args.output / 'archive_equal_input_benchmark.csv', rows)
    write_table(args.output / 'archive_design_contrast_benchmark.csv', contrasts)
    receipt = {'synthetic_controls':toy_receipt, 'archive':archive_receipt,
               'max_absolute_probability_error':{k:max(abs(row[k]) for row in rows)
                                                 for k in ('poisson_signed_error', 'marginal_poisson_signed_error')},
               'max_absolute_contrast_error':{k:max(abs(row[k]) for row in contrasts)
                                              for k in ('center_conditioned_poisson_error', 'marginal_poisson_error')}}
    (args.output / 'independent_benchmark_receipt.json').write_text(json.dumps(receipt, indent=2)+'\n', encoding='utf-8')
    print(json.dumps(receipt, indent=2))


if __name__ == '__main__':
    main()
