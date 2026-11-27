"""Benchmark standard moment comparators on the archived finite-population grid."""
import argparse
import csv
from decimal import Decimal, localcontext
from fractions import Fraction
from hashlib import sha256
import io
import json
from math import prod
from pathlib import Path


ARCHIVE_SHA = 'cf515081711186e0d4dd19cde70aeb816f8140687635b0e214635b02dcb64cd8'
SPECTRA_SHA = '8b0b4ac5446a5de28d47f45b6e7ee52719c844f1b7dfae89aa802d14c2f576c0'
POPULATIONS = ('pooled','d15','d20')
DESIGNS = ('pool','one_center')


def decimal(value):
    if isinstance(value, Fraction):
        return Decimal(value.numerator)/Decimal(value.denominator)
    return Decimal(value)


def moment_short(mean, f2):
    second=f2+mean
    return {'union_upper':min(Fraction(1),mean),
            'bonferroni_lower':max(Fraction(0),mean-f2/2),
            'second_moment_lower':mean**2/second if second else Fraction(0),
            'poisson':1-(-decimal(mean)).exp()}


def comparators(exact, mean, variance):
    f2=variance+mean**2-mean
    baselines=moment_short(mean,f2)
    assert 0 <= variance and 0 <= f2
    assert 0 <= baselines['bonferroni_lower'] <= exact <= baselines['union_upper'] <= 1
    assert 0 <= baselines['second_moment_lower'] <= exact
    return {'exact':exact,'mean':mean,'variance':variance,'second_factorial_moment':f2,**baselines}


def read_grid(frozen):
    table={}
    for row in csv.DictReader(io.StringIO(frozen.decode('utf-8-sig'))):
        key=(row['population'],int(row['depth']))
        assert key not in table
        table[key]=row
    assert set(table)=={(group,depth) for group in POPULATIONS for depth in range(1,21)}
    return table


def build_grid(table):
    output=[]
    for group in POPULATIONS:
        for design in DESIGNS:
            for depth in range(1,21):
                row=table[group,depth]
                exact,mean,variance=(Fraction(row[f'{design}_{name}'])
                                     for name in ('detect','mean_pairs','var_pairs'))
                v=comparators(exact,mean,variance)
                if depth==1:
                    assert all(x==0 for x in v.values())
                elif depth==2:
                    assert v['second_factorial_moment']==0
                    assert all(v[k]==exact for k in ('union_upper','bonferroni_lower','second_moment_lower'))
                output.append({'population':group,'design':design,'depth':depth,**v,
                               'poisson_error':v['poisson']-decimal(exact)})
    return output


def compact(row):
    return {name: float(decimal(value)) if isinstance(value,(Fraction,Decimal)) else value
            for name,value in row.items()}


def graph_counts(profile):
    edges=0
    degree_square_sum=0
    for pattern in profile['patterns']:
        sizes=pattern['genotype_sizes']
        repeats=pattern['protein_groups']
        cells=sum(sizes)
        edges+=repeats*(cells*cells-sum(k*k for k in sizes))//2
        degree_square_sum+=repeats*sum(k*(cells-k)**2 for k in sizes)
    ordered_shared=degree_square_sum-2*edges
    return profile['cell_count'],edges,ordered_shared,edges*(edges-1)-ordered_shared


def spectrum_moments(graph, depth):
    n,edges,ordered_shared,ordered_disjoint=graph
    def inclusion(k):
        return (Fraction(prod(depth-j for j in range(k)),prod(n-j for j in range(k)))
                if depth>=k else Fraction(0))
    return edges*inclusion(2),ordered_shared*inclusion(3)+ordered_disjoint*inclusion(4)


def read_spectra(path):
    data=path.read_bytes()
    if sha256(data).hexdigest()!=SPECTRA_SHA:
        raise ValueError('Anonymized spectra do not match the archived hash.')
    spectra=json.loads(data)
    pooled={row['group']:graph_counts(row) for row in [spectra['pooled'],*spectra['by_day']]}
    centers={group:[graph_counts(row) for row in spectra['by_center'] if group=='pooled' or row['day']==group]
             for group in POPULATIONS}
    return pooled,centers


def check_spectra(grid, pooled, centers):
    for row in grid:
        group,depth=row['population'],row['depth']
        n=pooled[group][0]
        if row['design']=='pool':
            mean,second=spectrum_moments(pooled[group],depth)
        else:
            profiles=centers[group]
            assert sum(p[0] for p in profiles)==n
            weights=[Fraction(p[0],n) for p in profiles]
            moments=[spectrum_moments(p,depth) for p in profiles]
            mean,second=(sum(w*r[k] for w,r in zip(weights,moments,strict=True)) for k in (0,1))
        assert (mean,second)==(row['mean'],row['second_factorial_moment']),(group,depth,row['design'])
    return len(grid)


def center_conditioned_grid(grid, centers):
    index={(r['population'],r['design'],r['depth']):r for r in grid}
    output=[]
    for group in POPULATIONS:
        profiles=centers[group]
        total=sum(p[0] for p in profiles)
        weights=[Fraction(p[0],total) for p in profiles]
        for depth in range(1,21):
            pooled,centered=(index[group,design,depth] for design in DESIGNS)
            baselines=[moment_short(*spectrum_moments(graph,depth)) for graph in profiles]
            mean_values={name:sum(w*r[name] for w,r in zip(weights,baselines,strict=True))
                         for name in ('union_upper','bonferroni_lower','second_moment_lower')}
            strongest_lower=sum(w*max(r['bonferroni_lower'],r['second_moment_lower'])
                                for w,r in zip(weights,baselines,strict=True))
            poisson=sum(decimal(w)*r['poisson'] for w,r in zip(weights,baselines,strict=True))
            jensen_gap=centered['poisson']-poisson
            exact_difference=centered['exact']-pooled['exact']
            lower_difference=strongest_lower-pooled['union_upper']
            upper_difference=mean_values['union_upper']-max(pooled['bonferroni_lower'],
                                                           pooled['second_moment_lower'])
            assert strongest_lower<=centered['exact']<=mean_values['union_upper']
            assert strongest_lower>=max(centered['bonferroni_lower'],centered['second_moment_lower'])
            assert mean_values['union_upper']<=centered['union_upper']
            assert lower_difference<=exact_difference<=upper_difference
            assert jensen_gap>=Decimal('-1e-48')
            if depth<=2:
                assert strongest_lower==mean_values['union_upper']==centered['exact']
                assert lower_difference==exact_difference==upper_difference
            output.append({'population':group,'depth':depth,'centers':len(profiles),
                           'one_center_exact':centered['exact'],**mean_values,'combined_lower':strongest_lower,
                           'conditional_poisson':poisson,'marginal_poisson':centered['poisson'],
                           'poisson_jensen_gap':jensen_gap,'poisson_error':poisson-decimal(centered['exact']),
                           'pooled_exact':pooled['exact'],'pooled_poisson':pooled['poisson'],
                           'difference_exact':exact_difference,
                           'difference_poisson':poisson-pooled['poisson'],
                           'difference_lower':lower_difference,'difference_upper':upper_difference})
    return output


def write_csv(grid, path):
    with path.open('w',encoding='utf-8',newline='') as stream:
        names=list(grid[0])
        rationals=[name+'_exact' for name,value in grid[0].items() if isinstance(value,Fraction)]
        writer=csv.DictWriter(stream,fieldnames=[*names,*rationals],lineterminator='\n')
        writer.writeheader()
        for row in grid:
            record={name: format(decimal(value),'.17g') if isinstance(value,(Fraction,Decimal)) else value
                    for name,value in row.items()}
            record.update({name+'_exact':str(value) for name,value in row.items() if isinstance(value,Fraction)})
            writer.writerow(record)


def write_outputs(grid, hashes, directory, independent_moment_checks):
    directory.mkdir(parents=True,exist_ok=True)
    write_csv(grid,directory/'sampling_comparators.csv')

    primary_raw={row['design']:row for row in grid if row['population']=='pooled' and row['depth']==20}
    primary={k:compact(v) for k,v in primary_raw.items()}
    centered,pooled=(primary_raw[k] for k in ('one_center','pool'))
    differences=compact({name:centered[name]-pooled[name] for name in ('exact','poisson')})
    lo=max(centered['bonferroni_lower'],centered['second_moment_lower'])-pooled['union_upper']
    hi=centered['union_upper']-max(pooled['bonferroni_lower'],pooled['second_moment_lower'])
    assert lo<=centered['exact']-pooled['exact']<=hi
    differences['moment_bound_lower']=float(lo)
    differences['moment_bound_upper']=float(hi)
    summaries={}
    for group in POPULATIONS:
        for design in DESIGNS:
            use=[r for r in grid if r['population']==group and r['design']==design]
            summaries[f'{group}/{design}']={
                'depth_20':compact(use[-1]),
                'max_absolute_poisson_error':compact(max(use,key=lambda r:abs(r['poisson_error']))),
                'underestimated_at':[r['depth'] for r in use if r['poisson_error']<0],
                'overestimated_at':[r['depth'] for r in use if r['poisson_error']>0],
                'bonferroni_positive_at':[r['depth'] for r in use if r['bonferroni_lower']>0],
            }
    summary={'archive_sha256':hashes,'verified_rows':len(grid),'depth_1_zero_tests':6,
             'independent_spectrum_moment_checks':independent_moment_checks,
             'depth_2_exact_rational_enclosures':6,'primary_depth_20':primary,
             'primary_depth_20_design_contrast':differences,'groups':summaries}
    (directory/'sampling_comparators_summary.json').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf-8')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mechanism_grid',type=Path)
    parser.add_argument('output_directory',type=Path)
    parser.add_argument('--spectra',type=Path,help='Independently verify the count moments against the archived spectra.')
    args=parser.parse_args()
    frozen=args.mechanism_grid.read_bytes()
    hashes=sha256(frozen).hexdigest()
    if hashes!=ARCHIVE_SHA:
        raise ValueError(f'Input grid did not match the archived hash: {hashes}')
    with localcontext() as ctx:
        ctx.prec=50
        grid=build_grid(read_grid(frozen))
        checked=0
        if args.spectra:
            pooled,centers=read_spectra(args.spectra)
            checked=check_spectra(grid,pooled,centers)
        write_outputs(grid,hashes,args.output_directory,checked)
        if args.spectra:
            write_csv(center_conditioned_grid(grid,centers),args.output_directory/'center_conditioned_comparators.csv')


if __name__=='__main__':
    main()
