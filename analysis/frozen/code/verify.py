"""Independently verify pairwise hypothetical layouts using only frozen histograms."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
import json
from math import comb
from pathlib import Path


LOCK = "8b0b4ac5446a5de28d47f45b6e7ee52719c844f1b7dfae89aa802d14c2f576c0"
DEPTH = 20


@lru_cache(maxsize=50000)
def choose(n,k):
    return comb(n,k) if 0 <= k <= n else 0


def histogram(frame):
    table = Counter()
    for pattern in frame["patterns"]:
        table[tuple(sorted(pattern["genotype_sizes"], reverse=True))] += pattern["protein_groups"]
    return table


def decode(day):
    result = []
    for center in day:
        assert len(center) == len({group for group,_ in center})
        groups = {}
        for group, row in center:
            assert isinstance(group, int) and group >= 0
            assert row and len(row) == len({genotype for genotype,_ in row})
            assert all(isinstance(genotype,int) and genotype >= 0 and isinstance(n,int) and n > 0
                       for genotype,n in row)
            groups[group] = dict(row)
        result.append(groups)
    return result


def incidence_spectrum(centers):
    groups = defaultdict(Counter)
    for center in centers:
        for group, genotypes in center.items():
            for genotype, count in genotypes.items():
                groups[group][genotype] += count
    return Counter(tuple(sorted(row.values(), reverse=True)) for row in groups.values())


def validate(snapshot, worlds):
    days = sorted(snapshot["by_day"], key=lambda x:x["day"])
    center_specs = [sorted([histogram(x) for x in snapshot["by_center"] if x["day"]==day["day"]],
                           key=lambda x:sorted(x.items())) for day in days]
    comparisons = 0
    for world in worlds:
        for j, centers in enumerate(world):
            assert [incidence_spectrum([c]) for c in centers] == center_specs[j]
            comparisons += len(centers)
            assert incidence_spectrum(centers) == histogram(days[j])
            comparisons += 1
        assert incidence_spectrum(world[0]+world[1]) == histogram(snapshot["pooled"])
        comparisons += 1
    return comparisons


def class_sizes(block):
    return tuple(sorted(block.values()))


@lru_cache(maxsize=90000)
def outside_shared_signature(signature, depth):
    acc = [1]+[0]*depth
    for pattern in signature:
        allowed = [1]+[sum(choose(s,k) for s in pattern)
                       for k in range(1,min(depth,max(pattern))+1)]
        acc = [sum(allowed[d]*acc[k-d] for d in range(min(k+1,len(allowed))))
               for k in range(depth+1)]
    return acc


def no_alias_subsets(left, right, m, n):
    shared = left.keys() & right.keys()
    a = outside_shared_signature(tuple(sorted(class_sizes(left[g]) for g in left.keys()-shared)),m)
    b = outside_shared_signature(tuple(sorted(class_sizes(right[g]) for g in right.keys()-shared)),n)
    table=[[x*y for y in b] for x in a]
    for protein in shared:
        x,y=left[protein],right[protein]
        i_max=min(m,max(x.values()))
        j_max=min(n,max(y.values()))
        # Axis coefficients permit exactly one genotype in one day. Interior
        # coefficients require the same active genotype from both days.
        factor=[(0,0,1)]
        factor.extend((i,0,sum(choose(s,i) for s in x.values())) for i in range(1,i_max+1))
        factor.extend((0,j,sum(choose(s,j) for s in y.values())) for j in range(1,j_max+1))
        for i in range(1,i_max+1):
            for j in range(1,j_max+1):
                ways=sum(choose(x[k],i)*choose(y[k],j) for k in x.keys() & y.keys())
                if ways:
                    factor.append((i,j,ways))
        after=[[0]*(n+1) for _ in range(m+1)]
        for i,j,count in factor:
            for p in range(m+1-i):
                for q in range(n+1-j):
                    after[p+i][q+j]+=count*table[p][q]
        table=after
    return table[m][n]


def allocations(m,n1,n2):
    quota=Fraction(m*n1,n1+n2)
    a=quota.numerator//quota.denominator
    gap=quota-a
    answer=[(a,m-a,1-gap)]
    if gap:
        answer.append((a+1,m-a-1,gap))
    assert sum(p*x/n1 for x,y,p in answer)==sum(p*y/n2 for x,y,p in answer)==Fraction(m,n1+n2)
    return answer


def count_cells(center):
    return sum(sum(block.values()) for block in center.values())


def exact_risk(world, design):
    left,right=world
    n1,n2=(sum(map(count_cells,d)) for d in world)
    zero=Fraction(0)
    terms=0
    for m,n,weight in design:
        for c1 in left:
            s=count_cells(c1)
            for c2 in right:
                t=count_cells(c2)
                total=choose(s,m)*choose(t,n)
                count=no_alias_subsets(c1,c2,m,n)
                assert 0 <= count <= total
                zero+=weight*Fraction(s*t*count,n1*n2*total)
                terms+=1
    return 1-zero,terms


def run(spectra, witness, construction):
    content=spectra.read_bytes()
    witness_bytes=witness.read_bytes()
    snapshot=json.loads(content)
    seed_layout=json.loads(witness_bytes)
    saved=json.loads(construction.read_bytes())
    assert sha256(content).hexdigest()==LOCK
    witness_sha=sha256(witness_bytes).hexdigest()
    assert witness_sha==saved["synthetic_witness_sha256"]
    assert len(seed_layout["first"])==2
    first=tuple(decode(day) for day in seed_layout["first"])
    edit=seed_layout["second"]
    day=edit["day_index"]
    assert day==1 and edit["copy"]=="first"
    group=edit["protein"]
    a,b=edit["exchange_genotype_indices"]
    assert a!=b and a>=0 and b>=0
    changed=[]
    count=0
    for c in first[day]:
        previous=c.get(group,{})
        fixed={a if k==b else b if k==a else k:n for k,n in previous.items()}
        if fixed!=previous:
            count+=1
            changed.append({**c,group:fixed})
        else:
            changed.append(c)
    second=(first[0],changed)
    worlds=(first,second)
    checked=validate(snapshot,worlds)
    n1,n2=(sum(map(count_cells,d)) for d in first)
    design=allocations(DEPTH,n1,n2)
    assert [[m,n,str(w)] for m,n,w in design]==saved["exact_design_allocations"]
    first_risk,k=exact_risk(first,design)
    second_risk,l=exact_risk(second,design)
    delta=second_risk-first_risk
    assert delta and delta==Fraction(saved["risk_difference_exact"])
    assert [str(first_risk),str(second_risk)]==saved["risk_exact"]
    counts=[[sum(c.get(group,{}).get(g,0) for c in block) for g in (a,b)] for block in first]
    assert counts==saved["exchanged_hypothetical_genotype_counts"]
    assert count==saved["hypothetical_centers_affected"]
    return {"result":"passed","input_spectra_sha256":LOCK,"synthetic_witness_sha256":witness_sha,
            "center_day_pooled_histogram_checks":checked,"center_pair_allocation_terms":k+l,
            "depth":DEPTH,"allocation_weights":[[m,n,str(w)] for m,n,w in design],
            "risk_exact":[str(first_risk),str(second_risk)],
            "risk_decimal":[float(first_risk),float(second_risk)],
            "risk_difference_exact":str(delta),"risk_difference_decimal":float(delta),
            "exchanged_hypothetical_genotype_counts":counts,"hypothetical_centers_affected":count}


def main():
    cli=ArgumentParser(description=__doc__)
    cli.add_argument("spectra",type=Path)
    cli.add_argument("synthetic_witness",type=Path)
    cli.add_argument("construction_receipt",type=Path)
    cli.add_argument("verification_receipt",type=Path)
    args=cli.parse_args()
    result=run(args.spectra,args.synthetic_witness,args.construction_receipt)
    args.verification_receipt.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print("Verified",result["center_day_pooled_histogram_checks"],"histograms and",
          result["center_pair_allocation_terms"],"exact probability terms.")


if __name__=="__main__":
    main()
