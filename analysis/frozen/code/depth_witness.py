"""Exact 1–20 depth sensitivity for the same frozen pair of hypothetical layouts."""

from argparse import ArgumentParser
import csv
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from verify import LOCK, allocations, choose, count_cells, decode, no_alias_subsets, validate


def run(spectra, witness, receipt, output):
    content=spectra.read_bytes()
    witness_bytes=witness.read_bytes()
    saved=json.loads(receipt.read_bytes())
    assert sha256(content).hexdigest()==LOCK
    assert sha256(witness_bytes).hexdigest()==saved["synthetic_witness_sha256"]
    example=json.loads(witness_bytes)
    first,right=map(decode,example["first"])
    exchange=example["second"]
    assert exchange["day_index"]==1
    g=exchange["protein"]
    a,b=exchange["exchange_genotype_indices"]
    updated=[{**center,g:{a if j==b else b if j==a else j:n for j,n in center[g].items()}}
             if g in center else center for center in right]
    validate(json.loads(content),[(first,right),(first,updated)])
    left_n,right_n=(sum(map(count_cells,group)) for group in (first,right))
    changed=[(center,new,count_cells(center)) for center,new in zip(right,updated) if center!=new]
    susceptible=[(c,count_cells(c)) for c in first if g in c]
    rows=[]
    for depth in range(1,21):
        delta=Fraction(0)
        for m,n,w in allocations(depth,left_n,right_n):
            for source,s in susceptible:
                for old,new,t in changed:
                    miss_difference=(no_alias_subsets(source,old,m,n) -
                                     no_alias_subsets(source,new,m,n))
                    delta+=w*Fraction(s*t*miss_difference,left_n*right_n*choose(s,m)*choose(t,n))
        rows.append((depth,str(delta),float(delta),bool(delta)))
    assert rows[0][1]==rows[1][1]=="0"
    assert rows[-1][1]==saved["risk_difference_exact"]
    with output.open("w",encoding="utf-8",newline="") as f:
        writer=csv.writer(f, lineterminator="\n")
        writer.writerow(("depth","second_minus_first_exact","second_minus_first_decimal","distinct_risks"))
        writer.writerows(rows)
    return [depth for depth,_,_,different in rows if different]


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("spectra",type=Path)
    p.add_argument("witness",type=Path)
    p.add_argument("receipt",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    print("Depths with nonunique risk supported by the witness",run(args.spectra,args.witness,args.receipt,args.output))


if __name__=="__main__":
    main()
