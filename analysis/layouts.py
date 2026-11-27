"""Reachable inner endpoints for anonymous nested histograms; input IDs are synthetic."""
import sys,json,csv,hashlib
from pathlib import Path
from collections import defaultdict,Counter
from fractions import Fraction
from copy import deepcopy

def redistribute(world, day, depth, high):
    focal, other = world[day], world[1-day]
    opposite=defaultdict(Counter)
    for center in other:
        for g,block in center.items():
            opposite[g].update(block)
    miss=[Fraction(no_alias_subsets(c,{},depth,0),choose(count_cells(c),depth)) for c in focal]
    by_shape=defaultdict(list)
    for i,c in enumerate(focal):
        for g,b in c.items():
            partners=opposite.get(g,{})
            edges=sum(n*(sum(partners.values())-partners.get(k,0)) for k,n in b.items())
            by_shape[class_sizes(b)].append((edges,i,g))
    swaps=0
    for entries in by_shape.values():
        slots=sorted(((miss[i],i,g) for e,i,g in entries if g not in opposite),reverse=high)
        for e,i,g in sorted(entries,reverse=True):
            if e==0: break
            for pos,(s,j,h) in enumerate(slots):
                if (s<=miss[i] if high else s>=miss[i]): break
                if g in focal[j] or h in focal[i]: continue
                focal[j][g],focal[i][h]=focal[i].pop(g),focal[j].pop(h)
                slots.pop(pos)
                swaps+=1
                break
    return swaps

if __name__=='__main__':
    frozen,dest=map(Path,sys.argv[1:])
    sys.path.insert(0,str(frozen/'code'))
    from verify import validate,decode,allocations,count_cells,exact_risk,no_alias_subsets,choose,class_sizes,LOCK
    data=(frozen/'inputs/cohort_spectra.json').read_bytes()
    assert hashlib.sha256(data).hexdigest()==LOCK
    seed=list(map(decode,json.loads((frozen/'inputs/witness/synthetic_count_witness.json').read_bytes())['first']))
    design=allocations(20,*(sum(map(count_cells,d)) for d in seed))
    dest.mkdir(exist_ok=True,parents=True)
    rows=[]
    for direction in ('low','high'):
        world=deepcopy(seed)
        moves=[redistribute(world,j,k,direction=='high') for j,k in [(0,9),(1,11)]]
        checks=validate(json.loads(data),[world])
        risk,terms=exact_risk(world,design)
        name='compatible_'+direction+'.json'
        encoded=[[[[g,sorted(b.items())] for g,b in sorted(c.items())] for c in day] for day in world]
        (dest/name).write_text(json.dumps(encoded,separators=(',',':')),encoding='ascii')
        rows.append([direction,*moves,checks,terms,str(risk),float(risk),name])
    with (dest/'witnesses.csv').open('w',newline='',encoding='ascii') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['search_direction','day15_swaps','day20_swaps','histograms_checked','weighted_terms','risk_exact','risk','layout_file'])
        w.writerows(rows)
    print([(r[0],r[1],r[2],r[-2]) for r in rows])
