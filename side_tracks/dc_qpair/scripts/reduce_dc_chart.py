"""Reduce the routed words for three nondegenerate bands, summing distinct band labels."""
import csv
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]/'docs/dc_qpair_chart'
SECTORS=('q1_squared','q1_q2','q2_squared')

@lru_cache(None)
def paths(n):
    valid=[]
    for interior in product(range(3),repeat=max(0,n-1)):
        walk=(0,*interior,0) if n else (0,)
        if any(a==b for a,b in zip(walk,walk[1:])): continue
        if 2 in walk and (1 not in walk or walk.index(2)<walk.index(1)): continue
        valid.append(walk)
    return valid

def reduce_sector(sector):
    total=defaultdict(Fraction)
    with (ROOT/(sector+'.csv')).open() as stream:
        for first,wu,wv,coeff,phase,word in list(csv.reader(stream))[1:]:
            tokens=word.split(' | ')
            n=sum('e_' in t for t in tokens)
            for walk in paths(n):
                ptr=0
                factors=[]
                # In three bands every closed scalar walk splits into pairs and triangles.
                stack=[0]
                for token in tokens:
                    b=walk[ptr]
                    if token=='[alpha]': alpha=b
                    elif token=='[beta]': beta=b
                    elif 'eps' in token: energy=f'{b}:'+token.replace(' eps','').replace('eps','')
                    else:
                        c=walk[ptr+1];ptr+=1
                        if token!='e_u': factors.append(f'R{b}{c}:'+token)
                        if c not in stack: stack.append(c);continue
                        idx=stack.index(c);cycle=stack[idx:]
                        if len(cycle)==2:
                            factors.append('g'+''.join(map(str,sorted(cycle))))
                        else:
                            p=cycle.index(min(cycle))
                            factors.append('J'+''.join(map(str,cycle[p:]+cycle[:p])))
                        stack=stack[:idx+1]
                key=(first,wu,wv,alpha,beta,energy,max(walk)+1,n%4,tuple(sorted(factors)))
                total[key]+=Fraction(coeff)
    rows=[]
    for key,value in total.items():
        if not value:continue
        first,wu,wv,a,b,en,N,phase,f=key
        # collapse phase signs to group identical real or imaginary coefficients
        rows.append((first,wu,wv,a,b,en,N,'i' if phase%2 else '1',value*([1,-1,-1,1][phase]),'*'.join(f)))
    grouped=defaultdict(Fraction)
    for *k,val,f in rows: grouped[(*k,f)]+=val
    with (ROOT/(sector+'_reduced.csv')).open('w',newline='') as stream:
        w=csv.writer(stream);w.writerow('first wu wv alpha beta energy bands phase geometry coefficient'.split())
        w.writerows([*k,v] for k,v in grouped.items() if v)
    return sum(bool(v) for v in grouped.values())

if __name__=='__main__':
    for sector in SECTORS:print(sector,reduce_sector(sector))
