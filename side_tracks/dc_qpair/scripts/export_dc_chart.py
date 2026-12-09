"""Enumerate covariant product-rule words for the fixed-routing DC Kubo kernel."""
from collections import Counter
from functools import lru_cache
from fractions import Fraction
from itertools import product
from math import factorial
from pathlib import Path
import csv

ROOT = Path(__file__).resolve().parents[1] / "docs" / "dc_qpair_chart"
ROOT.mkdir(exist_ok=True)

# A word contains off-diagonal edges, a diagonal energy, and fixed-band selectors.
# Separate (-i)**number_of_edges so the remaining multiplicities are integers.
@lru_cache(None)
def words(seed, directions):
    if not directions:
        return {((seed, ""),): 1}
    out = Counter()
    axis = directions[0]
    edge = (axis, "")
    for word, count in words(seed, directions[1:]).items():
        out[(edge,) + word] += count
        out[word + (edge,)] -= count
        for j, (kind, deriv) in enumerate(word):
            if kind in ("A","B"):
                continue
            # A diagonal energy has ordinary commuting derivatives.
            d = axis + deriv
            if kind == "E":
                d = "".join(sorted(d))
            out[word[:j]+((kind,d),)+word[j+1:]] += count
    return {w:n for w,n in out.items() if n}


def display(word):
    parts=[]
    edges=0
    for kind, deriv in word:
        if kind in ("u","v","a"):
            symbol="e_"+kind
            edges+=1
        else:
            symbol={"A":"[alpha]","B":"[beta]","E":"eps"}[kind]
        parts.append(("D_"+deriv+" " if deriv else "")+symbol)
    return " | ".join(parts),edges


def enumerate_rows(i,j):
    for ordering in ("u","v"):
        for wu,wv in product(range(i+1),range(j+1)):
            terms=Counter()
            for ju,jv in product(range(i-wu+1),range(j-wv+1)):
                for pu,pv in product(range(i-wu-ju+1),range(j-wv-jv+1)):
                    bu,bv=i-wu-ju-pu,j-wv-jv-pv
                    if (ordering=="u" and bv) or (ordering=="v" and bu): continue
                    denominator=(ju+jv+1)
                    for n in (ju,jv,pu,pv,bu,bv): denominator*=factorial(n)
                    for (a,ma),(b,mb),(c,mc) in product(
                        words("E","u"*ju+"v"*jv+"a").items(),
                        words("A","u"*pu+"v"*pv).items(),
                        words("B","u"*bu+"v"*bv).items()):
                        terms[a+b+c]-=Fraction(ma*mb*mc,denominator)
            for word,count in terms.items():
                if count:
                    text,edges=display(word)
                    phase=["1","-i","-1","i"][edges%4]
                    yield ordering,wu,wv,str(count),phase,text


for name,i,j in (("q1_squared",3,1),("q1_q2",2,2),("q2_squared",1,3)):
    with (ROOT/(name+".csv")).open("w",newline="") as stream:
        writer=csv.writer(stream)
        writer.writerow(("first_input","energy_u_order","energy_v_order","coefficient","phase","closed_chart_word"))
        writer.writerows(enumerate_rows(i,j))
