import csv,itertools
from pathlib import Path
from collections import defaultdict
from fractions import Fraction
root=Path('docs/dc_qpair_chart')
groups=defaultdict(list)
for r in csv.DictReader((root/'q1_q2_reduced.csv').open()):
 groups[int(r['bands']),r['geometry']].append(r)
bands='νμλ'
def obj(t):
 if not t:return '1'
 ij=bands[int(t[1])]+bands[int(t[2])]
 if t.startswith('g'):return f'g<sub>uu</sub><sup>{ij}</sup>'
 if t.startswith('J'):return 'J<sub>uuu</sub><sup>'+ij+bands[int(t[3])]+'</sup>'
 word=t.split(':')[1]; j=word[-1]; order=word.split(' ')[0][2:] if ' ' in word else ''
 return (''.join(f'𝒟<sub>{i}</sub><sup>{ij}</sup> ' for i in order)+f'Q<sub>{j}u</sub><sup>{ij}</sup>/g<sub>uu</sub><sup>{ij}</sup>') if not order else '('+''.join(f'𝒟<sub>{i}</sub><sup>{ij}</sup> ' for i in order)+f'(Q<sub>{j}u</sub><sup>{ij}</sup>/g<sub>uu</sub><sup>{ij}</sup>))'
def weight(r):
 b,d=r['energy'].split(':');n=Fraction(r['coefficient'])
 energy=''.join('∂<sub>'+x+'</sub>' for x in d[2:])+'ε<sup>'+bands[int(b)]+'</sup>'
 w=f"W<sup>{bands[int(r['alpha'])]}{bands[int(r['beta'])]}ν;{r['first']}</sup><sub>{r['wu']}{r['wv']}</sub>"
 return ('−' if n<0 else '+')+' '+('' if abs(n)==1 else str(abs(n))+' ')+('i ' if r['phase']=='i' else '')+energy+' '+w
s=['''<!doctype html><meta charset=utf-8><title>Mixed quadratic nonlinear DC conductivity</title><style>body{font:18px Georgia;line-height:1.65;max-width:64em;margin:auto;padding:2em;color:#192a34}article{border-top:1px solid #ccc;padding:1em 0;break-inside:avoid}sup,sub{font-size:.68em}article p{margin:.3em}.w{font-size:.9em} @media print{nav{display:none}}</style><h1>The mixed q₁q₂ contribution</h1><p>Jₐ = E₁E₂ st ∫ d²k/(2π)² ∑ distinct bands ∑ G × weight, with q₁ = s u, q₂ = t v. Each entry below supplies one entire summand G × weight. Input exchange is included. The single-band label is ν, followed by μ and λ when present. Band count denotes distinct labels in the summand of a three-band model.</p><p>Qⱼᵤ = gⱼᵤ − iΩⱼᵤ/2; J is the ordered three-dipole product. 𝒟ᵢ = ∂ᵢ + (∇ᵢeᵤ)/eᵤ for the indicated band pair. Wᵢⱼ is the normalized coefficient of sⁱtʲ of the scalar weight defined below. The expression uses a nonzero anchor dipole, unit charge and ℏ, and a fixed retarded regulator.</p><p>W = [(f(C)−f(M))/(iη−M+C) − (f(M)−f(E))/(iη−E+M)]/(2iη−E+C). E=εᵅ(k+su+tv), M=εᵝ(k+p), C=εᵛ(k) with ν the closing band. The ordering u uses p=su and ordering v uses p=tv.</p><nav><a href="#b1">One band label</a> · <a href="#b2">Two labels</a> · <a href="#b3">Three labels</a></nav>''']
for b in (1,2,3):
 s.append(f'<h2 id=b{b}>{b} distinct band label(s)</h2>')
 for (_,g),rs in sorted(((k,v) for k,v in groups.items() if k[0]==b),key=lambda x:(len(x[0][1]),x[0][1])):
  geom=' · '.join(obj(t) for t in g.split('*'))
  s.append('<article><b>'+geom+'</b> × <span class=w>[ '+' '.join(weight(r) for r in rs)+' ]</span></article>')
assert sum(v.startswith('<article>') for v in s)==439
(root/'mixed_conductivity_full.html').write_text('\n'.join(s),encoding='utf-8')
