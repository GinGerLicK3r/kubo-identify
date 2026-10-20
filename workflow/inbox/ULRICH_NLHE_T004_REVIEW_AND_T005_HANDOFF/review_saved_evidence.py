"""Audit already-returned evidence only: no Kubo calls, eigensolves, or response fits."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
os.environ.setdefault('OMP_NUM_THREADS','2')
from pathlib import Path
import numpy as np
import json, hashlib, zipfile, csv, ast
R=Path('/mnt/data/ulrich_t004_review_input')
O=Path('/mnt/data/ULRICH_NLHE_T004_review_T005_proposal')
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p): return json.loads((R/p).read_text())
def load(p):
 with np.load(R/p, allow_pickle=False) as f: return {k:f[k] for k in f.files}
def write(name, obj): (O/name).write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')
def table(name,rows):
 with (O/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def hall(t):
 # trailing a,b,c; direct index exchange written without importing project code
 return t-(t+np.moveaxis(t,(-3,-2,-1),(-1,-3,-2))+np.moveaxis(t,(-3,-2,-1),(-2,-1,-3)))/3
manifest=read('MANIFEST_SHA256.json')
errors=[p for p,h in manifest.items() if not (R/p).exists() or sha(R/p)!=h]
assert not errors
sources=read('source_manifest.json')
serrors=[p for p,h in sources.items() if not (R/'source'/p).exists() or sha(R/'source'/p)!=h]
assert not serrors
with zipfile.ZipFile('/mnt/data/ULRICH_NLHE_T004_return.zip') as z: crc=z.testzip()
assert crc is None
mapping=read('canonical_basis_mapping.json');names=mapping['original_order'];cnames=mapping['canonical_order']
ci=[names.index(n) for n in cnames]
M=np.zeros((len(ci),len(names)))
for j,n in enumerate(names):
 for k,v in mapping['original_column_in_canonical_coordinates'][n].items():M[cnames.index(k),j]=v
rankrows=[];checks=[];ibprows=[];xs={}
reported=read('structural_nullspace.json')['records']
def ranks(key,x):
 scales=np.sqrt(np.mean(x*x,axis=0));a=x/np.where(scales>0,scales,1)
 s=np.linalg.svd(a,compute_uv=False);r=int((s>s[0]*1e-10).sum());cond=float(s[0]/s[r-1])
 b=x[:,ci];bs=np.sqrt(np.mean(b*b,axis=0));sb=np.linalg.svd(b/bs,compute_uv=False)
 rr=reported[key]
 assert r==rr['rank']
 err=float(np.max(np.abs(s-np.asarray(rr['scaled_singular_values']))))
 assert err<1e-10
 rankrows.append(dict(design=key,rows=len(x),rank=r,retained_condition=cond,canonical_rank=int((sb>sb[0]*1e-10).sum()),canonical_condition=float(sb[0]/sb[-1]),singular_value_maxabs_disagreement=err,canonical_map_maxabs=float(np.max(np.abs(b@M-x)))))
for name in ('U1','U2'):
 for n in (64,96):
  key=f'{name}_N{n}';a=load(f'grids/{key}/candidate_tensors.npz');p=load(f'grids/{key}/primitives.npz')
  raw=a['raw'];hh=hall(raw)
  checks.append(dict(design=key,projection_maxabs=float(np.max(np.abs(hh-a['hall']))),scalar_extraction_maxabs=float(np.max(np.abs(hh[...,1,0,0]-a['columns']))),full_canonical_map_maxabs=float(np.max(np.abs(np.einsum('...jabc,jk->...kabc',hh[...,ci,:,:,:],M)-hh)))))
  assert checks[-1]['projection_maxabs']<1e-12 and checks[-1]['full_canonical_map_maxabs']<1e-12
  x=a['columns'].reshape(-1,19);xs[key]=x;ranks(key,x)
  # Rebuild full original candidate tensors from saved primitives, no physics evaluation.
  g=p['metric'][...,0,:,:];om=p['curvature'][...,0,:,:];dg=p['dmetric'];do=p['dcurvature'];v=p['velocities'];he=p['hessians']
  original={k:np.empty((n,n,2,2,2)) for k in names}
  for aa in range(2):
   for b in range(2):
    for c in range(2):
     ij=(...,aa,b,c);d=float(b==c)
     original['G1'][ij]=dg[...,aa,b,c];original['G2'][ij]=(dg[...,b,aa,c]+dg[...,c,aa,b])/2
     original['G3'][ij]=d*(dg[...,0,aa,0]+dg[...,1,aa,1]);original['O1'][ij]=(do[...,b,aa,c]+do[...,c,aa,b])/2
     original['O2'][ij]=d*(do[...,0,aa,0]+do[...,1,aa,1])
     for band,tag in enumerate(('-','+')):
      original[f'G4[{tag}]'][ij]=v[...,band,aa]*g[...,b,c]
      original[f'G5[{tag}]'][ij]=(v[...,band,b]*g[...,aa,c]+v[...,band,c]*g[...,aa,b])/2
      original[f'G6[{tag}]'][ij]=d*np.sum(v[...,band,:]*g[...,aa,:],axis=-1)
      original[f'O3[{tag}]'][ij]=(v[...,band,b]*om[...,aa,c]+v[...,band,c]*om[...,aa,b])/2
      original[f'O4[{tag}]'][ij]=d*np.sum(v[...,band,:]*om[...,aa,:],axis=-1)
      original[f'D1[{tag}]'][ij]=v[...,band,aa]*he[...,band,b,c]
      original[f'D2[{tag}]'][ij]=(v[...,band,b]*he[...,band,aa,c]+v[...,band,c]*he[...,band,aa,b])/2
  rr=np.stack([original[k] for k in names],axis=-4)
  rr=(rr+rr.swapaxes(-1,-2))/2
  checks[-1]['primitive_to_tensor_maxabs']=float(np.max(np.abs(rr-raw)))
  assert checks[-1]['primitive_to_tensor_maxabs']<1e-12
  # Recompute divergences from product fields constructed out of stored g/Omega, F.
  ibp=load(f'IBP_{name}_N{n}.npz');h=2*np.pi/n
  D=lambda val,axis:(np.roll(val,-1,axis=axis)-np.roll(val,1,axis=axis))/(2*h)
  for prefactor in ('gap','band_center'):
   f=p['energies'][...,1]-p['energies'][...,0] if prefactor=='gap' else p['energies'].mean(axis=-1)
   for fam in (0,1,2):
    S=om if fam==2 else g
    T=np.empty((n,n,2,2,2))
    for aa in range(2):
     for b in range(2):
      for c in range(2):
       T[...,aa,b,c]=D(f*S[...,b,c],aa) if fam==0 else (D(f*S[...,aa,c],b)+D(f*S[...,aa,b],c))/2
    H=hall(T);stored=ibp[f'{prefactor}_family{fam}_direct'];expanded=ibp[f'{prefactor}_family{fam}_expanded']
    assert np.max(np.abs(H-stored))<1e-12
    for aa in range(2):
     for b in range(2):
      for c in range(2):
       z=H[...,aa,b,c];rms=float(np.sqrt(np.mean(z*z)));mean=float(z.mean())
       ibprows.append(dict(model=name,N=n,prefactor=prefactor,family=fam,component=f'{aa};{b}{c}',mean=mean,RMS=rms,maxabs=float(np.max(np.abs(z))),reconstruction_maxabs=float(np.max(np.abs(H-stored))),product_RMS=float(np.sqrt(np.mean((z-expanded[...,aa,b,c])**2)))))
       assert abs(mean)<=max(1e-12,1e-10*rms)
for n in (64,96):
 x=np.concatenate([xs[f'{name}_N{n}']/np.sqrt(2*len(xs[f'{name}_N{n}'])) for name in ('U1','U2')])
 ranks(f'combined_N{n}',x)
for h in (.001,.0005):
 a=load(f'local_jet_candidates_h{h}.npz');x=a['columns'].reshape(3,64,19)
 assert np.max(np.abs(hall(a['raw'])-a['hall']))<1e-12
 assert np.max(np.abs(x[:,:,ci]@M-x))<1e-12
 for k in range(3):
  for name,sl in [('full',slice(None)),('first',slice(0,32)),('second',slice(32,64))]:ranks(f'anchor{k}_h{h}_{name}',x[k,sl])
# Existing raw-label cache inspection only
rawrows=[]
for p in sorted((R/'upstream/workflow/outbox/ULRICH_NLHE_T003/arrays').glob('*/arrays.npz')):
 a=load(p.relative_to(R));y=a['hall'];res=np.max(np.abs(y-(2/3)*(a['yxx']-a['xxy'])))
 rawrows.append(dict(case=p.parent.name,projection_maxabs=float(res),RMS=float(np.sqrt(np.mean(y*y))),mean=float(y.mean()),cancellation_index=float(np.mean(np.abs(y))/max(abs(y.mean()),1e-15))))
 assert res==0
# Audit ledger as append-only file; do not change local state.
before=(R/'before/workflow/budget_ledger.csv').read_bytes();after=(R/'live/workflow/budget_ledger.csv').read_bytes()
assert after.startswith(before)
rows=list(csv.DictReader(after.decode().splitlines()))
terminal=[r for r in rows if r['status']!='STARTED']
our=[r for r in terminal if r['task_id']=='ULRICH_NLHE_T004']
task_seconds=sum(float(r['elapsed_seconds'] or 0) for r in our)
summary=read('summary_metrics.json')
assert abs(task_seconds-summary['scientific_test_seconds'])<1e-9
prefix_terminal=[r for r in csv.DictReader(before.decode().splitlines()) if r['status']!='STARTED']
prev=float(prefix_terminal[-1]['project_cumulative_seconds']);cumulative=prev+task_seconds
assert abs(cumulative-summary['project_cumulative_seconds'])<1e-9
# Protected scientific files that are present in this packet.
prior=read('prior_source_hashes.json');available_prior=[p for p in prior if (R/'source'/p).exists()]
assert all(sha(R/'source'/p)==prior[p] for p in available_prior)
# Source import separation without executing project code
modules=['geometry/band_jets.py','validation/structural_identifiability.py','validation/ibp_equivalence.py','benchmarks/ulrich_nlhe/identifiability_grammar.py','benchmarks/ulrich_nlhe/identifiability_run.py']
imports={}
for n in modules:
 t=ast.parse((R/'source/src/qgeom'/n).read_text());im=[]
 for node in ast.walk(t):
  if isinstance(node,ast.ImportFrom):im.append(node.module or '')
  elif isinstance(node,ast.Import):im.extend(k.name for k in node.names)
 imports[n]=im
 assert not any('nonlinear_dc' in k or k.startswith('qgeom.discovery') for k in im)
write('INDEPENDENT_AUDIT.json',dict(archive_sha256=sha('/mnt/data/ULRICH_NLHE_T004_return.zip'),crc_error=crc,manifest_files_verified=len(manifest),execution_manifest_files_verified=len(sources),protected_scientific_files_verified=len(available_prior),manifest_errors=errors,source_errors=serrors,rank_designs_recalculated=len(rankrows),ranks=sorted(set(r['rank'] for r in rankrows)),canonical_ranks=sorted(set(r['canonical_rank'] for r in rankrows)),maximum_rank_spectrum_disagreement=max(r['singular_value_maxabs_disagreement'] for r in rankrows),maximum_canonical_map_error=max(r['canonical_map_maxabs'] for r in rankrows),geometry_reconstructions=checks,IBP_components_recalculated=len(ibprows),maximum_IBP_mean=max(abs(r['mean']) for r in ibprows),maximum_IBP_pointwise_value=max(r['maxabs'] for r in ibprows),raw_caches_recalculated=len(rawrows),task_seconds=task_seconds,cumulative_seconds=cumulative,remaining_seconds=900-cumulative,ledger_prefix_preserved=True,imports=imports,limits='Audit of saved arrays and source only; no new Kubo labels, Hamiltonian eigensolves, source-physics experiments, response fitting, or local test-suite execution. Historical protected output hashes outside this packet were not independently checked.'))
table('recalculated_ranks.csv',rankrows);table('recalculated_ibp.csv',ibprows);table('recalculated_raw_cache_summaries.csv',rawrows)
print(json.dumps({k:v for k,v in json.loads((O/'INDEPENDENT_AUDIT.json').read_text()).items() if k not in ('imports','geometry_reconstructions')},indent=2))
