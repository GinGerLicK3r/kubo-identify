"""Administrative preflight only: no numerical imports or scientific execution."""
from pathlib import Path
import gzip
import hashlib
import json
import shutil
import subprocess
import zipfile
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[1]
TASK = 'QGEOM_BASELINE_NLOM_T001'
WORK = ROOT/'workflow/work'/TASK
INBOX = ROOT/'workflow/inbox'/TASK

def digest(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()

def save(p, obj):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(obj, indent=2)+'\n', encoding='utf-8')

def git(*args):
    return subprocess.check_output(['git', *args], cwd=ROOT).decode('utf-8')

def main():
    WORK.mkdir(parents=True, exist_ok=False)
    INBOX.mkdir(parents=True, exist_ok=False)
    zpath = Path('D:/downloads D/QGEOM_BASELINE_AND_NLOM_QM_T001_HANDOFF.zip')
    with zipfile.ZipFile(zpath) as z:
        for name in z.namelist():
            if name.endswith('/'): continue
            rel = Path(*Path(name).parts[1:])
            target = (INBOX/rel).resolve()
            if not target.is_relative_to(INBOX.resolve()): raise ValueError('Unsafe ZIP path')
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(z.read(name))
    manifest = json.loads((INBOX/'MANIFEST_SHA256.json').read_text(encoding='utf-8'))
    save(WORK/'handoff_identity.json', dict(zip_sha256=digest(zpath), manifest=manifest,
         extracted={p.name:digest(p) for p in INBOX.iterdir() if p.is_file()}))
    before = WORK/'before'; before.mkdir()
    for name, args in [('status.txt',('status','--porcelain=v1','--untracked-files=all')),
                       ('unstaged.patch',('diff',)),('staged.patch',('diff','--cached'))]:
        (before/name).write_text(git(*args), encoding='utf-8')
    save(before/'git.json',dict(cwd=str(ROOT),root=git('rev-parse','--show-toplevel').strip(),
         branch=git('branch','--show-current').strip(),head=git('rev-parse','HEAD').strip(),
         remotes=git('remote','-v'),timestamp=datetime.now(timezone.utc).isoformat()))
    for f in ['AGENTS.md','workflow/state.json','workflow/budget_ledger.csv','scripts/run_framework_checks.py']:
        p=before/f;p.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/f,p)
    status=git('status','--porcelain=v1','--untracked-files=all').splitlines()
    prior_roots=[ROOT/'workflow/outbox'/n for n in ['ULRICH_NLHE_T009','ULRICH_NLHE_T008',
                 'ULRICH_NLHE_T007S_CACHE_REPAIR','ULRICH_NLHE_T007S']]
    scoped=[]; classified=[]
    for line in status:
        rel=line[3:].strip('"')
        if rel=='scripts/prepare_nlom.py': continue
        p=ROOT/rel
        source=rel.startswith(('src/','tests/','configs/','docs/','scripts/')) or rel in ['AGENTS.md','workflow/state.json','workflow/budget_ledger.csv']
        if not source:
            classified.append(dict(path=rel,kind='historical local evidence; unstaged'))
            continue
        h=digest(p); matches=[]
        for base in prior_roots:
            for folder in ['current_source','live','']:
                q=base/folder/rel
                if q.is_file() and digest(q)==h: matches.append(q.relative_to(ROOT).as_posix())
        if not matches: raise RuntimeError('Unexplained dirty source: '+rel)
        scoped.append(rel);classified.append(dict(path=rel,sha256=h,prior_identical_snapshots=matches))
    save(WORK/'dirty_path_review.json',dict(scoped_preservation_paths=scoped,paths=classified,
         rationale='All staged prior-task source/workflow bytes match immutable prior return snapshots; evidence remains local.'))
    protected={}
    for name in ['src','configs','results','output','workflow/outbox']:
        for p in (ROOT/name).rglob('*'):
            if p.is_file() and '__pycache__' not in p.parts:
                protected[p.relative_to(ROOT).as_posix()]=digest(p)
    with gzip.open(WORK/'protected_before.json.gz','wt',encoding='utf-8') as f:json.dump(protected,f,sort_keys=True)
    print(json.dumps(dict(preservation_paths=scoped,protected_files=len(protected),handoff_sha256=digest(zpath)),indent=2))

if __name__=='__main__': main()
