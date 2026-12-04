"""Restore the historical relative source layout with explicit private roots.
This command writes source files only; it does not execute scientific analyses.
"""
from pathlib import Path
import argparse,json,re
p=argparse.ArgumentParser()
p.add_argument('--root',required=True,help='New private analysis root; never use the original frozen tree')
p.add_argument('--abc-atlas-root')
p.add_argument('--prior-source-root',help='Earlier stage0 acquisition root, if preprocessing is required')
p.add_argument('--python-extra-lib',default='',help='Optional local Python library directory')
p.add_argument('--result',type=int,choices=range(1,7))
a=p.parse_args();repo=Path(__file__).resolve().parents[2];root=Path(a.root).resolve()
if root==repo or repo in root.parents:raise SystemExit('Choose a private root outside this repository.')
mp=json.loads((repo/'docs/MATERIALIZATION_MAP.json').read_text())
values={'@AD8_ROOT@':root.as_posix(),'@ABC_ATLAS_ROOT@':Path(a.abc_atlas_root).resolve().as_posix() if a.abc_atlas_root else None,'@AD6_ROOT@':Path(a.abc_atlas_root).resolve().parent.as_posix() if a.abc_atlas_root else None,'@PYTHON_EXTRA_LIB@':a.python_extra_lib.replace('\\','/'),'@PREPROCESS_EXTERNAL_01_0@':Path(a.prior_source_root).resolve().as_posix() if a.prior_source_root else None}
plan=[]
for x in mp:
 if a.result and not x['repository_path'].split('/')[1].startswith('Result'+str(a.result)+'_'):continue
 dest=root/x['destination'];text=(repo/x['repository_path']).read_text(encoding='utf8')
 if not dest.resolve().is_relative_to(root):raise SystemExit('Invalid destination')
 if dest.exists():raise SystemExit('Refusing to overwrite '+str(dest))
 for tok in x['tokens']:
  v=values.get(tok)
  if v is None:continue # optional source roots remain explicit unresolved tokens
  if any(c in v for c in ['"',"'",'\n','\r']):raise SystemExit('Path contains a source-string delimiter')
  text=text.replace(tok,v)
 plan.append((dest,text))
for dest,text in plan:dest.parent.mkdir(parents=True,exist_ok=True);dest.write_text(text,encoding='utf8',newline='\n')
print('Materialized',len(plan),'sources. No analysis was executed.')
unresolved=sorted({t for _,text in plan for t in re.findall(r'@[A-Z0-9_]+@',text)})
if unresolved:print('Optional paths requiring configuration:',', '.join(unresolved))
