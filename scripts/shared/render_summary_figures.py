"""Replay corrected Figures1-3/S1-S3 from public aggregate summaries only."""
from pathlib import Path
import argparse,shutil,runpy
p=argparse.ArgumentParser();p.add_argument('--out',required=True);a=p.parse_args()
repo=Path(__file__).resolve().parents[2];out=Path(a.out).resolve()
if out==repo or repo in out.parents:raise SystemExit('Choose an output directory outside the repository.')
out.mkdir(parents=True,exist_ok=True)
for f in (repo/'data/frozen_summary').iterdir():
 if f.name.startswith('Stage3_5_') or f.name=='verified_DATA614_interaction_summary.csv':
  target=out/f.name
  if target.exists() and target.read_bytes()!=f.read_bytes():raise SystemExit('Refusing conflicting input '+str(target))
  shutil.copy2(f,target)
source=repo/'scripts/Result3_CrossDisease/plot_figures123.py';text=source.read_text(encoding='utf8').replace('@PYTHON_EXTRA_LIB@','')
compiled=compile(text,str(source),'exec');exec(compiled,{'__name__':'__main__','__file__':str(out/'plot_figures123.py')})
