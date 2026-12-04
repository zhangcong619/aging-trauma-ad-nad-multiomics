"""Export the final displayed supplement tables without fitting models."""
from pathlib import Path
import argparse,json,csv
p=argparse.ArgumentParser();p.add_argument('--out',required=True);a=p.parse_args()
repo=Path(__file__).resolve().parents[2];out=Path(a.out).resolve();out.mkdir(parents=True,exist_ok=True)
data=json.loads((repo/'data/frozen_summary/final_table_data.json').read_text(encoding='utf8'))
manifest=[]
for key,t in data.items():
 dest=out/('Table_S'+str(key)+'.csv')
 if dest.exists():raise SystemExit('Refusing to overwrite '+str(dest))
 with dest.open('w',encoding='utf8',newline='') as f:
  w=csv.writer(f);w.writerow(t['headers']);w.writerows(t['rows'])
 manifest.append({'table':key,'title':t['title'],'file':dest.name,'note':t.get('note',''),'sources':t.get('sources',[])})
(out/'TABLE_LEGENDS_AND_SOURCES.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf8')
print('Exported',len(manifest),'final displayed tables/subtables. No model was fitted.')
