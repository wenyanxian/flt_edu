import csv
from math import isfinite
from pathlib import Path
from collections import defaultdict
base=Path(__file__).resolve().parents[2]/'analysis'
def read(file):
 with (base/file).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def save(name,rows):
 out=base/('01_rg' if name=='global18.csv' else '03_lava')
 out.mkdir(parents=True,exist_ok=True)
 with (out/name).open('w',newline='',encoding='utf-8-sig') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def adjust(rows,p,q):
 v=1
 for i,r in reversed(list(enumerate(sorted(rows,key=lambda r:float(r[p])),1))):
  v=min(v,len(rows)*float(r[p])/i);r[q]=v
labels=dict(G741='Coffee_unsweet',G740='Coffee_sweet',G738='Coffee_sweet_minus_unsweet',G858='Tea_unsweet',G857='Tea_sweet',G855='Tea_sweet_minus_unsweet')
import sys
mode=sys.argv[1] if len(sys.argv)>1 else "all"
glob=[]
if mode!="lava":
 for y in ['ses_edu','ses_cog','ses_noncog']:
  for r in read('01_rg/flt_'+y+'/ldsc_hdl_results.csv'):
   x=r['trait1']
   if x not in labels:continue
   rg=float(r['rg'])
   glob.append(dict(X=labels[x],id=x,Y=r['trait2'],method=r['method'],rg=rg,se=r['rg_se'],p=r['rg_p'],original_FDR=r['FDR'],raw_rg=r['rg']))
 for method in set(r['method'] for r in glob):
  g=[r for r in glob if r['method']==method];assert len(g)==18
  adjust(g,'p','BH18')
 expected={(x,y,m) for x in labels for y in ('edu','cog','noncog') for m in ('ldsc','hdl')}
 if len(glob)!=36 or {(r['id'],r['Y'],r['method']) for r in glob}!=expected:
  raise ValueError('Expected 18 unique pairs per method')
 # Only bivariate LDSC intercepts belong in these two reporting columns.
 results={}
 for y in ('edu','cog','noncog'):
  for row in read(f'01_rg/flt_ses_{y}/ldsc/ldsc_results.csv'):
   if row['trait1'] not in labels or row['method']!='ldsc':continue
   key=(row['trait1'],y)
   if row['trait2']!=y or key in results:raise ValueError(f'Invalid LDSC pair {key}')
   results[key]=row
 for r in glob:
  r.update(gcov_int='',gcov_int_se='')
  if r['method']=='hdl':continue
  key=(r['id'],r['Y'])
  row=results[key]
  if float(row['rg'])!=r['rg'] or not all(isfinite(float(row[k])) for k in ('gcov_int','gcov_int_se')) or float(row['gcov_int_se'])<=0:
   raise ValueError(f'Check LDSC output for {key}')
  r.update(gcov_int=row['gcov_int'],gcov_int_se=row['gcov_int_se'])
 save('global18.csv',glob)
 for x in labels:print(x,[(r['Y'],r['method'],round(r['rg'],3)) for r in glob if r['id']==x])
if mode=="global":sys.exit(0)
groups=defaultdict(list)
for folder in ['full']:
 for r in read('03_lava/'+folder+'/bivariate.csv'):
  if r['trait'] not in ('G741','G858'):continue
  assert r['status']=='ok'
  k=(r.get('component','edu'),r['trait'])
  groups[k].append(dict(Y=k[0],X=k[1],**{j:r[j] for j in ['LOC','CHR','START','STOP','rho','rho_lower','rho_upper','p']},original_bonf=r['p_bonf']))
assert len(groups)==6
allrows=sum(groups.values(),[])
adjust(allrows,'p','BH_six')
for r in allrows:r.update(bonf_six=min(1,float(r['p'])*len(allrows)),bonf_all_blocks=min(1,float(r['p'])*2495*6))
s=[]
for (y,x),v in groups.items():
 adjust(v,'p','BH_pair')
 s.append(dict(Y=y,X=x,tested=len(v),**{q:sum(r[q]<.05 for r in v) for q in ['BH_pair','BH_six','bonf_six','bonf_all_blocks']}))
print(len(allrows),s)
save('lava_six.csv',allrows);save('lava_summary.csv',s)
