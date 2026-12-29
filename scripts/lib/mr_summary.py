import sys
if sys.argv[1:] not in (["uvmr"],["compare"]):
 raise SystemExit("Use uvmr or compare")
only=sys.argv[1]=="uvmr"
import csv
from pathlib import Path
root=Path(__file__).resolve().parents[2]/'analysis'
out=root/('05_uvmr' if only else '06_mrlap')
out.mkdir(exist_ok=True)
def read(p):
 with p.open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def save(name,rows):
 with (out/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def val(x,s=1):
 return s*float(x) if x not in ('','NA',None) else ''
def lookup(rows):
 d={(r['exposure'],r['outcome']):r for r in rows}
 assert len(d)==len(rows)
 return d
rows=[];methods=[]
for y in ['edu','cog','noncog']:
 folder='flt_ses_'+y
 u=root/'05_uvmr'/folder
 mr=read(u/'uvmr_results.csv')
 primary=lookup([r for r in mr if r['primary']=='TRUE'])
 sens=lookup(read(u/'uvmr_sensitivity_table.csv'))
 lap={} if only else lookup([dict(r,exposure=r['exposure_key'].split('/')[-1],outcome=r['outcome_key'].split('/')[-1]) for r in read(root/'06_mrlap'/folder/'mrlap_results.csv')])
 for r in read(u/'uvmr_bidirectional.csv'):
  x=r['trait1_key'].split('/')[-1]
  if x not in ('G741','G858','G740','G857','G738','G855'):continue
  sign=-1 if x in ['G738','G855'] else 1
  for dr,e,o in [('forward',x,y),('reverse',y,x)]:
   k=(e,o);a=primary.get(k,{});b=sens.get(k,{});c=lap.get(k,{})
   assert (r[dr+'_status']=='ok')==bool(a)
   if a:assert float(a['b'])==float(r[dr+'_b'])
   row=dict(exposure=e,outcome=o,FLT=x,Y=y,direction='FLT_to_EA' if e==x else 'EA_to_FLT',sign_multiplier=sign,status=r[dr+'_status'],reason=r[dr+'_message'],method=r[dr+'_method'],nIV=r[dr+'_nsnp'],beta=val(a.get('b'),sign),lo=val(a.get('beta_low' if sign==1 else 'beta_high'),sign),hi=val(a.get('beta_high' if sign==1 else 'beta_low'),sign),p=a.get('pval',''),original_FDR=a.get('FDR',''),F_min=a.get('F_min',''),F_mean=a.get('F_mean',''))
   row.update({i:b.get(i,'') for i in ['ivw_Q','ivw_Q_df','ivw_Q_pval','egger_pval','steiger_status','supports_direction']})
   row['MRlap_beta_std']=val(c.get('corrected_effect'),sign)
   row.update({'MRlap_'+i:c.get(i,'') for i in ['m_IVs','corrected_effect_se','corrected_effect_p','corrected_FDR','valid_correction','exploratory']})
   rows.append(row)
   for m in mr:
    if (m['exposure'],m['outcome'])==k:methods.append(dict(m,sign_multiplier=sign,beta_aligned=val(m['b'],sign)))
assert len(rows)==len({(x['exposure'],x['outcome']) for x in rows})==36
for direction in ('FLT_to_EA','EA_to_FLT'):
 sub=sorted([r for r in rows if r['direction']==direction and r['method']=='Inverse variance weighted'],key=lambda r:float(r['p']))
 q=1
 for i,r in reversed(list(enumerate(sub,1))):
  q=min(q,18*float(r['p'])/i);r['BH18_IVW']=q
for r in rows:r.setdefault('BH18_IVW','')
save('uvmr36_only.csv' if only else 'uvmr36.csv',rows);save('uvmr_methods.csv',methods)
for x in rows:
 if x['FLT'] in ('G741','G858') or not x['nIV'] or x['nIV']=='1':
  print(*[x[i] for i in ['exposure','outcome','nIV','method','reason']],*[format(float(x[i]),'.3g') if x[i] not in ('','NA') else '-' for i in ['beta','lo','hi','p','original_FDR','ivw_Q_pval','egger_pval','F_min']],x['steiger_status'])
