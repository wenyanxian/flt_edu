# Read selected eQTLGen sparse BESD probes once (type 3, little endian).
from pathlib import Path
import struct,collections
d=Path(__file__).resolve().parents[2]/'analysis/12_coloc/four/raw'
p=next((Path(__file__).resolve().parents[4]/'data/gwas/eqtl/eqtlgen_v1').glob('*.besd'))
genes={'ENSG00000081189':'MEF2C','ENSG00000077458':'FAM76B','ENSG00000166037':'CEP57','ENSG00000087053':'MTMR2'}
rows=collections.defaultdict(list)
with p.open('rb') as h:
 def get(n,t,at):
  h.seek(at)
  return struct.unpack('<%d%s'%(n,t),h.read(n*struct.calcsize('<'+t)))
 typ,_,ns,np=get(4,'i',0)
 assert typ==3
 total,=get(1,'Q',64)
 off=get(2*np+1,'Q',72)
 start=72+8*len(off)
 assert off[-1]==total and start+8*total==p.stat().st_size
 for i,line in enumerate(p.with_suffix('.epi').open()):
  probe=line.split()[1]
  if probe not in genes:continue
  a,b,c=off[2*i:2*i+3];n=b-a
  idx=get(n,'I',start+4*a)
  assert n==c-b and idx==get(n,'I',start+4*b)
  vals=get(2*n,'f',start+4*(total+a))
  for j,k in enumerate(idx):rows[k].append((probe,vals[j],vals[n+j]))
out=collections.defaultdict(list)
for k,line in enumerate(p.with_suffix('.esi').open()):
 if k in rows:
  ch,snp,_,bp,a,b,f=line.split()
  for probe,beta,se in rows[k]:out[probe].append([snp,ch,bp,a,b,f,probe,beta,se])
assert len(out)==4
for probe,records in out.items():
 with (d/(genes[probe]+'.blood.tsv')).open('w') as h:
  print('SNP Chr BP A1 A2 Freq Probe b SE'.replace(' ','\t'),file=h)
  for r in records:print(*r,sep='\t',file=h)
 print(probe,len(records))
