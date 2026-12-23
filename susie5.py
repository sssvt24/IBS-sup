import csv,sys,os,numpy as np,collections,pathlib
P=pathlib.Path
dir=P(__file__).resolve().parent
os.chdir(dir)
ref=sys.argv[1] if len(sys.argv)>1 else 'D:/g1000_eur/g1000_eur'
genes=sys.argv[2:] or ['HGF','HPGDS','BID','FABP5','SAMD9L']
D={g:list(csv.DictReader(open(dir/(g+'_coloc_primary_shared.csv')))) for g in genes}
ids={r['rsid.protein'].encode() for d in D.values() for r in d}
n=sum(1 for _ in open(ref+'.fam'));nb=(n+3)//4
assert n==503
bed=open(ref+'.bed','rb');assert bed.read(3)==b'\x6c\x1b\x01'
B={}
with open(ref+'.bim','rb') as f:
 i=0
 while True:
  block=f.read(8*1024*1024)
  if not block:break
  if not block.endswith(b'\n'):block+=f.readline()
  if int(block.split(b'\t',1)[0])>max(int(d[0]['chrom.protein']) for d in D.values()):break
  for offset,line in enumerate(block.splitlines()):
   rs=line.split(b'\t',2)[1]
   if rs in ids:B[rs.decode()]=(i+offset,line.decode().split())
  i+=block.count(b'\n')
  if i%3000000<300000:print(i,len(B),flush=True)
print('matched',len(B),flush=True)
for gene,d in D.items():
 seen=collections.Counter(r['rsid.protein'] for r in d)
 for r in d:
  rs=r['rsid.protein'];r['status']='unmatched'
  if rs not in B:continue
  i,(c,_,_,bp,a,b)=B[rs]
  if seen[rs]!=1 or c!=r['chrom.protein'] or rs not in r['rsid.ibs'].replace(';',',').split(','):r['status']='ID';continue
  if {a,b}!={r['a0.protein'],r['a1.protein']} or {a,b}!={r['a0.ibs'],r['a1.ibs']}:r['status']='alleles';continue
  if a+b in ['AT','TA','GC','CG']:r['status']='palindromic';continue
  bed.seek(3+nb*i)
  u=np.frombuffer(bed.read(nb),dtype=np.uint8)
  x=np.array([2.,np.nan,1.,0.])[((u[:,None]>>np.arange(0,8,2))&3).ravel()[:n]]
  fr=np.nanmean(x)/2
  r.update(A1=a,A2=b,ref_af=fr)
  freq=[fr]
  for t in ['protein','ibs']:
   sign=1 if a==r['a1.'+t] else -1
   r['z_'+t]=sign*float(r['beta.'+t])/float(r['se.'+t])
   freq.append(float(r['eaf.'+t]) if sign==1 else 1-float(r['eaf.'+t]))
  if min(freq)<.01 or max(freq)>.99:r['status']='MAF';continue
  if max(freq)-min(freq)>.1:r['status']='AF_difference';continue
  x[np.isnan(x)]=2*fr
  r['status']='keep';r['X']=x
 keep=[r for r in d if r['status']=='keep']
 X=np.stack([r.pop('X') for r in keep])
 with open(gene+'_qc.csv','w',newline='') as fp:
  w=csv.DictWriter(fp,list(dict.fromkeys(k for r in d for k in r)));w.writeheader();w.writerows(d)
 print(gene,collections.Counter(r['status'] for r in d),flush=True)
 for t in ['protein','ibs']:
  for v in (d,keep):
   r=min(v,key=lambda r:float(r['pval.'+t]));print(t,r['rsid.protein'],r['pval.'+t],r['status'],flush=True)
 X-=X.mean(axis=1)[:,None];X/=np.linalg.norm(X,axis=1)[:,None]
 (X@X.T).astype('<f8').tofile(gene+'.bin')
