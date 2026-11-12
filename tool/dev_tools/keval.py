# quick k-mer based eval: genome fraction, contig k-mers not in refs, chimeric/noncolinear contigs
import sys, glob, os, numpy as np
K=31
LUT=np.full(256,255,np.uint8)
for i,c in enumerate(b'ACGT'): LUT[c]=i
def readfa(p):
    name=None;seq=[]
    for l in open(p):
        if l[0]=='>':
            if name: yield name,''.join(seq)
            name=l[1:].split()[0];seq=[]
        else: seq.append(l.strip())
    if name: yield name,''.join(seq)
def kmers(s):
    a=LUT[np.frombuffer(s.upper().encode(),np.uint8)]
    n=len(a)-K+1
    if n<=0: return np.zeros(0,np.uint64),np.zeros(0,bool)
    bad=(a==255); a=np.where(bad,0,a).astype(np.uint64)
    f=np.zeros(n,np.uint64); r=np.zeros(n,np.uint64)
    for i in range(K):
        f=(f<<np.uint64(2))|a[i:i+n]
        r=r|((np.uint64(3)-a[i:i+n])<<np.uint64(2*i))
    badc=np.convolve(bad.astype(int),np.ones(K,int),'valid')>0
    return np.minimum(f,r),~badc
refdir=sys.argv[2]
rk=[];rid=[];rpos=[];names=[];glen=[]
for gi,p in enumerate(sorted(glob.glob(refdir+'/*.fna'))):
    names.append(os.path.basename(p)); tl=0
    for n,s in readfa(p):
        k,ok=kmers(s); rk.append(k[ok]); rid.append(np.full(ok.sum(),gi,np.int32)); rpos.append(np.nonzero(ok)[0]+tl); tl+=len(s)
    glen.append(tl)
rk=np.concatenate(rk);rid=np.concatenate(rid);rpos=np.concatenate(rpos)
o=np.argsort(rk);rk=rk[o];rid=rid[o];rpos=rpos[o]
ck=[];nbad=0;tot=0;chim=0;nc=0;clen=0
for n,s in readfa(sys.argv[1]):
    if len(s)<500: continue
    nc+=1;clen+=len(s)
    k,ok=kmers(s);k=k[ok];ck.append(k)
    i=np.searchsorted(rk,k);i[i>=len(rk)]=0;hit=rk[i]==k
    tot+=len(k);nbad+=(~hit).sum()
    ids=rid[i[hit]]
    if len(ids)==0: continue
    u,c=np.unique(ids,return_counts=True)
    if len(u)>1 and np.sort(c)[-2]>=50: chim+=1
ck=np.unique(np.concatenate(ck))
present=np.isin(rk,ck)
print('contigs>=500',nc,'len',clen,'chimeric(>=50kmers 2nd genome)',chim,'nonref kmer frac %.5f'%(nbad/max(tot,1)))
gf=[]
for gi,nm in enumerate(names):
    m=rid==gi; f=present[m].mean(); gf.append(f); print('  %-30s GF(kmer) %.3f'%(nm,f))
print('mean GF %.4f'%np.mean(gf))
