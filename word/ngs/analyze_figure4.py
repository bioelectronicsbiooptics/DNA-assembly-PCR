"""Figure 4 D/E/F: paired FASTQ -> observed architectures, edit counts, recovery.

Uses the supplied word references and the previously validated, word-specific RS
codec. No reference-guided repair is performed. See README.md for denominators.
"""
from pathlib import Path
import argparse, csv, hashlib, json, os, subprocess, sys, time
from collections import Counter
import numpy as np
import edlib
from numba import njit
from codec import ref, lens, refs, names, mismatch, locate, orient, decode, nonnoun, analyze, tests

DEFAULT_INPUT = Path(__file__).resolve().parents[3] / 'NCBI'
LOCAL_DEPS = Path(__file__).parents[1]/'.work/direction_fix/deps'
LABELS = {'F2':'4-1', 'F3':'4-2', 'F4':'4-3', 'FM':'Mix'}
FULL = [''.join(refs[:3])+refs[j] for j in range(3,6)]

@njit(cache=True)
def classify(a, lengths):
    # status, base-7 architecture, terminal index, span end, exact mask, ECC mask
    rows=np.zeros((len(a),6),np.int64)
    for i in range(len(a)):
        s=a[i,:lengths[i]]
        if len(s)<20 or mismatch(s[:20],ref[0,:20])>2:continue
        rows[i,0]=1  # primer-positive, unresolved until all criteria pass
        ids=np.zeros(8,np.int64);sts=ids.copy();ens=ids.copy();n=0;amb=False
        # All six forward anchors searched independently at every position.
        for pos in range(len(s)-19):
            for j in range(6):
                mm=0
                for k in range(20):
                    if s[pos+k]!=ref[j,k]:mm+=1
                    if mm>2:break
                if mm>2:continue
                end=-1;hits=0
                # Broad 40..140 nt word span, independent of the expected order.
                next_start=locate(s,ref[j,:20],pos+20)
                stop=min(len(s)-19,pos+121)
                if next_start>=0:stop=min(stop,next_start-19)
                for ep in range(pos+20,stop):
                    mm2=0
                    for k in range(20):
                        if s[ep+k]!=ref[j,lens[j]-20+k]:mm2+=1
                        if mm2>2:break
                    if mm2<=2:end=ep+20;hits+=1
                if hits>1:amb=True
                if hits!=1:continue
                if n==8:amb=True;continue
                ids[n]=j;sts[n]=pos;ens[n]=end;n+=1
        if amb or n<2 or ids[0]!=0 or sts[0]!=0:continue
        contiguous=True
        for k in range(1,n):
            if sts[k]<ens[k-1] or sts[k]-ens[k-1]>3:contiguous=False
        if not contiguous or ids[n-1]<3:continue
        # No unassigned long segment after the terminal module.
        if len(s)-ens[n-1]>15:continue
        code=0
        for k in range(n):code=code*7+ids[k]+1
        rows[i,1]=code;rows[i,2]=ids[n-1]-3;rows[i,3]=ens[n-1]
        canonical=n==4 and ids[0]==0 and ids[1]==1 and ids[2]==2
        rows[i,0]=2 if canonical else 3
        if not canonical:continue
        exact=True;corrected=True
        for k in range(n):
            j=ids[k];p=s[sts[k]+20:ens[k]-20]
            if len(p)!=lens[j]-40:
                exact=False;corrected=False;continue
            if mismatch(p,ref[j,20:lens[j]-20])!=0:exact=False
            out,flag=nonnoun(p,j) if j==1 or j==2 else decode(p)
            if flag<0 or mismatch(out,ref[j,20:lens[j]-20])!=0:corrected=False
        bit=1<<(ids[n-1]-3)
        if exact:rows[i,4]=bit
        if corrected:rows[i,5]=bit
    return rows

def architecture(code):
    ids=[]
    while code:ids.append(code%7-1);code//=7
    return [names[i] for i in ids[::-1]]

def start_trim(path, logfile):
    env=os.environ.copy()
    if LOCAL_DEPS.exists():env['PYTHONPATH']=str(LOCAL_DEPS)+os.pathsep+env.get('PYTHONPATH','')
    log=open(logfile,'w')
    cmd=[sys.executable,'-m','cutadapt','-a','AGATCGGAAGAGC','-O','6','-e','0.1','--no-indels','-j','2',str(path)]
    return subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=log,env=env),log

def read_batch(stream,size):
    ids=[];seq=[]
    for _ in range(size):
        h=stream.readline()
        if not h:break
        s=stream.readline().strip();p=stream.readline();q=stream.readline().strip()
        if not(h.startswith(b'@') and p.startswith(b'+') and len(s)==len(q)):raise ValueError('Malformed FASTQ')
        key=h.split()[0]
        if key.endswith((b'/1',b'/2')):key=key[:-2]
        ids.append(key);seq.append(s)
    ls=np.array([len(s) for s in seq],np.int64)
    a=np.zeros((len(seq),max(20,int(ls.max()) if len(ls) else 20)),np.uint8)
    for i,s in enumerate(seq):a[i,:len(s)]=np.frombuffer(s,np.uint8)
    return ids,a,ls

def run_sample(sample,src,out,limit=0):
    t=time.time(); procs=[start_trim(src/f'{sample}_{m}.fastq.gz',out/f'{sample}_{m}_cutadapt.log')for m in (1,2)]
    statuses=np.zeros(4,np.int64);pairs=np.zeros((8,8),np.int64);arch=Counter();hist=[Counter()for _ in range(3)]
    legacy=np.zeros(12,np.int64);legacy_terms=np.zeros((3,11),np.int64);orients=np.zeros(3,np.int64)
    npairs=0;examples={};mate_before=np.zeros(3,np.int64);mate_after=mate_before.copy()
    try:
        while True:
            size=min(20000,limit-npairs) if limit else 20000
            if size<=0:break
            b=[read_batch(p.stdout,size)for p,l in procs]
            if b[0][0]!=b[1][0]:raise ValueError('R1/R2 IDs or record counts differ')
            if not b[0][0]:break
            rr=[]
            for ids,a,ls in b:
                orients+=orient(a,ls,ref[0,:20]).sum(axis=0)
                su,te,wo=analyze(a,ls);legacy+=su;legacy_terms+=te
                r=classify(a,ls);rr.append(r)
                statuses+=np.bincount(r[:,0],minlength=4)
                codes,cnt=np.unique(r[r[:,0]>=2,1],return_counts=True)
                arch.update(dict(zip(map(int,codes),map(int,cnt))))
                for j in range(3):
                    mate_before[j]+=np.count_nonzero(r[:,4]&(1<<j));mate_after[j]+=np.count_nonzero(r[:,5]&(1<<j))
                # Full anchored span includes primers. Edit distance counts all S/I/D.
                # Reuse identical sequences within a batch, without dropping abundance.
                for j in range(3):
                    ix=np.flatnonzero((r[:,0]==2)&(r[:,2]==j))
                    unique=Counter(a[i,:r[i,3]].tobytes()for i in ix)
                    for seq,n in unique.items():
                        dist=edlib.align(seq,FULL[j].encode(),mode='NW',task='distance')['editDistance']
                        hist[j][dist]+=n
                for i in np.flatnonzero(r[:,0]==3):
                    code=int(r[i,1])
                    if code not in examples:examples[code]=a[i,:r[i,3]].tobytes().decode()
            pre=rr[0][:,4]|rr[1][:,4];post=rr[0][:,5]|rr[1][:,5]
            pairs+=np.bincount(pre*8+post,minlength=64).reshape(8,8)
            npairs+=len(b[0][0])
            if npairs%400000==0:print(sample,npairs,'pairs',round(time.time()-t,1),'s',flush=True)
    finally:
        for p,log in procs:
            if limit:p.terminate()
            rc=p.wait();log.close()
            if not limit and rc!=0:raise RuntimeError('cutadapt failed')
    result=dict(sample=sample,label=LABELS[sample],read_pairs=npairs,total_reads=npairs*2,
        status_counts=dict(zip(['no_start_primer','unresolved','canonical','noncanonical'],map(int,statuses))),
        orientation_counts=orients.tolist(),legacy_summary=legacy.tolist(),legacy_terminal=legacy_terms.tolist(),
        architectures=[dict(code=c,words=architecture(c),reads=n)for c,n in arch.most_common()],
        edit_histograms={names[j+3]:dict(sorted(hist[j].items()))for j in range(3)},
        pair_outcomes=pairs.tolist(),canonical_exact_reads=mate_before.tolist(),canonical_ecc_exact_reads=mate_after.tolist(),
        noncanonical_examples=examples,elapsed_seconds=time.time()-t)
    assert sum(statuses)==npairs*2 and pairs.sum()==npairs
    assert sum(sum(x.values())for x in hist)==statuses[2]
    (out/f'{sample}.json').write_text(json.dumps(result,indent=2))
    print(sample,'DONE',result['status_counts'],'seconds',round(time.time()-t,1),flush=True)
    return result

def synthetic_tests():
    cases=[]
    def add(seq,stat,words):cases.append((seq,stat,words))
    for j in range(3,6):
        full=''.join(refs[:3])+refs[j]
        add(full,2,[0,1,2,j]);add(full.translate(str.maketrans('ATGC','TACG'))[::-1],2,[0,1,2,j])
        add(refs[0]+refs[2]+refs[j],3,[0,2,j])
        add(refs[0]+refs[2]+refs[1]+refs[j],3,[0,2,1,j])
        add(refs[0]+refs[1]+refs[1]+refs[2]+refs[j],3,[0,1,1,2,j])
        add(full[:-35],1,[])
        # An unrecognized module must not be called a missing module.
        add(refs[0]+'N'*len(refs[1])+refs[2]+refs[j],1,[])
    for seq,stat,words in cases:
        a=np.frombuffer(seq.encode(),np.uint8).copy()[None,:];ls=np.array([len(seq)])
        orient(a,ls,ref[0,:20]);r=classify(a,ls)[0]
        assert r[0]==stat,(stat,r,words)
        if stat>=2:assert architecture(int(r[1]))==[names[j]for j in words]
    assert edlib.align(b'ACGTT',b'ACTT',task='distance')['editDistance']==1
    return dict(rs_injection_checks=tests(),architecture_orientation_checks=len(cases),edit_distance_checks=1)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input-dir',type=Path,default=Path(DEFAULT_INPUT));ap.add_argument('--output-dir',type=Path,default=Path(__file__).parent/'results');ap.add_argument('--samples',nargs='+',default=list(LABELS));ap.add_argument('--limit-pairs',type=int,default=0);ap.add_argument('--tests-only',action='store_true');args=ap.parse_args()
    args.output_dir.mkdir(parents=True,exist_ok=True)
    checks=synthetic_tests();print('CHECKS',checks,flush=True)
    (args.output_dir/'checks.json').write_text(json.dumps(checks,indent=2))
    if args.tests_only:return
    manifest={'input_dir':str(args.input_dir),'limit_pairs':args.limit_pairs,'inputs':[],'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    for sample in args.samples:
        for mate in (1,2):
            f=args.input_dir/f'{sample}_{mate}.fastq.gz';h=hashlib.sha256()
            with open(f,'rb')as stream:
                for block in iter(lambda:stream.read(8*1024*1024),b''):h.update(block)
            manifest['inputs'].append(dict(path=str(f),bytes=f.stat().st_size,sha256=h.hexdigest()))
        run_sample(sample,args.input_dir,args.output_dir,args.limit_pairs)
    (args.output_dir/'manifest.json').write_text(json.dumps(manifest,indent=2))

if __name__=='__main__':main()
