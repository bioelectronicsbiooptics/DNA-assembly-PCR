from pathlib import Path
import json
import numpy as np
from numba import njit
names=['DNAdata','Stores','Parallelly','Apple','Orange','Grape']
refs=list(json.loads((Path(__file__).parent/'references.json').read_text()).values())
ref=np.zeros((6,100),np.uint8);lens=np.array(list(map(len,refs)))
for i,s in enumerate(refs):ref[i,:len(s)]=np.frombuffer(s.encode(),np.uint8)
@njit(cache=True)
def mismatch(a,b):
 return np.sum(a!=b)
@njit(cache=True)
def locate(s,pat,start):
 for pos in range(start,len(s)-19):
  mm=0
  for k in range(20):
   if s[pos+k]!=pat[k]:mm+=1
   if mm>2:break
  if mm<=2:return pos
 return -1

@njit(cache=True)
def orient(a,lengths,primer):
 flags=np.zeros((len(a),3),np.int64)
 for i in range(len(a)):
  n=lengths[i]
  if n<20:continue
  f=mismatch(a[i,:20],primer)<=2
  r=np.empty(n,np.uint8)
  for j in range(n):
   b=a[i,n-1-j];r[j]=84 if b==65 else 65 if b==84 else 71 if b==67 else 67 if b==71 else 78
  rev=mismatch(r[:20],primer)<=2
  flags[i,0]=f;flags[i,1]=rev;flags[i,2]=f and rev
  if rev and not f:a[i,:n]=r
 return flags

@njit(cache=True)
def mul(a,b):
    o=0
    while b:
        if b&1:o ^= a
        a <<= 1
        if a&128:a ^= 137
        b >>= 1
    return o

EXP=np.zeros(254,np.int64);LOG=np.full(128,-1,np.int64)
x=1
for i in range(127):EXP[i]=x;LOG[x]=i;x=int(mul(x,2))
EXP[127:]=EXP[:127]

@njit(cache=True)
def ev(v,x):
    o=0
    for a in v:o=mul(o,x)^a
    return o

@njit(cache=True)
def decode(payload):
    # MATLAB GACT pairs, little-endian 7-bit symbols, shortened RS(n,n-2).
    nbits=2*len(payload)
    if nbits%7>1:return payload.copy(),-2
    n=nbits//7
    if n<3 or n>127:return payload.copy(),-2
    bits=np.zeros(nbits,np.int64)
    for i,b in enumerate(payload):
        if b==71:v=0
        elif b==65:v=1
        elif b==67:v=2
        elif b==84:v=3
        else:return payload.copy(),-2
        bits[i*2]=v//2;bits[i*2+1]=v%2
    v=np.zeros(n,np.int64)
    for j in range(n):
        for k in range(7):v[j] |= bits[j*7+k]<<k
    s1=ev(v,2);s2=ev(v,4);status=0
    if s1 or s2:
        if not s1 or not s2:return payload.copy(),-1
        exponent=(LOG[s2]-LOG[s1])%127
        pos=n-1-exponent
        if pos<0 or pos>=n:return payload.copy(),-1
        error=EXP[(LOG[s1]-exponent)%127]
        v[pos] ^= error
        if ev(v,2) or ev(v,4):return payload.copy(),-1
        status=1
    # Preserve the non-code padding bit: it is not protected by RS.
    for j in range(n):
        for k in range(7):bits[j*7+k]=(v[j]>>k)&1
    output=payload.copy();alphabet=np.array([71,65,67,84])
    for j in range(len(payload)):output[j]=alphabet[2*bits[2*j]+bits[2*j+1]]
    return output,status

def validate():
    count=0
    for j in [0,3,4,5]:
        payload=ref[j,20:lens[j]-20].copy();decoded,status=decode(payload)
        assert status==0 and np.array_equal(decoded,payload)
        # Exhaustively inject every nonzero error into every protected symbol.
        bits=[]
        for b in payload:
            v={71:0,65:1,67:2,84:3}[int(b)];bits += [v//2,v%2]
        for sym in range(len(bits)//7):
            for error in range(1,128):
                damaged=bits.copy()
                for k in range(7):damaged[sym*7+k]^=(error>>k)&1
                seq=np.array([b'GACT'[2*damaged[k]+damaged[k+1]] for k in range(0,len(bits),2)],np.uint8)
                restored,flag=decode(seq)
                assert flag==1 and np.array_equal(restored,payload)
                count+=1
    return count


@njit(cache=True)
def mul6(a,b):
    o=0
    while b:
        if b&1:o^=a
        a<<=1
        if a&64:a^=67
        b>>=1
    return o
E6=np.zeros(126,np.int64);L6=np.full(64,-1,np.int64);x=1
for i in range(63):E6[i]=x;L6[x]=i;x=int(mul6(x,2))
E6[63:]=E6[:63]

@njit(cache=True)
def nonnoun(p,j):
    k=40 if j==1 else 80;m=6 if j==1 else 7;n=k+2;period=63 if j==1 else 127
    if len(p)!=(k+2*m)//2:return p.copy(),-2
    bits=np.zeros(len(p)*2,np.int64)
    for i,b in enumerate(p):
        if b==65:v=0
        elif b==84:v=1
        elif b==71:v=2
        elif b==67:v=3
        else:return p.copy(),-2
        bits[2*i]=v//2;bits[2*i+1]=v%2
    v=np.zeros(n,np.int64);v[:k]=bits[:k]
    for q in range(2):
        for t in range(m):v[k+q]|=bits[k+2*t+q]<<t
    s1=0;s2=0
    for a in v:
        if j==1:s1=mul6(s1,2)^a;s2=mul6(s2,4)^a
        else:s1=mul(s1,2)^a;s2=mul(s2,4)^a
    status=0
    if s1 or s2:
        if not s1 or not s2:return p.copy(),-1
        logs=L6 if j==1 else LOG;exps=E6 if j==1 else EXP
        exponent=(logs[s2]-logs[s1])%period;pos=n-1-exponent
        if pos<0 or pos>=n:return p.copy(),-1
        v[pos]^=exps[(logs[s1]-exponent)%period];status=1
    for q in range(k):
        if v[q]>1:return p.copy(),-1
    t1=0;t2=0
    for a in v:
        if j==1:t1=mul6(t1,2)^a;t2=mul6(t2,4)^a
        else:t1=mul(t1,2)^a;t2=mul(t2,4)^a
    if t1 or t2:return p.copy(),-1
    bits[:k]=v[:k]
    for q in range(2):
        for t in range(m):bits[k+2*t+q]=(v[k+q]>>t)&1
    out=p.copy();alphabet=np.array([65,84,71,67])
    for q in range(len(p)):out[q]=alphabet[bits[q*2]*2+bits[q*2+1]]
    return out,status

def tests():
    total=validate()
    for j,k,m in [(1,40,6),(2,80,7)]:
        p=ref[j,20:lens[j]-20].copy();q,flag=nonnoun(p,j);assert flag==0 and np.array_equal(p,q)
        bits=[]
        for b in p:
            x={65:0,84:1,71:2,67:3}[int(b)];bits.extend([x//2,x%2])
        # Every possible single message-bit flip and every nonzero parity-symbol error.
        for pos in range(k+2):
            for error in ([1] if pos<k else range(1,2**m)):
                damaged=bits.copy()
                if pos<k:damaged[pos]^=1
                else:
                    for t in range(m):damaged[k+2*t+pos-k]^=(error>>t)&1
                seq=np.array([b'ATGC'[2*damaged[t]+damaged[t+1]] for t in range(0,len(bits),2)],np.uint8)
                restored,flag=nonnoun(seq,j);assert flag==1 and np.array_equal(restored,p);total+=1
    return total

@njit(cache=True)
def analyze(a,lengths):
    # summary: primer,complete,preExact,preLT2,preLE2,postExact,postLT2,postLE2,
    # all4decodeOK,anyCorrected among complete,strictPostLT2,strictPostLE2
    sums=np.zeros(12,np.int64);terms=np.zeros((3,11),np.int64);words=np.zeros((6,8),np.int64)
    for i in range(len(a)):
        s=a[i,:lengths[i]]
        if len(s)<20 or mismatch(s[:20],ref[0,:20])>2:continue
        sums[0]+=1;prior=0;present=np.zeros(6,np.int64);before=np.full(6,999,np.int64);after=before.copy();flags=np.full(6,-2,np.int64)
        for j in range(6):
            st=0 if j==0 else locate(s,ref[j,:20],max(20,prior) if j<3 else max(120,prior))
            if st<0:continue
            en=locate(s,ref[j,lens[j]-20:lens[j]],st+20)
            if en<0:continue
            present[j]=1;words[j,0]+=1
            if j<3:prior=en+20
            p=s[st+20:en]
            if len(p)!=lens[j]-40:words[j,5]+=1;continue
            before[j]=mismatch(p,ref[j,20:lens[j]-20]);after[j]=before[j]
            if before[j]==0:words[j,1]+=1
            if j==1 or j==2:out,flag=nonnoun(p,j)
            else:out,flag=decode(p)
            flags[j]=flag
            if flag>=0:
                after[j]=mismatch(out,ref[j,20:lens[j]-20]);words[j,2 if flag==0 else 3]+=1
                if after[j]==0:words[j,6]+=1
                if after[j]==0 and before[j]>0:words[j,7]+=1
            else:words[j,4 if flag==-1 else 5]+=1
        for j in range(3,6):
            ids=np.array([0,1,2,j])
            if not np.all(present[ids]):continue
            vals=np.zeros(11,np.int64);vals[0]=1
            for t,limit in enumerate([0,1,2]):
                vals[1+t]=np.all(before[ids]<=limit);vals[4+t]=np.all(after[ids]<=limit)
            vals[7]=np.all(flags[ids]>=0);vals[8]=np.any(flags[ids]==1)
            vals[9]=vals[7] and vals[5];vals[10]=vals[7] and vals[6]
            sums[1:]+=vals;terms[j-3]+=vals
    return sums,terms,words

