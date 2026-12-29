"""Bit-parallel comparison for the two listed EPFL voter BLIFs."""
import sys
from pathlib import Path


def read(name):
    rows={};n=None
    t=Path(name).read_text().replace('\\\n',' ').splitlines()
    model='';inputs=[];outputs=[]
    for s in t:
        s=s.partition('#')[0].strip()
        if not s:continue
        x=s.split()
        if s.startswith('.'):
            if x[0]=='.names':
                n=x[-1];rows[n]=(tuple(x[1:-1]),[])
            elif x[0]=='.inputs':inputs+=x[1:]
            elif x[0]=='.outputs':outputs+=x[1:]
            elif x[0]=='.model':model=x[1]
        else:
            rows[n][1].append((x[0]if len(x)>1 else'',int(x[-1])))
    return model,inputs,outputs,rows
import random,time
def load(path):
 m,x,y,rows=read(path)
 numbers={p:i for i,p in enumerate(x)}
 ops=[]
 for node,(parents,cubes)in rows.items():
  numbers[node]=len(numbers)
  bits=[tuple(i for i,b in enumerate(text)if b=='1')for text,v in cubes]
  assert all(len(text)==len(parents)and set(text)<=set('01')for text,v in cubes)
  assert len(set(v for t,v in cubes))==1
  patterns=tuple((tuple(numbers[p]for p,t in zip(parents,s)if t=='1'),tuple(numbers[p]for p,t in zip(parents,s)if t=='0'))for s,v in cubes)
  ops.append((patterns,cubes[0][1]))
 return x,ops,numbers[y[0]]
def sim(ckt,signals,mask):
 x,ops,z=ckt
 net=signals[:]
 for pairs,positive in ops:
  out=0
  for hi,lo in pairs:
   value=mask
   for j in hi:value&=net[j]
   for j in lo:value&=~net[j]
   out|=value
  net.append(out if positive else mask^out)
 return net[z]
t0=time.perf_counter();a=load(sys.argv[1]);b=load(sys.argv[2])
assert a[0]==b[0]
size=8192;ones=(1<<size)-1;rng=random.Random(160691)
tried=0
for k in range(128):
 if k<64:
  w=[499,500,501,502][k%4];v=min(w,1001-w)
  data=[rng.getrandbits(size)for j in range(v)]
  data=data+[ones^q for q in data]+[ones]*(w-v)+[0]*(1001-w-v)
  rng.shuffle(data);expect=ones if w>=501 else 0
 else:
  data=[rng.getrandbits(size)for j in range(1001)]
  expect=None
 ref=sim(a,data,ones)
 trial=sim(b,data,ones)
 assert ref==trial and (expect is None or trial==expect)
 tried+=size
 if k%16==15:print(tried,'inputs matched',round(time.perf_counter()-t0,2),'seconds',flush=True)
print("All matched. Half of tests directly sampled from weights 499,500,501,502.")