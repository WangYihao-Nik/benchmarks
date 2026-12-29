"""Exhaustive independent majority proof for the ORIGINAL two-input EPFL BLIF.
Exact support-tree frontier propagation. No third-party dependency.
"""
import collections,itertools,sys,hashlib
from pathlib import Path
def count_reference(f):
 data=Path(f).read_bytes()
 pins=None;out=None;gates={};n=None
 for raw in data.decode('ascii').replace('\\\n',' ').splitlines():
  q=raw.strip().split()
  if not q:continue
  if q[0]=='.inputs':pins=q[1:];continue
  if q[0]=='.outputs':out=q[1:];continue
  if q[0]in('.model','.end'):continue
  if q[0]=='.names':
   assert len(q)==4
   n=q[3];assert n not in gates;gates[n]=(q[1],q[2],[]);continue
  assert n is not None and len(q[0])==2 and not set(q[0])-set('01')and q[1]in('0','1')
  gates[n][2].append(tuple(int(c)for c in q[0]+q[1]))
 assert pins==['A[%d]'%i for i in range(1001)]and out==['maj']
 # A seven-input overlap close to the first carry is collapsed into a single cluster.
 node_mask={n:1<<i for i,n in enumerate(pins)}
 bucket=collections.defaultdict(list)
 consumers=collections.defaultdict(set)
 for n,(a,b,cubes)in gates.items():
  assert len(cubes)==1
  group=node_mask[a]|node_mask[b]
  if group&127==group:group=127
  node_mask[n]=group;bucket[group].append(n)
  consumers[a].add(group);consumers[b].add(group)
 allbits=(1<<len(pins))-1
 assert node_mask['maj']==allbits
 # A valid merge tree is checked explicitly, independent of the BLIF ordering.
 parent={};kids=collections.defaultdict(list)
 clusters=sorted(set(node_mask.values()),key=int.bit_count)
 for i,m in enumerate(clusters[:-1]):
  p=next(z for z in clusters[i+1:]if z&m==m)
  parent[m]=p;kids[p].append(m)
 for m in bucket:
  k=kids[m];assert k and sum(z.bit_count()for z in k)==m.bit_count()
  assert all(a&b==0 for a,b in itertools.combinations(k,2))
 merger_count=0
 def rec(m):
  nonlocal merger_count
  if m.bit_count()==1:
   return [(0,0),(1,1)],[pins[m.bit_length()-1]]
  states=[(0,0)];labels=[]
  for k in kids[m]:
   options,outputs=rec(k)
   count=len(labels)
   states=[(a+b,x|(y<<count))for a,x in states for b,y in options]
   labels.extend(outputs)
  size=len(states);mask=(1<<size)-1
  merger_count+=size
  words={}
  # Bit slicing over the exact product of the live states of disjoint supports.
  for j,lbl in enumerate(labels):
   packed=bytearray((size+7)//8)
   for i,(_,v)in enumerate(states):
    if (v>>j)&1:packed[i//8]|=1<<(i%8)
   words[lbl]=int.from_bytes(packed,'little')
  for n in bucket[m]:
   a,b,[(u,v,w)]=gates[n]
   y=(words[a] if u else words[a]^mask)&(words[b] if v else words[b]^mask)
   words[n]=y if w else y^mask
  across=[n for n in words if n=='maj'or any(x&m!=x for x in consumers[n])]
  buf=[words[n].to_bytes((size+7)//8,'little')for n in across]
  records=set()
  for i,(weight,_)in enumerate(states):
   signature=sum(((z[i//8]>>(i%8))&1)<<j for j,z in enumerate(buf))
   records.add((weight,signature))
  return sorted(records),across
 records,names=rec(allbits)
 assert names==['maj']
 assert records==[(i,int(i>=501))for i in range(1002)]
 print('ORIGINAL verified. Output is exactly count >= 501 over 1001 inputs.')
 print('Gates',len(gates),'clusters',len(bucket),'merged frontier combinations',merger_count)
 print('SHA-256',hashlib.sha256(data).hexdigest())
if __name__=='__main__':
 if not __debug__:raise SystemExit('Run without -O for checking.')
 count_reference(sys.argv[1]if len(sys.argv)>1 else '0/random_control/voter.blif')
