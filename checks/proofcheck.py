"""Independent verifier for an EPFL Voter BLIF and carry certificate.
Checks every local equation on every assignment, then cancels each
internal term symbolically with its exact integer coefficient.
"""
from pathlib import Path
import sys,hashlib,json,itertools,collections

def truth(bits):return int(''.join(map(str,bits)) or '0',2)
def vals(pins):return itertools.product([0,1],repeat=len(pins))
def parse(data):
 inputs=None;outputs=None;nodes={};height={}
 for raw in data.decode('ascii').replace('\\\n',' ').splitlines():
  r=raw.strip().split()
  if not r:continue
  if r[0]=='.model':assert r[1:]==['top'];continue
  if r[0]=='.inputs':
   inputs=r[1:];assert inputs==['A[%d]'%i for i in range(1001)]
   height.update({e:0 for e in inputs});continue
  if r[0]=='.outputs':
   outputs=r[1:];assert outputs==['maj'];continue
  if r[0]=='.end':continue
  if r[0]=='.names':
   n=r[-1];pins=r[1:-1];assert 1<=len(pins)<=6 and n not in height and len(set(pins))==len(pins)
   height[n]=max(height[p]for p in pins)+1
   table=set();nodes[n]=(pins,table);continue
  assert r[1:]==['1'] and len(r[0])==len(pins) and set(r[0])<=set('01')
  assert int(r[0],2) not in table
  table.add(int(r[0],2))
 assert inputs and outputs and 'maj' in nodes
 wanted={'maj'}
 for n in reversed(nodes):
  assert n in wanted,n
  wanted.update(nodes[n][0])
 assert wanted>=set(inputs)
 return nodes,inputs,height['maj']
def verify(folder,blif=None):
 folder=Path(folder)
 data=(Path(blif) if blif else folder/'voter_size_2027.blif').read_bytes()
 cert=json.loads((folder/'identity.json').read_bytes());assert hashlib.sha256(data).hexdigest()==cert['sha256']
 nodes,inputs,depth=parse(data);terms=cert['terms']
 for name,(pins,table)in terms.items():
  assert name.startswith('@') and isinstance(table,list)and len(table)==2**len(pins)
  assert name not in nodes and name not in inputs and all(isinstance(x,int)and x>=0 for x in table)
 def support(signal):return terms[signal][0]if signal in terms else [signal]
 def evaluate(signal,d):
  if signal not in terms:return d[signal]
  pins,table=terms[signal];return table[truth(d[p]for p in pins)]
 def simulate(node,d):
  pins,ones=nodes[node];return int(truth(d[p]for p in pins)in ones)
 coeff=collections.Counter();seen=set(inputs);lower=0;upper=0;tested=0
 for step in cert['events']:
  terms_here=step['take']+step['give'];outs=step['outputs']
  refs={p for token,mult in terms_here for p in support(token)}
  for o in outs:
   assert o not in seen and o!='maj'
   assert set(nodes[o][0])<=seen
   refs.update(nodes[o][0]);seen.add(o)
  args=sorted(refs.difference(outs))
  assert set(args)<=seen and len(args)<=8
  lo=10**9;hi=-10**9
  delta=step['round_bit'];assert delta in (None,0,1)
  for x in vals(args):
   assign=dict(zip(args,x))
   for n in outs:assign[n]=simulate(n,assign)
   z=sum(mult*evaluate(t,assign) for t,mult in step['take'])-sum(mult*evaluate(t,assign)for t,mult in step['give'])
   assert z==0 if delta is None else z+delta in (0,1)
   lo=min(lo,z);hi=max(hi,z);tested+=1
  factor=2**step['weight_bit'];assert isinstance(factor,int)
  lower+=lo*factor;upper+=hi*factor
  for t,m in step['take']:coeff[t]+=factor*m
  for t,m in step['give']:coeff[t]-=factor*m
 assert seen==set(inputs)|(set(nodes)-{'maj'})
 last=cert['terminal'];n=2**last['weight_bit'];low=last['low'];high=last['high']
 terminal=set(low+high);assert set(nodes['maj'][0])<=terminal and len(terminal)<=6
 cutoff=n*last['goal']
 for t in low:coeff[t]+=n
 for t in high:coeff[t]+=2*n
 for key,(pins,table)in terms.items():
  if pins==[]:
   lower-=table[0]*coeff[key];upper-=table[0]*coeff[key];coeff[key]=0
 assert collections.Counter({s:v for s,v in coeff.items() if v})==collections.Counter(inputs)
 for vector in vals(terminal):
  assignment=dict(zip(terminal,vector))
  mass=n*(sum(assignment[t]for t in low)+2*sum(assignment[t]for t in high))
  assert simulate('maj',assignment)==int(mass>=cutoff)
  tested+=1
 assert cutoff+lower>=501 and cutoff-n+upper<=500
 print('PROVED for every binary input of length 1001')
 print('LUTs',len(nodes),'depth',depth,'edges',sum(len(v[0])for v in nodes.values()))
 print('Identities',len(cert['events']),'local assignments',tested)
 print('Count =',n,'* terminal weighted sum + error in [',lower,',',upper,']')
 print('When maj=0 count <=',cutoff-n+upper,'when maj=1 count >=',cutoff+lower)
 print('SHA-256',cert['sha256'])
if __name__=='__main__':
 if not __debug__:raise SystemExit("Assertions are needed. Rerun without -O.")
 verify(Path(__file__).parent,sys.argv[1])
