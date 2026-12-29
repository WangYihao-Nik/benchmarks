"""Run-length carry synthesis for the EPFL majority-of-1001 circuit.
No mapped circuit is read. Uses only the Python standard library.
"""
import itertools, json, hashlib
from pathlib import Path
from dataclasses import dataclass

def vectors(n):return itertools.product((0,1),repeat=n)
def index(bits):
 v=0
 for b in bits:v=v*2+b
 return v
def unique(z):return tuple(dict.fromkeys(z))
@dataclass(frozen=True)
class Term:
 name:str
 pins:tuple
 table:tuple
 def eval(self,d):return self.table[index(d[q]for q in self.pins)]
class Circuit:
 def __init__(self):
  self.terms={};self.depth={};self.gates=[]
  self.events=[];self.checked=0
  self.inputs=['A[%s]'%j for j in range(1001)]
  self.v=[self.wire(n,0)for n in self.inputs]
  self.zero=self.form((),(0,))
  self.stats=[];self.bridges=(2,);self.initial=[('d',1),('s',1),('s',0),('s',0)];self.one=self.form((),(1,))
 def wire(self,n,l):
  assert n not in self.depth
  self.depth[n]=l;s=Term(n,(n,),(0,1));self.terms[n]=s
  return s
 def form(self,pins,val):
  # Remove fictitious variables. Leaves exactly the semantic support.
  pins=tuple(pins);val=tuple(val)
  assert len(val)==1<<len(pins)
  for j in reversed(range(len(pins))):
   mask=1<<(len(pins)-j-1)
   if all(v==val[i|mask]for i,v in enumerate(val)):
    pins=pins[:j]+pins[j+1:];val=tuple(v for i,v in enumerate(val) if not i&mask)
  if len(pins)==1 and val==(0,1):return self.terms[pins[0]]
  k='@'+str(len(self.terms));s=Term(k,pins,val);self.terms[k]=s
  return s
 def calc(self,signals,func):
  pins=unique(p for t in signals for p in t.pins)
  assert len(pins)<=8,(len(pins),pins)
  vals=[]
  for bits in vectors(len(pins)):
   assignment=dict(zip(pins,bits))
   vals.append(int(func(*(v.eval(assignment)for v in signals))))
  return self.form(pins,vals)
 def emit(self,term,out=None):
  assert 1<=len(term.pins)<=6,term
  assert set(term.table)=={0,1}
  n=out or 'v%04d'%(len(self.gates)+1)
  self.gates.append((term.pins,n,term.table))
  return self.wire(n,1+max(self.depth[f]for f in term.pins))
 def carry(self,value,parity):
  # Reconstruct a binary quotient from the parity output and a small subset
  # of the original pins by enumerating every possible assignment.
  assert max(value.table)<=3 and min(value.table)>=0
  pos=tuple(range(len(value.pins)))
  for n in range(min(3,len(pos)),min(4,len(pos))+1):
   for loc in itertools.combinations(pos,n):
    pins=tuple(value.pins[i]for i in loc)+parity.pins
    table=[None]*(1<<len(pins))
    for bits,v in zip(vectors(len(pos)),value.table):
     key=index([bits[i]for i in loc]+[v%2])
     if table[key] not in (None,v//2):break
     table[key]=v//2
    else:return self.form(pins,tuple(z or 0 for z in table))
  raise ValueError(('cannot defer',value))
 def pair(self,value,explicit):
  q=self.emit(self.form(value.pins,[z%2 for z in value.table]))
  if explicit:c=self.emit(self.form(value.pins,[z//2 for z in value.table]))
  else:c=self.carry(value,q)
  return q,c
 def audit(self,level,before,after,round_bit=None):
  # A certificate can be verified independently from the BLIF and local equations.
  outs=[n for p,n,t in self.gates[self.checked:]]
  self.checked=len(self.gates)
  self.events.append({'weight_bit':level,'take':[(s.name,m)for s,m in before],
   'give':[(s.name,m)for s,m in after],'outputs':outs,'round_bit':round_bit})
 def ready(self,t):return max((self.depth[w]for w in t.pins),default=-1)
 def finish(self,plan):
  # V, B, C represent current ordinary wires, deferred ternary terms,
  # and deferred bits. P and D represent future wires and bits.
  V=self.v[:];B=[];C=[];P=[];D=[];K=501
  for i,row in enumerate(plan):
   A,qs,qd,streams,mode=row
   V.sort(key=self.ready);C.sort(key=self.ready);B.sort(key=self.ready)
   N,W,X,Y,Z=P[:],[],D[:],[],[]
   if i==0:
    for xt,bonus in self.initial:
     where=V[:6];V=V[6:]
     total=self.calc(where,lambda *a:sum(a)+bonus)
     bit=self.emit(self.form(total.pins,[q%2 for q in total.table]))
     twice=self.form(total.pins,[q//2 for q in total.table])
     low,hi=self.pair(twice,xt=='d')
     self.audit(i,[(x,1)for x in where]+([(self.one,1)]if bonus else []),[(bit,1),(low,2),(hi,4)])
     K+=bonus
     V.append(bit);N.append(low);(Y if xt=='d'else Z).append(hi)
   blocks=[V[j:j+5] for j in range(0,5*A,5)]
   work=blocks+[[e]for e in C]
   V=V[A*5:]
   if not V:V=[self.zero]
   assert len(work)==sum(l for l,_ in streams)
   assert len(B)>=qs+qd
   self.stats.append([i,K,len(V),len(B),len(C),len(self.gates)])
   bridge=i in self.bridges
   if bridge:
    assert len(V)==1
    merge=next(s[0] for s in work if len(s[0].pins)<=4)
    work.remove([merge])
    early=work.pop(0)[0]
    direct=self.emit(early)
    self.audit(i,[(early,1)],[(direct,1)])
    V.append(direct)
   # Build each short run from the earliest available partial parity.
   # The final run in column 2 joins two paths using their joint parity
   # with a final deferred bit whose support is only four wires.
   for position,(ll,how)in enumerate(streams):
    meet=bridge and position+1==len(streams)
    ix=min(range(len(V)),key=lambda j:self.ready(V[j]))
    temp=V[ix]
    falls=[]
    for step in range(ll-2*int(meet)):
     if meet:temp=V[step];ix=step
     source=work.pop(0)
     bonus=int(how.startswith('+')and step==0)
     K+=bonus
     nxt=self.emit(self.calc([temp]+source,lambda *a:(sum(a)+bonus)%2))
     drop=self.calc([temp,nxt],lambda a,b:1-(1-a)*b if bonus else a*(1-b))
     out=[(nxt,1),(drop,2)]
     if len(source)>1:
      low=self.calc(source,lambda *x:sum(x)//2)
      W.append(low);out.append((low,2))
     self.audit(i,[(temp,1)]+[(u,1)for u in source]+([(self.one,1)] if bonus else []),out)
     falls.append(drop);temp=nxt
     if meet:V[ix]=temp
    V[ix]=temp
    if meet:
     assert ll==4
     joined=self.emit(self.calc(V+[merge],lambda a,b,c:a^b^c))
     bridgefall=self.calc(V+[joined],lambda a,b,p:(a+b+(a^b^p))//2)
     self.audit(i,[(z,1)for z in V+[merge]],[(joined,1),(bridgefall,2)])
     V=[joined];falls.append(bridgefall)
    r=self.calc(falls,lambda *a:sum(a))
    if how=='v':
     t=self.emit(r);N.append(t);m=[(t,1)]
    elif how=='b':
     W.append(r);m=[(r,1)]
    elif how=='c':
     X.append(r);m=[(r,1)]
    else:
     lo,hi=self.pair(r,how.endswith('d'))
     N.append(lo);(Y if how.endswith('d')else Z).append(hi)
     m=[(lo,1),(hi,2)]
    self.audit(i+1,[(s,1)for s in falls],m)
   assert not work
   # Accumulate each ternary count, delaying materialization of its quotient.
   for j,operand in enumerate(B):
    ix=min(range(len(V)),key=lambda q:self.ready(V[q]))
    old=V[ix];s=self.calc([old,operand],lambda a,b:a+b)
    if j>=len(B)-qd:
     assert len(V)==1 and qd==1 and K%2==0
     h=self.emit(self.form(s.pins,[w//2 for w in s.table]))
     self.audit(i,[(old,1),(operand,1)],[(h,2)],0)
     N.append(h);V=[]
    else:
     lo,hi=self.pair(s,j<qs)
     self.audit(i,[(old,1),(operand,1)],[(lo,1),(hi,2)])
     V[ix]=lo;(N if j<qs else X).append(hi)
   if V:
    v=self.calc(V,lambda *vv:(sum(vv)+K%2)//2)
    if mode=='direct' or mode=='semi':
     lo,hi=self.pair(v,mode=='direct')
     N.append(lo);(Y if mode=='direct'else Z).append(hi)
     out=[(lo,2),(hi,4)]
    elif mode=='implicit':
     assert max(v.table)==2
     W.append(v);out=[(v,2)]
    else:raise ValueError(mode)
    self.audit(i,[(s,1)for s in V],out,K%2)
   V,B,C,P,D=N,W,X,Y,Z
   K=(K+1)//2
  i=len(plan)
  for t in C+D:
   n=self.emit(t);w=i if t in C else i+1
   self.audit(w,[(t,1)],[(n,1)]);(V if t in C else P).append(n)
  for b in B:
   j=min(range(len(V)),key=lambda j:self.ready(V[j]));u=V[j]
   lo,hi=self.pair(self.calc([b,u],lambda a,c:a+c),True)
   self.audit(i,[(b,1),(u,1)],[(lo,1),(hi,2)])
   P.append(hi);V[j]=lo
  assert len(V+P)<=6
  self.emit(self.calc(V+P,lambda *a:(sum(a[:len(V)])+2*sum(a[len(V):]))>=K),'maj')
  self.terminal={'weight_bit':i,'goal':K,'low':[v.name for v in V],'high':[v.name for v in P]}
 def write(self,folder):
  folder=Path(folder);folder.mkdir(parents=True,exist_ok=True)
  path=folder/'voter_size_2027.blif'
  parts=['.model top','.inputs '+' '.join(self.inputs),'.outputs maj']
  used={'maj'}
  for pins,n,table in self.gates:
   used.update(pins)
   parts.append('.names '+' '.join(pins)+' '+n)
   parts.extend(format(k,'0'+str(len(pins))+'b')+' 1'for k,val in enumerate(table)if val)
  parts.append('.end')
  print('Unused',set(self.depth)-used)
  path.write_bytes(('\n'.join(parts)+'\n').encode('ascii'))
  names={f for e in self.events for side in ['take','give']for f,m in e[side]if f.startswith('@')}
  proof={'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
   'terms':{k:(self.terms[k].pins,self.terms[k].table)for k in sorted(names)},
   'events':self.events,'terminal':self.terminal}
  (folder/'identity.json').write_bytes((json.dumps(proof,separators=(',',':'))+'\n').encode('ascii'))
  print('LUTs',len(self.gates),'depth',self.depth['maj'],'events',len(self.events),'SHA256',proof['sha256'])
def plan():
 # Entries give the number of five-vote groups, explicit quotient count,
 # carry-only count, transition runs, and terminal representation per column.
 # In run tags b is a delayed ternary count, d is a direct pair, s is a
 # parity with deferred quotient, and + adds one at the first transition.
 return [
  (195,0,0,[(3,'b')]+[(4,'b')]*48,'semi'),
  (0,0,0,[],'implicit'),
  (0,0,1,[(5,'+d'),(5,'+s')]+[(5,'s')]*2+[(4,'b')]*57,None),
  (0,0,0,[],'implicit'),
  (0,0,1,[(5,'d')]+[(5,'s')]*3+[(4,'b')]*10,None),
  (0,0,0,[],'implicit'),
  (0,0,1,[(3,'b')]+[(5,'s'),(5,'d')],None)]
if __name__=='__main__':
 c=Circuit()
 c.finish(plan());print(c.stats)
 c.write('generated')
