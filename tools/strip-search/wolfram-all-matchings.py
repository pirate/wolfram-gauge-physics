from importlib.machinery import SourceFileLoader
import numpy as np,itertools,sys,collections
from rewrite_completed_transport import flips
from rewrite_vortex_time_correlations import carry
from rewrite_face_vortices import vortices
strip=SourceFileLoader('strip','/tmp/wolfram-strip-study.py').load_module()
def run(rule,L):
 n=L+18;s,_=strip.strip(n,(rule,));cap=next(e for e in flips(s) if e['removed_atom']>=3*n-3 and not any(vortices(e['target'])[0]));s=cap['target']
 z,ow,_=vortices(s);F=len(z);R=np.array(s);N=len(s);O=np.array([[ow[v,p] for p in range(3)] for v in range(N)])
 events=[e for e in flips(s) if 24<=e['removed_atom']<24+3*L]
 ecount=len(events); atoms=[e['removed_atom'] for e in events];variants=[]
 for i,e in enumerate(events):
  vs=list(e['consumed_vertices']);rr=np.array(e['target'][-2:]);rr[rr==e['fresh_atom']]=R.max()+i+1;oc=carry(ow,e)
  variants.append((vs,rr,np.array([[oc[v,p] for p in range(3)] for v in (N-2,N-1)])))
 def masks(i,used,mask):
  if i==ecount:yield mask;return
  yield from masks(i+1,used,mask)
  v,w=variants[i][0];rowmask=(1<<v)|(1<<w)
  if used&rowmask==0:yield from masks(i+1,used|rowmask,mask|1<<i)
 states={};ng=0
 for chunk in itertools.batched(masks(0,0,0),256):
  mm=np.array(chunk);b=len(mm);r=np.tile(R,(b,1,1));o=np.tile(O,(b,1,1))
  for j,(vs,new,no) in enumerate(variants):
   mask=mm>>j&1;ii=np.flatnonzero(mask)
   for i,v in enumerate(vs):r[ii,v]=new[i];o[ii,v]=no[i]
  ds=r.reshape(b,-1).argsort(axis=1);u,v=ds[:,::2],ds[:,1::2];f=o.reshape(b,-1);idx=np.arange(b)[:,None];x,y=f[idx,u],f[idx,v]
  length=np.bincount((f+idx*F).ravel(), minlength=b*F).reshape(b,F)
  h=-length%3;phase=h[idx[:,:,None],o].sum(axis=2)%3
  turn=(phase[idx,v//3]-phase[idx,u//3]+1)%3-1
  w=(np.bincount((x+idx*F).ravel(),weights=turn.ravel(),minlength=F*b)-np.bincount((y+idx*F).ravel(),weights=turn.ravel(),minlength=F*b)).reshape(b,F)/3
  for t in np.flatnonzero(abs(w).sum(axis=1)==2):
   a,c=map(int,(w[t].argmax(),w[t].argmin()))
   def nbr(f):return set(x[t][y[t]==f])|set(y[t][x[t]==f])|{f}
   states[chunk[t]]=(a,c,nbr(a),nbr(c))
  ng+=b
 print('enumerated',rule,L,ecount,ng,len(states),flush=True)
 def ok(m,t):
  a,c,_,_=states[m];b,d,bn,dn=states[t]
  return (a==b or c==d) and a in bn and c in dn and b in states[m][2] and d in states[m][3]
 # In the homogeneous bulk a one-cell spatial translation shifts each switch
 # to the matching atom one cell further along the same column.
 shift=sum(a<27 for a in atoms)
 left=set(states)
 while left:
  base=left.pop();todo=[base];vis={base}
  for m in todo:
   for j in range(ecount):
    t=m^1<<j
    if t in left and ok(m,t):left.remove(t);todo.append(t);vis.add(t)
  valid=[x for x in vis if x<<shift in vis]
  if valid:
   m=min(valid,key=lambda x:(x.bit_count(),x));end=m<<shift;q=[m];back={m:None}
   for x in q:
    if x==end:break
    for j in range(ecount):
     t=x^1<<j
     if t in vis and t not in back and ok(x,t):back[t]=x;q.append(t)
   path=[end]
   while path[-1]!=m:path.append(back[path[-1]])
   path.reverse()
   print('FOUND',rule,'prep',[a for j,a in enumerate(atoms) if m>>j&1],'steps',[atoms[(a^b).bit_length()-1] for a,b in zip(path,path[1:])],flush=True);return
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]))
