from importlib.machinery import SourceFileLoader
from collections import Counter,deque
from itertools import permutations
import json,sys
import numpy as np
from pathlib import Path
from rewrite_vortex_time_correlations import carry
from rewrite_face_curvature import transported_face_labels
strip=SourceFileLoader('strip','/tmp/wolfram-strip-study.py').load_module()
def block(rule,residue,L):
 n=L+18;state,_=strip.strip(n,(rule,))
 cap=next(ev for ev in strip.flips(state) if ev['removed_atom']>=3*n-3 and not any(strip.vortices(ev['target'])[0]));state=cap['target']
 orig,ow,_=strip.vortices(state);assert not any(orig)
 a=3*8;atoms=[a+3*(i//2)+(0 if i%2==0 else 2) for i in range(2*L-1)];L=len(atoms)
 events=[next(strip.flips(state,atom=k),None) for k in atoms]
 if not all(events):return
 rows=np.array(state);nrow=len(rows);owners=np.array([[ow[v,p] for p in range(3)] for v in range(nrow)])
 variants=[];selected=set()
 for j,e in enumerate(events):
  vs=list(e['consumed_vertices'])
  
  selected.update(vs);new=np.array(e['target'][-2:]);new[new==e['fresh_atom']]=rows.max()+j+1
  trans=carry(ow,e);no=np.array([[trans[v,p] for p in range(3)] for v in (nrow-2,nrow-1)])
  variants.append((vs,new,no))
 F=len(orig);wnd=[];neighbors=[];edges=[];stats=Counter()
 admissible=[0]; previous=[0]
 for j in range(L):
  previous,admissible=admissible,admissible+[x | (1<<j) for x in previous]
 wnd={};neighbors={};edges={}
 for m in admissible:
  r,o=rows.copy(),owners.copy()
  for j,(vs,new,no) in enumerate(variants):
   if m>>j&1:r[vs]=new;o[vs]=no
  d=r.ravel().argsort().reshape((-1,2));u,v=d.T
  f=o.ravel();x,y=f[u],f[v];h=(-np.bincount(f,minlength=F))%3;phase=h[o].sum(axis=1)%3
  turn=(phase[v//3]-phase[u//3]+1)%3-1
  z=(np.bincount(x,weights=turn,minlength=F)-np.bincount(y,weights=turn,minlength=F)).astype(int)//3
  stats[tuple(sorted(Counter(a for a in z if a).items()))]+=1
  wnd[m]=z;neighbors[m]=set(zip(x,y))|set(zip(y,x))
  edges[m]=(tuple(np.where(z==1)[0]),tuple(np.where(z==-1)[0]))
 print('survey',rule,residue,L,stats.most_common(4),flush=True)
 for population in (1,):
  valid={m for m,z in wnd.items() if max(abs(z))<=1 and (z>0).sum()==population}
  def connect(m,t,strict):
   delta=wnd[t]-wnd[m];oldnew=neighbors[m]&neighbors[t];moves=0
   for aa,bb in zip(edges[m],edges[t]):
    prev=set(aa)-set(bb);nxt=set(bb)-set(aa)
    if prev:
     if not any(all((x,y) in oldnew for x,y in zip(prev,perm)) for perm in permutations(nxt)):return False
     moves+=len(prev)
   return (moves<=1 if strict else True)
  for strict in (True,):
   unvisited=set(valid)
   while unvisited:
    start=unvisited.pop();comp={start};todo=[start];parents={start:None}
    for m in todo:
     for i in range(L):
      t=m^(1<<i)
      if t in unvisited and connect(m,t,strict):
       unvisited.remove(t);todo.append(t);comp.add(t);parents[t]=m
    choices=[m for m in comp if m<<2 in comp]
    if choices:
     m=min(choices,key=lambda x:(x.bit_count(),x));target=m<<2
     q=[m];pred={m:None}
     for v in q:
      if v==target:break
      for i in range(L):
       t=v^(1<<i)
       if t in comp and t not in pred and connect(v,t,strict):q.append(t);pred[t]=v
     path=[target]
     while path[-1]!=m:path.append(pred[path[-1]])
     path.reverse()
     print('FOUND',rule,residue,L,population,strict,[bin(x) for x in path],[(x^y).bit_length()-1 for x,y in zip(path,path[1:])],flush=True)
     return
if __name__=='__main__':
 block(101,0,int(sys.argv[1]))
