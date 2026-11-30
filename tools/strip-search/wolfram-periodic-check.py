from importlib.machinery import SourceFileLoader
from collections import Counter
from itertools import product
import numpy as np
from rewrite_vortex_local_readout import observe,vertex_adjacency
from rewrite_face_vortices import vertex_phases,vortices
from rewrite_vortex_time_correlations import carry
from rewrite_completed_transport import flips
m=SourceFileLoader('periodic','/tmp/wolfram-periodic-pair.py').load_module()
word=(1,1,2,1,2,2)
s,ow=m.prepare(101,word,72)
def views(s,ow):
 p,_,owner,h,_=vertex_phases(s);w=vortices(s)[0];z={ow[path[0]]:x for path,x in zip(p,w) if x}
 return z,{ow[path[0]]:(len(path),observe(s,path,vertex_adjacency(s),5)) for path,x in zip(p,w) if x and 7<=ow[path[0]]<=61}
base=views(s,ow)[0];print('base',base,flush=True)
for mask in range(256):
 st=s;o=ow
 for j in range(8):
  if mask>>j&1:
   e,=flips(st,atom=3*(12+6*j));o=carry(o,e);st=e['target']
 ps,_,owner,h,_=vertex_phases(st);w=vortices(st)[0];z={o[path[0]]:x for path,x in zip(ps,w) if x}
 pred=Counter(base)
 for j in range(8):
  if mask>>j&1:
   pred[11+6*j]+=1;pred[5+6*j]-=1
 if {f:k for f,k in pred.items() if k}!=z:
  print('FAIL',mask,z,pred);break
 if mask in (2,4,6,254):print(mask,views(st,o),flush=True)
else:print('ALL 256 OK',flush=True)
