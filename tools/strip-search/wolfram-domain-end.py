from importlib.machinery import SourceFileLoader
from collections import Counter
from rewrite_completed_transport import flips
from rewrite_vortex_time_correlations import carry
from rewrite_face_vortices import vortices,vertex_phases
m=SourceFileLoader('periodic','/tmp/wolfram-periodic-pair.py').load_module()
def signs(s,ow):
 w,can,_=vortices(s); by={can[d]:f for d,f in ow.items()}
 return {by[i]:v for i,v in enumerate(w) if v}
def run(n):
 s,ow=m.prepare(101,(1,1,2,1,2,2),n)
 for k in range(6,n+1,6):
  e=next(flips(s,atom=3*k),None)
  if e:ow=carry(ow,e);s=e['target']
 print(n,'all on',signs(s,ow),flush=True)
 for side in (0,1):
  currents=signs(s,ow)
  score=lambda d:sum(abs(v) for i,v in d.items() if (i<n//2)==(side==0))
  if score(currents)==0:continue
  best=None
  for e in flips(s):
   cc=carry(ow,e);ss=e['target'];new=signs(ss,cc)
   if score(new)<score(currents):
    best=(e['removed_atom'],ss,cc);break
  if best:atom,s,ow=best;print('cap improvement',atom,signs(s,ow),flush=True)
 print('final',signs(s,ow))
if __name__=='__main__':
 for n in range(36,42):run(n)
