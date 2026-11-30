import json
from pathlib import Path
from collections import Counter
from rewrite_face_perimeter_growth import patch
from rewrite_growth_classification import substitute
from rewrite_face_vortices import vortices, vertex_phases
from rewrite_completed_transport import flips
from rewrite_vortex_motion import displacement
from rewrite_face_curvature import transported_face_labels
cat=json.load(open('data/rewrite-growth-classification.json'))['connected_rules']
def strip(steps,rules=(100,)):
 s=((0,1,2),(1,2,0));site=0;corners=(0,0,0);history=[]
 for k in range(1,steps+1):
  r=cat[rules[(k-1)%len(rules)]]['rhs'];o,_=patch(r)
  # Drop the oldest corner, breaking startup ties by port order.
  drop=corners.index(min(corners));child=next(j for j,row in enumerate(o) if drop not in row)
  history.append((tuple(corners),child))
  corners=tuple((corners+(k,))[z] for z in o[child]);s=substitute(s,site,r);site=len(s)-3+child
 return s,history
if __name__=='__main__':
 for rules in ((100,),(101,),(137,),(149,),(100,137),(101,137,149)):
  s,h=strip(36,rules);w,ow,a=vortices(s);ps,t,oo,hol,p=vertex_phases(s)
  print('bank',rules,'late child',[c for _,c in h[-12:]],'w',Counter(w),'degrees',Counter(map(len,ps)),flush=True)
  births=[]
  for e in flips(s):
   if not 33<=e['removed_atom']<75:continue
   z,oz,az=vortices(e['target']);k=sum(x for x in z if x>0)
   births.append((e['removed_atom'],k))
  print('flips',births,flush=True)
