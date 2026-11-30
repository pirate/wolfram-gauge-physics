import json
from rewrite_growth_classification import substitute
from rewrite_face_perimeter_growth import patch
from rewrite_vortex_local_readout import observe,vertex_adjacency
from rewrite_completed_transport import flips
from rewrite_vortex_time_correlations import carry
from rewrite_face_vortices import vortices,vertex_phases
cat=json.load(open('data/rewrite-growth-classification.json'))['connected_rules']
def strip(n):
 s=((0,1,2),(1,2,0));co=[(0,0,0)]*2;site=0;r=cat[101]['rhs'];shape,_=patch(r)
 for k in range(1,n+1):
  corners=co.pop(site);s=substitute(s,site,r);co.extend(tuple((corners+(k,))[z] for z in row) for row in shape);site=len(s)-3+(1 if k==1 else 2)
 return s,{(v,p):row[p] for v,row in enumerate(co) for p in range(3)}
def view(s,owner):
 ps,t,o,h,ph=vertex_phases(s);w=vortices(s)[0]
 fields={owner[path[0]]:z for path,z in zip(ps,w) if z}
 radii={owner[path[0]]:observe(s,path,vertex_adjacency(s),3) for path,z in zip(ps,w) if z}
 return fields,radii
def run():
 s,ow=strip(30)
 e,=flips(s,atom=90);ow=carry(ow,e);s=e['target'];print('cap',view(s,ow))
 cells={i:3*i for i in range(5,26)}
 def move(i):
  nonlocal s,ow
  e,=flips(s,atom=cells[i]);cells[i]=e['fresh_atom'];ow=carry(ow,e);s=e['target']
  return e
 for i in (10,13,14):
  e=move(i);print('prepare',i,view(s,ow)[0],'new rows',s[-2:],[tuple(ow[v,p] for p in range(3)) for v in (len(s)-2,len(s)-1)])
 for i in (0,3,4,2,7,5,4,0):
  e=move(i+8);print('step',i,view(s,ow))
if __name__=='__main__':run()
