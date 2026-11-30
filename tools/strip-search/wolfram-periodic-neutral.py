import itertools,json,sys
from collections import Counter
import numpy as np
from rewrite_face_perimeter_growth import patch
from rewrite_growth_classification import substitute
from rewrite_completed_transport import flips
from rewrite_vortex_time_correlations import carry
cat=json.load(open('data/rewrite-growth-classification.json'))['connected_rules']
def prepare(rule,word,n):
 s=((0,1,2),(1,2,0));co=[(0,0,0)]*2;site=0;r=cat[rule]['rhs'];own,_=patch(r)
 for k in range(1,n+1):
  c=co.pop(site);s=substitute(s,site,r);co.extend(tuple((c+(k,))[j] for j in row) for row in own);site=len(s)-3+word[(k-1)%len(word)]
  if k==n and min(co[site])<n-8:return
 return s,{(v,p):row[p] for v,row in enumerate(co) for p in range(3)}
def read(r,o,F):
 d=r.ravel().argsort();u,v=d[::2],d[1::2];f=o.ravel();x,y=f[u],f[v];h=-np.bincount(f,minlength=F)%3;phase=h[o].sum(axis=1)%3
 turn=(phase[v//3]-phase[u//3]+1)%3-1;z=(np.bincount(x,weights=turn,minlength=F)-np.bincount(y,weights=turn,minlength=F)).astype(int)//3
 return z,set(zip(x,y))|set(zip(y,x))
def search(rule,word):
 P=len(word);n=7*P+28;ss=prepare(rule,word,n)
 if not ss:return
 s,ow=ss;R=np.array(s);O=np.array([[ow[v,p] for p in range(3)] for v in range(len(s))]);F=n+1
 base,nb=read(R,O,F)
 if any(base[10:-10]) or sum(base[:10]):return
 a=3*(10+P);bound=a+3*(2*P+4)
 single={};data={}
 def pair(z):
  if np.max(abs(z))<=1 and abs(z).sum()==2:return (int(z.argmax()),int(z.argmin()))
 def connects(z1,z2,n1,n2):
  return sum(a!=b for a,b in zip(z1,z2))<=1 and all(a==b or (a,b) in n1 and (a,b) in n2 for a,b in zip(z1,z2))
 for e in flips(s):
  k=e['removed_atom']
  if not a<=k<bound:continue
  v=list(e['consumed_vertices']);new=np.array(e['target'][-2:]);new[new==e['fresh_atom']]=3*n+100+k
  ow2=carry(ow,e);o=np.array([[ow2[x,p] for p in range(3)] for x in range(len(s)-2,len(s))])
  rr,oo=R.copy(),O.copy();rr[v]=new;oo[v]=o
  z,neighbors=read(rr,oo,F);pos=pair(z-base)
  if pos:single[k]=(pos,neighbors);data[k]=(v,new,o)
 edges={x:[] for x in single}
 for k,l in itertools.combinations(single,2):
  if l-k>3*(P+2) or set(data[k][0])&set(data[l][0]):continue
  r,o=R.copy(),O.copy()
  for i in (k,l):v,rr,oo=data[i];r[v]=rr;o[v]=oo
  z,neighbors=read(r,o,F);mid=pair(z-base)
  if mid and all(connects(single[i][0],mid,single[i][1],neighbors) for i in (k,l)):
   edges[k].append(l);edges[l].append(k)
 for k in single:
  if k+3*P not in single:continue
  visit=[k];pred={k:None}
  for x in visit:
   if x==k+3*P:
    path=[x]
    while path[-1]!=k:path.append(pred[path[-1]])
    print('FOUND',rule,word,'n',n,'path',path[::-1],'base',[(i,int(x)) for i,x in enumerate(base) if x],'pairs',[single[i][0] for i in path[::-1]],flush=True)
    return True
   for y in edges[x]:
    if y not in pred:pred[y]=x;visit.append(y)
if __name__=='__main__':
 for p in range(6,9):
  for rule in (101,137,149,100):
   for word in itertools.product(range(3),repeat=p):
    if min(word[j:]+word[:j] for j in range(p))!=word or any(word==word[:j]*(p//j) for j in range(1,p) if p%j==0):continue
    if search(rule,word):quit()
  print('finished period',p,flush=True)
