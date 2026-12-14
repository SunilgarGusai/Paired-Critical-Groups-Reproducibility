from pathlib import Path
from itertools import combinations,product
from math import comb
import json,hashlib
import sympy as S
import networkx as nx
r=Path(__file__).resolve().parent.parent/"data"
def base(a):
 G=nx.Graph();G.add_nodes_from(range(7));G.add_edges_from([(0,1),(0,2),(0,3),(4,5),(5,6)]+([(1,2)] if a else [(4,6)]));return G
def family(k,t,a):
 G=nx.Graph();G.add_nodes_from(range(7*k+t))
 for j in range(k):G.add_edges_from((7*j+u,7*j+v) for u,v in base(j<a).edges())
 G.add_edges_from((i,j) for j in range(7*k,7*k+t) for i in range(j));return G
def lap(G):
 n=len(G);L=S.zeros(n)
 for u,v in G.edges():L[u,u]+=1;L[v,v]+=1;L[u,v]-=1;L[v,u]-=1
 return L
def cycle_counts(G,cut):
 n=len(G);adj=[set(G[i]) for i in range(n)];out={l:[0]*(l+1) for l in (3,4,5)}
 def dfs(start,path):
  l=len(path);v=path[-1]
  if l>=3 and start in adj[v] and path[1]<v:out[l][sum(i>=cut for i in path)]+=1
  if l==5:return
  for w in adj[v]:
   if w>start and w not in path:dfs(start,path+[w])
 for i in G:dfs(i,[i])
 return out
def predicted(k,t,a):
 b=7*k;e=6*k;p=6*k;z=2*a
 return {3:[k,t*e,comb(t,2)*b,comb(t,3)],4:[0,t*p,comb(t,2)*(comb(b,2)+2*e),3*b*comb(t,3),3*comb(t,4)],5:[0,t*z,comb(t,2)*(2*p+2*e*(b-2)),comb(t,3)*(6*comb(b,2)+6*e),12*b*comb(t,4),12*comb(t,5)]}
def short_flows(G):
 E=list(G.edges());n=len(G);m=len(E);counts=[1]+[0]*5;tested=0;supports=0
 # All squared norms <=5: coefficients +/-1, or one +/-2 with at most one +/-1.
 for l in range(1,6):
  for ids in combinations(range(m),l):
   supports+=1;deg=[0]*n
   for i in ids:
    u,v=E[i];deg[u]+=1;deg[v]+=1
   # Balanced signed unit flow must have even degree on support.
   if any(d%2 for d in deg):continue
   for sg in product((-1,1),repeat=l):
    tested+=1;bal=[0]*n
    for i,z in zip(ids,sg):u,v=E[i];bal[u]-=z;bal[v]+=z
    if not any(bal):counts[l]+=1
 for i,(u,v) in enumerate(E):
  for a in (-2,2):
   bal=[0]*n;bal[u]-=a;bal[v]+=a;tested+=1
   if not any(bal):counts[4]+=1
   for j,(x,y) in enumerate(E):
    if j==i:continue
    for b in (-1,1):
     B=bal[:];B[x]-=b;B[y]+=b;tested+=1
     if not any(B):counts[5]+=1
 return counts,supports,tested
def flow_det(G):
 E=sorted(tuple(sorted(e)) for e in G.edges());idx={e:i for i,e in enumerate(E)}
 T=nx.minimum_spanning_tree(G);ch=[(u,v) for u,v in E if not T.has_edge(u,v)]
 B=S.zeros(len(E),len(ch))
 for j,(u,v) in enumerate(ch):
  B[idx[(u,v)],j]=1;p=nx.shortest_path(T,v,u)
  for x,y in zip(p,p[1:]):B[idx[tuple(sorted((x,y)))],j]=1 if x<y else -1
 return int((B.T*B).det(method="domain-ge"))
x=S.symbols("x");base_rows=[]
for a in (0,1):
 G=base(a);L=lap(G);assert L.charpoly(x).as_expr()==S.Poly(x**2*(x-1)**2*(x-3)**2*(x-4),x).as_expr().expand()
 p=[]
 for l in (2,3):
  def walk(path):
   if len(path)==l+1:return int(path[0]<path[-1])
   return sum(walk(path+[v]) for v in G[path[-1]] if v not in path)
  p.append(sum(walk([v]) for v in G))
 assert p==[6,2*a]
 base_rows.append(dict(a=a,charpoly=str(L.charpoly(x).as_expr()),paths=p))
rows=[];short=[];dets=0
for k in range(1,5):
 for t in range(1,6):
  n=7*k+t;spec=[0]+[t]*(2*k-1)+[t+1]*(2*k)+[t+3]*(2*k)+[t+4]*k+[n]*t
  p=S.Poly.from_list([1],x)
  for z in spec:p*=S.Poly(x-z,x)
  pd=S.Poly(x,x)
  for z in spec[1:]:pd*=S.Poly(x-(2*n-z),x)
  det=n**(t-1)*t**(2*k-1)*(t+1)**(2*k)*(t+3)**(2*k)*(t+4)**k
  for a in range(k+1):
   G=family(k,t,a);L=lap(G);assert L.charpoly(x).as_poly()==p
   dist=dict(nx.all_pairs_shortest_path_length(G));DL=S.diag(*[sum(dist[i].values()) for i in range(n)])-S.Matrix(n,n,lambda i,j:dist[i][j])
   assert DL==2*n*S.eye(n)-2*S.ones(n)-L and DL.charpoly(x).as_poly()==pd
   assert int(L[1:,1:].det(method="domain-ge"))==det
   assert G.number_of_edges()==(6+7*t)*k+comb(t,2)
   assert G.number_of_edges()-n+1==(7*t-1)*k+(t-1)*(t-2)//2
   c=cycle_counts(G,7*k);assert c==predicted(k,t,a),(k,t,a,c,predicted(k,t,a))
   counts=[sum(c[l]) for l in (3,4,5)]
   if k==1 and t<=2:
    z,s,u=short_flows(G);assert z==[1,0,0,*[2*v for v in counts]]
    assert flow_det(G)==det;dets+=1
    short.append(dict(k=k,t=t,a=a,coefficients=z,supports=s,signed_assignments=u))
   rows.append(dict(k=k,t=t,a=a,n=n,det=det,cycles=counts,by_clique=c,theta=[1,0,0,*[2*v for v in counts]]))
  print("verified k,t",k,t,flush=True)
out=dict(base=base_rows,cases=len(rows),max_n=max(a["n"] for a in rows),cycle_class_checks=sum(sum(l+1 for l in (3,4,5)) for a in rows),direct_flow_det_checks=dets,short_flow_cases=len(short),short_supports=sum(a["supports"] for a in short),signed_assignments=sum(a["signed_assignments"] for a in short),short=short,rows=rows)
p=r/"spectral_theta.json";p.write_text(json.dumps(out,indent=2),encoding="utf8")
print("PASS",{k:v for k,v in out.items() if k not in ("rows","base","short")},flush=True);print("EXAMPLES",short,flush=True);print("SHA256",hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
