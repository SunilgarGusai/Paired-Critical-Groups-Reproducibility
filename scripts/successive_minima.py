from pathlib import Path
from fractions import Fraction as F
import itertools,json,hashlib
import networkx as nx
import sympy as S
r=Path(__file__).resolve().parent.parent/"data"
def family(k,t,a):
 G=nx.Graph();G.add_nodes_from(range(7*k+t))
 for j in range(k):
  G.add_edges_from((7*j+u,7*j+v) for u,v in [(0,1),(0,2),(0,3),(4,5),(5,6)]+([(1,2)] if j<a else [(4,6)]))
 G.add_edges_from((i,j) for j in range(7*k,7*k+t) for i in range(j))
 return G
def rank_profile(rows,n):
 piv={};out=[]
 for h,v in sorted(rows,key=lambda x:x[0]):
  a=list(map(F,v))
  for i in sorted(piv):
   if a[i]:
    c=a[i];a=[x-c*y for x,y in zip(a,piv[i])]
  for i,x in enumerate(a):
   if x:piv[i]=[z/x for z in a];out.append(h);break
  if len(piv)==n-1:break
 assert len(out)==n-1
 return out
def exhaustive(G):
 n=len(G);E=list(G.edges());best=[[len(E)+1]*n for _ in range(n)];rows=[]
 for mask in range(1,1<<(n-1)):
  b=[0]+[(mask>>(j-1))&1 for j in range(1,n)]
  h=sum(b[u]!=b[v] for u,v in E);rows.append((h,b[1:]))
  for u,v in itertools.combinations(range(n),2):
   if b[u]!=b[v]:best[u][v]=min(best[u][v],h)
 return rank_profile(rows,n),best,len(rows)
def gh(G,ex):
 n=len(G);nx.set_edge_attributes(G,1,"capacity");T=nx.gomory_hu_tree(G,capacity="capacity")
 rows=[];te=list(T.edges())
 for u,v in te:
  H=T.copy();H.remove_edge(u,v);A=nx.node_connected_component(H,u)
  if 0 in A:A=set(G)-A
  w=T[u][v]["weight"];assert sum((x in A)!=(y in A) for x,y in G.edges())==w
  rows.append([int(i in A) for i in range(1,n)])
 assert abs(S.Matrix(rows).det())==1
 weights=sorted(T[u][v]["weight"] for u,v in te);pairs=0;cuts=0
 if ex:
  p,b,cuts=exhaustive(G);assert p==weights
  for u,v in itertools.combinations(range(n),2):
   path=nx.shortest_path(T,u,v);assert min(T[x][y]["weight"] for x,y in zip(path,path[1:]))==b[u][v];pairs+=1
 return weights,pairs,cuts,len(te)
def universal(G,weights):
 n=len(G);u=next((v for v in G if G.degree(v)==n-1),None)
 if u is None:return None
 H=G.copy();H.remove_node(u);E=sorted(tuple(sorted(e)) for e in G.edges());idx={e:i for i,e in enumerate(E)}
 def sign(x,y):return 1 if x<y else -1
 triangles=[]
 for v,w in H.edges():
  a=[0]*len(E)
  for x,y in [(u,v),(v,w),(w,u)]:a[idx[tuple(sorted((x,y)))]]=sign(x,y)
  assert sum(x*x for x in a)==3
  for x in G:assert sum(a[i]*(int(b==x)-int(c==x)) for i,(c,b) in enumerate(E))==0
  triangles.append(a)
 def gram_components(A):
  K=nx.Graph();K.add_nodes_from(range(len(A)))
  for i,j in itertools.combinations(range(len(A)),2):
   if sum(x*y for x,y in zip(A[i],A[j])):K.add_edge(i,j)
  return sorted(map(len,nx.connected_components(K)))
 C=[[int(y==v)-int(x==v) for x,y in E] for v in H]
 assert len(triangles)==len(E)-n+1
 assert weights==sorted(G.degree(v) for v in H)
 assert all(nx.is_connected(G.subgraph(set(G)-{v})) for v in H)
 comps=list(nx.connected_components(H));f=sorted(H.subgraph(c).number_of_edges() for c in comps if H.subgraph(c).number_of_edges());c=sorted(map(len,comps))
 assert gram_components(triangles)==f and gram_components(C)==c
 return dict(flow_summand_ranks=f,cut_summand_ranks=c,flow_rank=len(triangles),cut_rank=n-1,universal=u)
graphs=[("atlas_"+str(i),G) for i,G in enumerate(nx.graph_atlas_g()) if 2<=len(G)<=6 and nx.is_connected(G)]
graphs += [(f"family_{k}_{t}_{a}",family(k,t,a)) for k in range(1,4) for t in range(1,5) for a in range(k+1)]
rows=[]
for name,G in graphs:
 G=nx.convert_node_labels_to_integers(G);n=len(G);w,p,c,e=gh(G,n<=10);u=universal(G,w)
 if name.startswith("family"):
  _,k,t,a=name.split("_");k,t,a=map(int,(k,t,a))
  assert w==sorted([t+1]*(3*k)+[t+2]*(3*k)+[t+3]*k+[7*k+t-1]*(t-1))
  assert u["flow_rank"]==(7*t-1)*k+(t-1)*(t-2)//2
  if t>=2:assert u["flow_summand_ranks"]==[u["flow_rank"]] and u["cut_summand_ranks"]==[n-1]
  else:assert u["flow_summand_ranks"]==sorted([4,2]*a+[3,3]*(k-a)) and u["cut_summand_ranks"]==sorted([3,4]*k)
 rows.append(dict(name=name,n=n,weights=w,pair_checks=p,enumerated_cuts=c,tree_partitions=e,geometry=u))
 if len(rows)%50==0:print("verified",len(rows),flush=True)
# Value-only tree counterexample, K4 path with weights 3.
K=nx.complete_graph(4);assert all(nx.edge_connectivity(K,u,v)==3 for u,v in itertools.combinations(K,2))
assert nx.cut_size(K,{0,1})==4
out=dict(graphs=len(rows),atlas=sum(x["name"].startswith("atlas") for x in rows),family=sum(x["name"].startswith("family") for x in rows),exhaustive_graphs=sum(x["enumerated_cuts"]>0 for x in rows),cuts=sum(x["enumerated_cuts"] for x in rows),pair_checks=sum(x["pair_checks"] for x in rows),tree_partitions=sum(x["tree_partitions"] for x in rows),universal_graphs=sum(x["geometry"] is not None for x in rows),max_n=max(x["n"] for x in rows),rows=rows)
p=r/"successive_minima.json";p.write_text(json.dumps(out,indent=2),encoding="utf8")
print("PASS",{k:v for k,v in out.items() if k!="rows"},flush=True);print("SHA256",hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
