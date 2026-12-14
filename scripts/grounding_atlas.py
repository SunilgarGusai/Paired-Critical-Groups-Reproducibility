from pathlib import Path
import json,hashlib,itertools
import sympy as S
import networkx as nx
r=Path(__file__).resolve().parent.parent/"data"
def lap(G):
 n=len(G);L=S.zeros(n)
 for u,v in G.edges():L[u,u]+=1;L[v,v]+=1;L[u,v]-=1;L[v,u]-=1
 return L
def base(a):
 G=nx.Graph();G.add_nodes_from(range(7));G.add_edges_from([(0,1),(0,2),(0,3),(4,5),(5,6)]+([(1,2)] if a else [(4,6)]));return G
x=S.symbols('x');target=S.Poly(x**2*(x-1)**2*(x-3)**2*(x-4),x)
atlas=[G for G in nx.graph_atlas_g() if len(G)==7]
assert len(atlas)==1044
hits=[]
for G in atlas:
 if G.number_of_edges()!=6 or nx.number_connected_components(G)!=2:continue
 if lap(G).charpoly(x).as_poly()!=target:continue
 hits.append(dict(name=G.name,edges=sorted(sorted(e) for e in G.edges()),graph6=nx.to_graph6_bytes(G,header=False).decode().strip(),degree=sorted(dict(G.degree()).values()),matches_P=nx.is_isomorphic(G,base(1)),matches_Q=nx.is_isomorphic(G,base(0))))
assert sum(h['matches_P'] for h in hits)==sum(h['matches_Q'] for h in hits)==1
def integral(M):return all(v.q==1 for v in M)
def oddden(M):return all(v.q%2==1 for v in M)
def construct(k,t,a=None):
 n=7*k+t;G=nx.Graph();G.add_nodes_from(range(n))
 for j in range(k):
  E=[(0,1),(0,2),(0,3),(4,5),(5,6)]
  if a is not None:E+=[(1,2)] if j<a else [(4,6)]
  G.add_edges_from((7*j+u,7*j+v) for u,v in E)
 G.add_edges_from((i,j) for j in range(7*k,n) for i in range(j))
 return lap(G)
def grounded(L,g):
 inds=[i for i in range(L.rows) if i!=g];return L.extract(inds,inds)
rows=[];reflection=0;local=0;roots=0
for k in (1,2):
 for t in (1,2,3,4):
  n=7*k+t;g=n-1;M=grounded(construct(k,t),g);A0=grounded(construct(k,t,0),g);Mi=M.inv()
  v=[];w=[]
  for j in range(k):
   a=S.zeros(n-1,1);b=a.copy();a[7*j+1]=1;a[7*j+2]=-1;b[7*j+4]=1;b[7*j+6]=-1;v.append(a);w.append(b)
  for a in range(k+1):
   L=construct(k,t,a);A=grounded(L,g);Ai=A.inv()
   X=sum((z*z.T for z in v[:a]+w[a:]),S.zeros(n-1))
   assert A==M+X and X*X==2*X and M*X==(t+1)*X and X*M==(t+1)*X
   assert Ai-Mi==-X/((t+1)*(t+3))
   if a:
    R=S.eye(n-1)-sum(((z-y)*(z-y).T for z,y in zip(v[:a],w[:a])),S.zeros(n-1))/2
    assert R.T==R and R*R==S.eye(n-1) and R*M==M*R and R*A0*R.T==A and R.T*Ai*R==A0.inv()
    reflection+=1
   if not t%2:
    assert oddden(Ai-Mi) and oddden(Ai*M) and oddden(Mi*A)
    local+=1
   # Root-excluded vertex cuts are bases of the same cut lattice.
   # Their transition U replaces the omitted-root column by minus all other columns.
   old=list(range(n-1))
   for h in range(n-1):
    new=[j for j in range(n) if j!=h]
    U=S.Matrix(n-1,n-1,lambda i,j: -1 if new[j]==g else int(old[i]==new[j]))
    B=grounded(L,h);Bi=B.inv()
    assert abs(U.det())==1 and U.T*A*U==B
    T=U.T
    assert integral(Bi*T*A) and T.T*Bi*T==Ai
    roots+=1
   rows.append(dict(k=k,t=t,a=a,n=n,root_changes=n-1))
out=dict(atlas_order7=len(atlas),spectral_hits=hits,networkx_version=nx.__version__,graph_cases=len(rows),reflection_checks=reflection,even_local_checks=local,root_change_checks=roots,rows=rows)
p=r/"grounding_atlas.json";p.write_text(json.dumps(out,indent=2),encoding="utf8")
print("PASS", {k:v for k,v in out.items() if k!="rows"},flush=True)
print("SHA256",hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
