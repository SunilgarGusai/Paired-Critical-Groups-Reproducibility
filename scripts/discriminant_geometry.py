from pathlib import Path
import json,hashlib,random,itertools
from fractions import Fraction
import networkx as nx
import sympy as S
r=Path(__file__).resolve().parent.parent/"data"
rng=random.Random(20261214)
def norm(v):return sum(x*x for x in v)
def integral(M):return all(x.q==1 for x in M)
def basis(G):
 n=len(G);E=sorted(tuple(sorted(e)) for e in G.edges());m=len(E)
 idx={e:i for i,e in enumerate(E)}
 D=S.zeros(n,m)
 for i,(u,v) in enumerate(E):D[u,i]=-1;D[v,i]=1
 T=nx.minimum_spanning_tree(G);ti=sorted(idx[tuple(sorted(e))] for e in T.edges());ci=[i for i in range(m) if i not in ti]
 F=S.zeros(m,len(ci))
 for j,i in enumerate(ci):
  u,v=E[i];F[i,j]=1;p=nx.shortest_path(T,v,u)
  for a,b in zip(p,p[1:]):F[idx[tuple(sorted((a,b)))],j]=1 if a<b else -1
 C=D[1:,:].T
 assert F[ci,:]==S.eye(len(ci)) and abs(C[ti,:].det())==1
 assert D*F==S.zeros(n,len(ci)) and F.T*C==S.zeros(len(ci),n-1)
 return E,D,F,C,ti,ci
def glue(G):
 E,D,F,C,ti,ci=basis(G);m=len(E);n=len(G)
 U=F.T*F;V=C.T*C;Ui=U.inv() if U.rows else S.zeros(0);Vi=V.inv()
 LF=S.zeros(m,U.rows)
 for j,i in enumerate(ci):LF[i,j]=1
 LC=S.zeros(m,V.rows);Z=(C[ti,:].T).inv()
 for j,i in enumerate(ti):LC[i,:]=Z[j,:]
 assert F.T*LF==S.eye(U.rows) and C.T*LC==S.eye(V.rows)
 H=C.T*LF;J=F.T*LC
 assert U.det()==V.det()==(D*D.T)[1:,1:].det()
 assert integral(Vi*H*U) and integral(Ui*J*V)
 assert integral(H.T*Vi*H+Ui) and integral(J.T*Ui*J+Vi)
 assert integral(Ui*(J*H-S.eye(U.rows))) and integral(Vi*(H*J-S.eye(V.rows)))
 assert F*Ui*F.T+C*Vi*C.T==S.eye(m)
 return E,D,F,C,int(V.det()),H
def conformal_flow(E,D,v):
 a=list(map(int,v));original=a[:];parts=[]
 idx={e:i for i,e in enumerate(E)}
 while any(a):
  H=nx.DiGraph()
  for j,(u,w) in enumerate(E):
   if a[j]:H.add_edge(*( (u,w) if a[j]>0 else (w,u)))
  cycle=nx.find_cycle(H);b=[0]*len(E)
  for u,w in cycle:b[idx[tuple(sorted((u,w)))]]=1 if u<w else -1
  assert len(cycle)>=3 and len({u for u,w in cycle})==len(cycle)
  assert all(x==0 or x*y>0 for x,y in zip(b,a))
  assert D*S.Matrix(b)==S.zeros(D.rows,1)
  parts.append(b);a=[x-y for x,y in zip(a,b)]
 verify_parts(original,parts)
 return len(parts)
def verify_parts(v,parts):
 assert [sum(p[i] for p in parts) for i in range(len(v))]==v
 assert all(all(x==0 or x*y>0 for x,y in zip(p,v)) for p in parts)
 assert sum(norm(p) for p in parts)<=norm(v)
def conformal_cut(E,p):
 p=[x-min(p) for x in p];v=[p[w]-p[u] for u,w in E]
 parts=[[int(p[w]>=j)-int(p[u]>=j) for u,w in E] for j in range(1,max(p)+1)]
 assert all(any(b) for b in parts);verify_parts(v,parts)
 return len(parts)
def add(piv,v):
 a=list(map(Fraction,v))
 for j in sorted(piv):
  if a[j]:
   z=a[j];a=[x-z*y for x,y in zip(a,piv[j])]
 for j,x in enumerate(a):
  if x:piv[j]=[y/x for y in a];return
def profiles(rows,hmax):
 piv={};out=[]
 for h in range(1,hmax+1):
  for v in rows.get(h,[]):add(piv,v)
  out.append(len(piv))
 return out
def thresholds(G,E,D,F):
 n=len(G);m=len(E);idx={e:i for i,e in enumerate(E)};cy={};cu={}
 for l in range(3,n+1):
  for seq in itertools.permutations(range(n),l):
   if seq[0]!=min(seq) or seq[1]>seq[-1]:continue
   es=list(zip(seq,seq[1:]+seq[:1]))
   if not all(G.has_edge(u,v) for u,v in es):continue
   b=[0]*m
   for u,v in es:b[idx[tuple(sorted((u,v)))]]=1 if u<v else -1
   cy.setdefault(l,[]).append(b)
 for mask in range(1,1<<(n-1)):
  p=[0]+[(mask>>(j-1))&1 for j in range(1,n)]
  b=[p[v]-p[u] for u,v in E];cu.setdefault(norm(b),[]).append(b)
 f={};c={};ds=[tuple(map(int,D.row(i))) for i in range(n)];fs=[tuple(map(int,F.col(i))) for i in range(F.cols)]
 count=0
 for v in itertools.product(range(-2,3),repeat=m):
  h=norm(v)
  if not 1<=h<=6:continue
  count+=1
  if all(sum(x*y for x,y in zip(v,d))==0 for d in ds):f.setdefault(h,[]).append(v)
  if all(sum(x*y for x,y in zip(v,d))==0 for d in fs):c.setdefault(h,[]).append(v)
 assert profiles(f,6)==profiles(cy,6) and profiles(c,6)==profiles(cu,6)
 return count,profiles(f,6),profiles(c,6)
def family(k,t,a):
 G=nx.Graph();G.add_nodes_from(range(7*k+t))
 for j in range(k):
  G.add_edges_from((7*j+u,7*j+v) for u,v in [(0,1),(0,2),(0,3),(4,5),(5,6)]+([(1,2)] if j<a else [(4,6)]))
 G.add_edges_from((i,j) for j in range(7*k,7*k+t) for i in range(j))
 return G
graphs=[("atlas_"+str(i),G) for i,G in enumerate(nx.graph_atlas_g()) if 2<=len(G)<=6 and nx.is_connected(G)]
graphs += [(f"family_{k}_{t}_{a}",family(k,t,a)) for k,t in [(1,1),(1,2),(1,3),(2,1),(2,2)] for a in range(k+1)]
rows=[];nf=nc=pf=pc=0;short=[]
for name,G in graphs:
 E,D,F,C,det,H=glue(G)
 for j in range(8):
  co=S.Matrix(F.cols,1,[rng.randint(-4,4) for _ in range(F.cols)])
  v=F*co;pf+=conformal_flow(E,D,v);nf+=1
  p=[rng.randint(-5,5) for _ in G];pc+=conformal_cut(E,p);nc+=1
 if len(G)<=4:
  n,f,c=thresholds(G,E,D,F);short.append(dict(name=name,enumerated=n,flow_rank_threshold=f,cut_rank_threshold=c))
 rows.append(dict(name=name,n=len(G),m=len(E),flow_rank=F.cols,cut_rank=C.cols,det=det))
 if len(rows)%40==0:print("verified",len(rows),flush=True)
out=dict(graphs=len(rows),atlas=sum(x['name'].startswith('atlas') for x in rows),family=sum(x['name'].startswith('family') for x in rows),flow_tests=nf,cut_tests=nc,flow_parts=pf,cut_parts=pc,threshold_graphs=len(short),threshold_vectors=sum(x['enumerated'] for x in short),max_n=max(x['n'] for x in rows),rows=rows,thresholds=short)
p=r/"discriminant_geometry.json";p.write_text(json.dumps(out,indent=2),encoding="utf8")
print("PASS",{k:v for k,v in out.items() if k not in ('rows','thresholds')},flush=True)
print("SHA256",hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
