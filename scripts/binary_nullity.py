from pathlib import Path
import json,hashlib
from itertools import combinations
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form
from sympy.polys.domains import ZZ
r=Path(__file__).resolve().parent.parent/"data"
def edges(k,t,a):
 n=7*k+t
 E=[(7*j+i,7*j+l) for j in range(k) for i,l in [(0,1),(0,2),(0,3),(4,5),(5,6)]+([(1,2)] if j<a else [(4,6)])]
 E.extend((i,j) for j in range(7*k,n) for i in range(j))
 return n,E
def binary_rows(n,E,ground=None,shift=0):
 rows=[(1<<i) if shift else 0 for i in range(n)]
 for i,j in E:
  rows[i]^=(1<<i)|(1<<j);rows[j]^=(1<<i)|(1<<j)
 if ground is None:return rows
 mask=(1<<ground)-1
 return [(v&mask)|((v>>(ground+1))<<ground) for i,v in enumerate(rows) if i!=ground]
def rank(rows):
 piv={}
 for a in rows:
  while a:
   j=a.bit_length()-1
   if j in piv:a^=piv[j]
   else:piv[j]=a;break
 return len(piv)
def bits(ids):return sum(1<<i for i in ids)
base=[(0,1),(0,2),(0,3),(4,5),(5,6)]
P=base+[(1,2)];Q=base+[(4,6)]
bases=[[bits([1,2]),bits([4,6])],[bits([1,2]),bits([1,3]),bits([4,5]),bits([4,6])]]
for E,B in zip((P,Q),bases):
 A=binary_rows(7,E,shift=1)
 assert 7-rank(A)==len(B)==rank(B)
 assert all((u&v).bit_count()%2==0 for u in A for v in B)
 assert 7-rank(binary_rows(7,E))==2
def kernel_basis(k,t,a):
 # ground final clique vertex; construct odd-t solution space directly
 n=7*k+t;B=[]
 for j in range(k):B.extend(v<<(7*j) for v in bases[0 if j<a else 1])
 if k%2:
  allbase=(1<<(7*k))-1
  B.extend(allbase|(1<<i) for i in range(7*k,n-1))
 return B
def expected(k,t,a):
 if t%2:return 4*k-2*a+(t-1)*(k%2)
 return 2*k-1+(t-2)*(1-k%2)
rows=[];smith=[]
for k in range(1,11):
 for t in range(1,16):
  for a in range(k+1):
   n,E=edges(k,t,a);A=binary_rows(n,E,n-1);v=n-1-rank(A)
   v2=n-1-rank(binary_rows(n,E,0))
   assert v==v2==expected(k,t,a),(k,t,a,v,v2)
   if t%2:
    B=kernel_basis(k,t,a)
    assert len(B)==rank(B)==v and all((u&w).bit_count()%2==0 for u in A for w in B)
   rows.append(dict(k=k,t=t,a=a,n=n,nullity=v,ground_checks=2,odd_kernel_basis_checked=bool(t%2)))
   if k<=2 and t<=4:
    L=sp.zeros(n-1)
    for i,j in E:
     L[i,i]+=1
     if j<n-1:L[j,j]+=1;L[i,j]-=1;L[j,i]-=1
    inv=[abs(int(x)) for x in smith_normal_form(L,domain=ZZ).diagonal()]
    assert sum(x%2==0 for x in inv)==v
    smith.append(dict(k=k,t=t,a=a,n=n,nontrivial=[x for x in inv if x>1],order=int(sp.prod(inv)),nullity=v))
out=dict(cases=len(rows),odd_cases=sum(x['t']%2 for x in rows),even_cases=sum(1-x['t']%2 for x in rows),ground_checks=2*len(rows),smith_checks=len(smith),max_n=max(x['n'] for x in rows),rows=rows,smith=smith)
p=r/"binary_nullity.json";p.write_text(json.dumps(out,indent=2),encoding="utf8")
print("PASS", {k:v for k,v in out.items() if k not in ('rows','smith')},flush=True)
print("example", [x for x in smith if x['k']==1 and x['t']==1],flush=True)
print("SHA256",hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
