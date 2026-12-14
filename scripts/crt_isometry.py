from pathlib import Path
import sympy as s,json,hashlib
from sympy.matrices.normalforms import smith_normal_form
from sympy.polys.domains import ZZ
r=Path(__file__).resolve().parent.parent/"data"
def mats(k,t):
 n=7*k+t;M=s.zeros(n-1)
 edges=[(7*j+i,7*j+l) for j in range(k) for i,l in [(0,1),(0,2),(0,3),(4,5),(5,6)]]
 edges += [(i,j) for j in range(7*k,n) for i in range(j)]
 for i,j in edges:
  M[i,i]+=1
  if j<n-1:M[j,j]+=1;M[i,j]-=1;M[j,i]-=1
 v=[];w=[]
 for j in range(k):
  x=s.zeros(n-1,1);y=x.copy();x[7*j+1]=1;x[7*j+2]=-1;y[7*j+4]=1;y[7*j+6]=-1
  v.append(x);w.append(y)
 return M,v,w
def certificates(A0,A,S,c,D):
 I=s.eye(A.rows);T=I+c*S;B=A.inv();B0=A0.inv()
 E=B*T*A0;F=B0*T*A;H=T.T*B*T-B0;J=(T*T-I)/D
 assert all(x.q==1 for M in (E,F,H,J) for x in M)
 return dict(T=T.tolist(),forward=E.tolist(),reverse=F.tolist(),pairing_difference=H.tolist(),inverse_quotient=J.tolist(),detT=int(T.det()))
rows=[];example=None
for k in (1,2,3):
 for t in (2,4,6,8):
  M,v,w=mats(k,t);n=M.rows;A0=M+sum((x*x.T for x in w),s.zeros(n))
  D=int(A0.det());d=D&-D;o=D//d;c=d*pow(2*d,-1,o)%D if o>1 else 0
  assert c%d==0 and (2*c-1)%o==0
  for a in range(1,k+1):
   A=M+sum((x*x.T for x in v[:a]+w[a:]),s.zeros(n))
   S=-sum(((x-y)*(x-y).T for x,y in zip(v[:a],w[:a])),s.zeros(n))
   assert int(A.det())==D and S*S==-4*S
   cert=certificates(A0,A,S,c,D)
   rows.append(dict(k=k,t=t,a=a,n=n+1,det=D,d=d,o=o,c=c,forward=True,reverse=True,pairing=True,inverse=True))
   if (k,t,a)==(1,2,1):
    snf=lambda A:[abs(int(x)) for x in smith_normal_form(A,domain=ZZ).diagonal()]
    assert snf(A0)==snf(A)==[1]*5+[3,45,180]
    assert all(x.q==1 for B in (A0.inv(),A.inv()) for x in 180*B)
    small=certificates(A0,A,S,68,180);assert (c-68)%180==0
    example=dict(A0=A0.tolist(),A1=A.tolist(),S=S.tolist(),smith=snf(A0),determinant_certificate=cert,exponent_certificate=small)
out=dict(cases=len(rows),rows=rows,worked_example=example)
p=r/"crt_isometry.json"
p.write_text(json.dumps(out,indent=2,default=int),encoding="utf8")
print("PASS",len(rows),"nonidentity CRT maps; compact example passed; SHA256",hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
