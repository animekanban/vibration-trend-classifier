import json,math,os,statistics
L=math.log10
M=statistics.median
def F(a,b):
 s=sorted(b);g=[L(v) for v in s if v>0]
 if len(g)<4:return None
 for d,x,y in sorted([(g[j+1]-g[j],s[j],s[j+1]) for j in range(len(g)-1)],reverse=True):
  if d<0.15:break
  h=math.sqrt(x*y);l=[(t,v) for t,v in zip(a,b) if v<h];u=[(t,v) for t,v in zip(a,b) if v>=h]
  if len(l)<2 or len(u)<2:continue
  r=M([v for _,v in l])/M([v for _,v in u])
  if r>=0.35:continue
  if(max(t for t,_ in l)<min(t for t,_ in u) or max(t for t,_ in u)<min(t for t,_ in l)) and r>0.12:continue
  return h
 return None
def T(a):
 n=len(a);c=int(n*0.7);b=M([L(v) for _,v in a[:c]]);i=n-1;k=0
 while i>=0 and L(a[i][1])>b+0.12:k+=1;i-=1
 if k<2 or k>5 or i<0:return False
 return a[-1][0]-(a[i][0]+a[i+1][0])/2<7 or a[-1][0]-a[i+1][0]<14
def A(a,c):
 n=len(a);P=[0.0]*(n+1);Q=[0.0]*(n+1);G=[0.0]*(n+1)
 for i,(t,v) in enumerate(a):
  w=1.0/v;P[i+1]=P[i]+w;Q[i+1]=Q[i]+w*w;G[i+1]=G[i]+L(v)
 s=set(c);e=None
 for k in range(n):
  if a[k][0] not in s:continue
  if k<6 or n-k<7:continue
  x=10**(G[k]/k);y=10**((G[n]-G[k])/(n-k))
  if y<=x:continue
  r=x*x*Q[k]-2*x*P[k]+k+y*y*(Q[n]-Q[k])-2*y*(P[n]-P[k])+n-k
  if e is None or r<e[0]:e=(r,a[k][0])
 return e[1] if e else c[0]
def S(a,g,q):
 t0=g[max(0,q-1)][0];t1=g[min(len(g)-1,q+1)][0]
 c=[t for t,_ in a if t0-10<=t<=t1+10] or [t for t,_ in a]
 if len(c)>250:return A(a,c)
 e=None
 for o in c:
  p=[v for t,v in a if t<o];w=[v for t,v in a if t>=o]
  if len(p)<6 or len(w)<7:continue
  x=M(p);y=M(w)
  if y<=x:continue
  r=sum(((x-v)/v)**2 for v in p)+sum(((y-v)/v)**2 for v in w)
  if e is None or r<e[0]:e=(r,o)
 return e[1] if e else c[0]
def B(a,c):
 n=len(a);P=[0.0]*(n+1);Q=[0.0]*(n+1);G=[0.0]*(n+1);D=[0.0]*(n+1);E=[0.0]*(n+1);H=[0.0]*(n+1)
 for i,(t,v) in enumerate(a):
  w=1.0/v;q=w*w
  P[i+1]=P[i]+w;Q[i+1]=Q[i]+q;G[i+1]=G[i]+L(v);D[i+1]=D[i]+t*q;E[i+1]=E[i]+t*t*q;H[i+1]=H[i]+t*w
 s=set(c);e=None
 for k in range(n):
  o=a[k][0]
  if o not in s:continue
  if k<6 or n-k<7:continue
  x=10**(G[k]/k)
  A_=Q[n]-Q[k];B_=D[n]-D[k];C_=E[n]-E[k];D_=P[n]-P[k];E_=H[n]-H[k]
  Bd=B_-o*A_;Cd=C_-2*o*B_+o*o*A_;Ed=E_-o*D_
  u=(E_-x*B_)-o*(D_-x*A_);d=Cd
  if d<=0:continue
  z=u/d
  if z<=0:continue
  p=x*x*Q[k]-2*x*P[k]+k
  q=x*x*A_+2*x*z*Bd+z*z*Cd-2*x*D_-2*z*Ed+n-k
  r=p+q
  if e is None or r<e[0]:e=(r,o)
 return e[1] if e else A(a,c)
def R(a,g,q):
 t0=g[max(0,q-1)][0];t1=g[min(len(g)-1,q+1)][0]
 c=[t for t,_ in a if t0-25<=t<=t1+25] or [t for t,_ in a]
 if len(c)>250:return B(a,c)
 e=None
 for o in c:
  p=[v for t,v in a if t<o];w=[(t,v) for t,v in a if t>=o]
  if len(p)<6 or len(w)<7:continue
  x=M(p);m=d=0.0
  for t,v in w:
   dd=t-o;m+=dd*(v-x)/(v*v);d+=dd*dd/(v*v)
  z=m/d if d else 0
  if z<=0:continue
  r=sum(((x-v)/v)**2 for v in p)+sum(((x+z*(t-o)-v)/v)**2 for t,v in w)
  if e is None or r<e[0]:e=(r,o)
 return e[1] if e else S(a,g,q)
def C(a,l,o):
 p=[x for x in a if x[0]<o];w=[x for x in a if x[0]>=o]
 if len(p)<6 or(len(p)>1 and p[-1][0]-p[0][0]<10):return{"label":"no_change","onset_time":None}
 if len(w)<7 or(len(w)>1 and w[-1][0]-w[0][0]<14):return{"label":"insufficient_data","onset_time":None}
 return{"label":l,"onset_time":o}
def s(a,b):
 h=F(a,b)
 a=[(t,v) for t,v in zip(a,b) if h is None or v>=h]
 if len(a)<15 or a[-1][0]-a[0][0]<14:return{"label":"insufficient_data","onset_time":None}
 y=[L(v) for _,v in a];k=[]
 for i in range(len(a)):
  if i<3 or i>=len(a)-3:k.append(a[i]);continue
  if abs(y[i]-M(y[max(0,i-3):min(len(a),i+4)]))<=0.35:k.append(a[i])
 a=k
 if len(a)<15 or a[-1][0]-a[0][0]<14:return{"label":"insufficient_data","onset_time":None}
 G=10;g=[]
 for i in range(G):
  q=a[i*len(a)//G:(i+1)*len(a)//G]
  if q:g.append((M([t for t,_ in q]),M([L(v) for _,v in q]),q))
 m=[x[1] for x in g];t=[x[0] for x in g];M0=M(m);e0=sum((x-M0)**2 for x in m)
 bs=None
 for i in range(2,len(m)-1):
  p=M(m[:i]);w=M(m[i:]);r=sum((x-p)**2 for x in m[:i])+sum((x-w)**2 for x in m[i:])
  if bs is None or r<bs[0]:bs=(r,i,p,w)
 br=None
 for i in range(2,len(m)-1):
  p=M(m[:i]);z=list(zip(t[i:],m[i:]))
  if len(z)<2:continue
  n=len(z);a1=sum(x[0] for x in z);b1=sum(x[1] for x in z);c1=sum(x[0]**2 for x in z);d1=sum(x[0]*x[1] for x in z)
  dn=n*c1-a1*a1
  if dn==0:continue
  sl=(n*d1-a1*b1)/dn;ic=(b1-sl*a1)/n
  if sl<=0:continue
  r=sum((x-p)**2 for x in m[:i])+sum((y-(ic+sl*x))**2 for x,y in z)
  if br is None or r<br[0]:br=(r,i,p,sl,ic)
 bp=None
 for i in range(2,len(m)-2):
  for j in range(i+1,len(m)):
   p=M(m[:i]);w=M(m[i:j]);r=M(m[j:]) if j<len(m) else p
   if w-p<0.12:continue
   if abs(r-p)>0.5*(w-p):continue
   s2=sum((x-p)**2 for x in m[:i])+sum((x-w)**2 for x in m[i:j])+sum((x-r)**2 for x in m[j:])
   if bp is None or s2<bp[0]:bp=(s2,i,j,p,w,r)
 es,ss,ps,qs=bs;ds=qs-ps;d=[]
 if ds>=0.06 and es<0.7*e0:d.append((es+0.002,"step_stable",ss))
 if br and(m[-1]-br[2])>=0.06 and br[0]<0.7*e0:d.append((br[0]+0.004,"sustained_rise",br[1]))
 if bp and bp[0]<0.7*e0:d.append((bp[0]+0.006,"spike_recovery",bp[1]))
 if not d:
  if T(a):return{"label":"insufficient_data","onset_time":None}
  return{"label":"no_change","onset_time":None}
 d.sort();_,l,q=d[0]
 o=R(a,g,q) if l=="sustained_rise" else S(a,g,q)
 return C(a,l,o)
def m():
 i=os.environ.get("MAKEFUN_INPUT_DIR","/input");o=os.environ.get("MAKEFUN_OUTPUT_DIR","/output")
 os.makedirs(o,exist_ok=True)
 for n in sorted(os.listdir(i)):
  if not n.endswith(".in"):continue
  f=open(os.path.join(i,n),encoding="utf-8");d=json.load(f);f.close()
  r=s(d["timestamps"],d["values"])
  f=open(os.path.join(o,n[:-3]+".out"),"w",encoding="utf-8");f.write(json.dumps(r)+"\n");f.close()
if __name__=="__main__":m()
