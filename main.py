import json,math,os,statistics
M=statistics.median
L=math.log10
def W(low,high):
 e=sorted([(t,0) for t,_ in low]+[(t,1) for t,_ in high]);nl=len(low);nh=len(high);lb=hb=0;b=0.0;i=0
 while i<len(e):
  t=e[i][0]
  while i<len(e) and e[i][0]==t:
   if e[i][1]==0:lb+=1
   else:hb+=1
   i+=1
  b=max(b,min(lb/nl,(nh-hb)/nh),min((nl-lb)/nl,hb/nh))
 return b>=0.85
def F(ts,vs):
 s=sorted(vs);g=[L(v) for v in s if v>0]
 if len(g)<4:return None
 a=sorted([(g[j+1]-g[j],s[j],s[j+1]) for j in range(len(g)-1)],key=lambda z:z[1]);p=sorted(zip(ts,vs))
 for d,x,y in a:
  if d<0.15:continue
  h=math.sqrt(x*y);lo=[(t,v) for t,v in p if v<h];hi=[(t,v) for t,v in p if v>=h]
  if len(lo)<2 or len(hi)<2:continue
  if M([v for _,v in lo])/M([v for _,v in hi])>=0.35:continue
  if W(lo,hi):continue
  return h
 return None
def T(act):
 n=len(act);b=M([L(v) for _,v in act[:int(n*0.7)]]);i=n-1;c=0
 while i>=0 and L(act[i][1])>b+0.20:c+=1;i-=1
 if c<2 or c>5 or i<0:return False
 m=(act[i][0]+act[i+1][0])/2
 return act[-1][0]-m<7 or act[-1][0]-act[i+1][0]<14
def A(act,cand):
 n=len(act);S1=[0.0]*(n+1);S2=[0.0]*(n+1);G=[0.0]*(n+1)
 for i,(t,v) in enumerate(act):
  w=1.0/v;S1[i+1]=S1[i]+w;S2[i+1]=S2[i]+w*w;G[i+1]=G[i]+L(v)
 q=set(cand);z=[]
 for k in range(n):
  if act[k][0] not in q or k<6 or n-k<7:continue
  x=10**(G[k]/k);y=10**((G[n]-G[k])/(n-k))
  if y<=x:continue
  z.append((x*x*S2[k]-2*x*S1[k]+k+y*y*(S2[n]-S2[k])-2*y*(S1[n]-S1[k])+n-k,act[k][0]))
 if not z:return cand[0]
 b=min(e for e,_ in z)
 return max(o for e,o in z if e<=1.10*b)
def B(act,cand):
 n=len(act);S1=[0.0]*(n+1);S2=[0.0]*(n+1);G=[0.0]*(n+1);D=[0.0]*(n+1);E=[0.0]*(n+1);V=[0.0]*(n+1)
 for i,(t,v) in enumerate(act):
  w=1.0/v;u=w*w;S1[i+1]=S1[i]+w;S2[i+1]=S2[i]+u;G[i+1]=G[i]+L(v);D[i+1]=D[i]+t*u;E[i+1]=E[i]+t*t*u;V[i+1]=V[i]+t*w
 q=set(cand);b=None
 for k in range(n):
  o=act[k][0]
  if o not in q or k<6 or n-k<7:continue
  x=10**(G[k]/k);a_=S2[n]-S2[k];b_=D[n]-D[k];c_=E[n]-E[k];d_=S1[n]-S1[k];e_=V[n]-V[k]
  bd=b_-o*a_;cd=c_-2*o*b_+o*o*a_;ed=e_-o*d_;u=(e_-x*b_)-o*(d_-x*a_);d=cd
  if d<=0:continue
  z=u/d
  if z<=0:continue
  e2=x*x*S2[k]-2*x*S1[k]+k+x*x*a_+2*x*z*bd+z*z*cd-2*x*d_-2*z*ed+n-k
  if b is None or e2<b[0]:b=(e2,o)
 return b[1] if b else A(act,cand)
def U(g,cg):
 return g[max(0,cg-1)][0],g[min(len(g)-1,cg+1)][0]
def S(act,groups,cg):
 t0,t1=U(groups,cg);cand=[t for t,_ in act if t0-10<=t<=t1+10] or [t for t,_ in act]
 if len(cand)>250:return A(act,cand)
 z=[]
 for o in cand:
  pre=[v for t,v in act if t<o];post=[v for t,v in act if t>=o]
  if len(pre)<6 or len(post)<7:continue
  c1=M(pre);c2=M(post)
  if c2<=c1:continue
  z.append((sum(((c1-v)/v)**2 for v in pre)+sum(((c2-v)/v)**2 for v in post),o))
 if not z:return cand[0]
 b=min(e for e,_ in z)
 return max(o for e,o in z if e<=1.10*b)
def R(act,groups,cg):
 t0,t1=U(groups,cg);cand=[t for t,_ in act if t0-25<=t<=t1+25] or [t for t,_ in act]
 if len(cand)>250:return B(act,cand)
 b=None
 for o in cand:
  pre=[v for t,v in act if t<o];post=[(t,v) for t,v in act if t>=o]
  if len(pre)<6 or len(post)<7:continue
  c=M(pre);num=den=0.0
  for t,v in post:
   d=t-o;num+=d*(v-c)/(v*v);den+=d*d/(v*v)
  sl=num/den if den else 0
  if sl<=0:continue
  e=sum(((c-v)/v)**2 for v in pre)+sum(((c+sl*(t-o)-v)/v)**2 for t,v in post)
  if b is None or e<b[0]:b=(e,o)
 return b[1] if b else S(act,groups,cg)
def C(act,label,onset):
 pre=[a for a in act if a[0]<onset];post=[a for a in act if a[0]>=onset]
 if len(pre)<6 or (len(pre)>1 and pre[-1][0]-pre[0][0]<10):return {"label":"no_change","onset_time":None}
 if len(post)<7 or (len(post)>1 and post[-1][0]-post[0][0]<14):return {"label":"insufficient_data","onset_time":None}
 return {"label":label,"onset_time":onset}
def H(act,onset):
 p=None
 for t,_ in act:
  if t>=onset:break
  p=t
 return onset if p is None else (p+onset)/2
def P(act,groups,cg):
 t0,t1=U(groups,cg);pl=[L(v) for t,v in act if t<t0-10]
 if len(pl)<6:pl=[L(v) for _,v in act[:max(6,len(act)//4)]]
 b=M(pl);h=b+0.06;idx=[i for i,(t,v) in enumerate(act) if t0-10<=t<=t1+10] or list(range(len(act)))
 for i in idx:
  t,v=act[i]
  if L(v)<=h:continue
  nx=[L(act[k][1]) for k in range(i+1,len(act)) if act[k][0]<=t+7]
  if sum(1 for x in nx if x>h)>=2:return t
 return S(act,groups,cg)
def K(act):
 lg=[L(v) for _,v in act];b=M(lg);n=len(act);i=0
 while i<n:
  if lg[i]<=b+0.12:i+=1;continue
  j=i
  while j<n and lg[j]>b+0.12:j+=1
  if j-i>=3 and act[j-1][0]-act[i][0]>=3:
   af=[lg[k] for k in range(j,n) if act[k][0]<=act[j-1][0]+7];be=[lg[k] for k in range(max(0,i-5),i)]
   if af and abs(M(af)-b)<=0.06 and be and abs(M(be)-b)<=0.06:return act[i][0]
  i=j
 return None
def E(act,label,onset):
 r=C(act,label,onset)
 if r["onset_time"] is not None and label in ("step_stable","spike_recovery"):
  r={"label":r["label"],"onset_time":H(act,r["onset_time"])}
 return r
def D(act,groups,label,cg,bs):
 m=[g[1] for g in groups]
 if label=="sustained_rise":
  post=m[cg+1:];flat=False
  if len(post)>=3:
   flat=M(post[-2:])-M(post[:2])<=0.03
  if not flat:
   so=S(act,groups,bs[1]);pl=[L(v) for t,v in act if t>=so]
   if len(pl)>=7:
    flat=M(pl[-5:])-M(pl[:5])<=0.03
  if flat:
   label="step_stable";cg=bs[1]
 if label=="sustained_rise":
  onset=R(act,groups,cg)
 elif label=="spike_recovery":
  onset=P(act,groups,cg)
 else:
  onset=S(act,groups,cg)
 return label,onset
def s(ts,vs):
 h=F(ts,vs);act=[(t,v) for t,v in zip(ts,vs) if h is None or v>=h]
 if len(act)<15 or act[-1][0]-act[0][0]<14:return {"label":"insufficient_data","onset_time":None}
 ly=[L(v) for _,v in act];kp=[]
 for i in range(len(act)):
  if i<3 or i>=len(act)-3:kp.append(act[i]);continue
  lo=max(0,i-3);hi=min(len(act),i+4)
  if abs(ly[i]-M(ly[lo:hi]))<=0.35:kp.append(act[i])
 act=kp
 if len(act)<15 or act[-1][0]-act[0][0]<14:return {"label":"insufficient_data","onset_time":None}
 G=10;groups=[]
 for gi in range(G):
  grp=act[gi*len(act)//G:(gi+1)*len(act)//G]
  if grp:groups.append((M([t for t,_ in grp]),M([L(v) for _,v in grp]),grp))
 m=[g[1] for g in groups];tt=[g[0] for g in groups];M0=M(m);q0=sum((x-M0)**2 for x in m)
 bs=None
 for q in range(2,len(m)-1):
  pre=M(m[:q]);post=M(m[q:]);e=sum((x-pre)**2 for x in m[:q])+sum((x-post)**2 for x in m[q:])
  if bs is None or e<bs[0]:bs=(e,q,pre,post)
 br=None
 for q in range(2,len(m)-1):
  pre=M(m[:q]);pts=list(zip(tt[q:],m[q:]))
  if len(pts)<2:continue
  n=len(pts);sx=sum(p[0] for p in pts);sy=sum(p[1] for p in pts);sxx=sum(p[0]**2 for p in pts);sxy=sum(p[0]*p[1] for p in pts);den=n*sxx-sx*sx
  if den==0:continue
  sl=(n*sxy-sx*sy)/den;ic=(sy-sl*sx)/n
  if sl<=0:continue
  e=sum((x-pre)**2 for x in m[:q])+sum((y-(ic+sl*t))**2 for t,y in pts)
  if br is None or e<br[0]:br=(e,q,pre,sl,ic)
 bp=None
 for q in range(2,len(m)-2):
  for e in range(q+1,len(m)):
   pre=M(m[:q]);sp=M(m[q:e]);rc=M(m[e:]) if e<len(m) else pre
   if sp-pre<0.12 or abs(rc-pre)>0.5*(sp-pre):continue
   e2=sum((x-pre)**2 for x in m[:q])+sum((x-sp)**2 for x in m[q:e])+sum((x-rc)**2 for x in m[e:])
   if bp is None or e2<bp[0]:bp=(e2,q,e,pre,sp,rc)
 es,qs,ps,po=bs;ds=po-ps;cd=[]
 if ds>=0.06 and es<0.7*q0:cd.append((es+0.002,"step_stable",qs))
 if br and (m[-1]-br[2])>=0.12 and br[0]<0.7*q0:cd.append((br[0]+0.004,"sustained_rise",br[1]))
 if bp and bp[0]<0.7*q0:cd.append((bp[0]+0.006,"spike_recovery",bp[1]))
 if not cd:
  sp=K(act)
  if sp is not None:return E(act,"spike_recovery",sp)
  if T(act):return {"label":"insufficient_data","onset_time":None}
  return {"label":"no_change","onset_time":None}
 cd.sort();wr=None
 for _,lab,cgi in cd:
  lb,on=D(act,groups,lab,cgi,bs);r=E(act,lb,on)
  if wr is None:wr=r
  if r["onset_time"] is not None:return r
  if wr["label"]!="insufficient_data":break
 return wr
def m():
 i=os.environ.get("MAKEFUN_INPUT_DIR","/input");o=os.environ.get("MAKEFUN_OUTPUT_DIR","/output")
 os.makedirs(o,exist_ok=True)
 for n in sorted(os.listdir(i)):
  if not n.endswith(".in"):continue
  f=open(os.path.join(i,n),encoding="utf-8");d=json.load(f);f.close()
  r=s(d["timestamps"],d["values"])
  f=open(os.path.join(o,n[:-3]+".out"),"w",encoding="utf-8");f.write(json.dumps(r)+"\n");f.close()
if __name__=="__main__":m()
