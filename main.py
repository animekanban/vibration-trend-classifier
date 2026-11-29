import json, math, os, statistics
log10=math.log10
def med(x): return statistics.median(x)
def floor_threshold(ts, vs):
    s=sorted(vs); logs=[log10(v) for v in s if v>0]
    if len(logs)<4: return None
    gaps=sorted([(logs[j+1]-logs[j], s[j], s[j+1]) for j in range(len(logs)-1)], reverse=True)
    for g,a,b in gaps:
        if g<0.15: break
        thr=math.sqrt(a*b)
        low=[(t,v) for t,v in zip(ts,vs) if v<thr]; high=[(t,v) for t,v in zip(ts,vs) if v>=thr]
        if len(low)<2 or len(high)<2: continue
        ratio=med([v for _,v in low])/med([v for _,v in high])
        if ratio>=0.35: continue
        clean_sep = max(t for t,_ in low) < min(t for t,_ in high) or max(t for t,_ in high) < min(t for t,_ in low)
        if clean_sep and ratio>0.12: continue
        return thr
    return None
def tail_insufficient(act):
    n=len(act); cut=int(n*0.7)
    base=med([log10(v) for _,v in act[:cut]])
    i=n-1; cnt=0
    while i>=0 and log10(act[i][1]) > base+0.12:
        cnt+=1; i-=1
    if cnt<2 or cnt>5 or i<0: return False
    mid=(act[i][0]+act[i+1][0])/2
    return act[-1][0]-mid < 7 or act[-1][0]-act[i+1][0] < 14
def _step_fast(act, cand):
    n=len(act); S1=[0.0]*(n+1); S2=[0.0]*(n+1); LG=[0.0]*(n+1)
    for i,(t,v) in enumerate(act):
        iv=1.0/v; S1[i+1]=S1[i]+iv; S2[i+1]=S2[i]+iv*iv; LG[i+1]=LG[i]+log10(v)
    cset=set(cand); best=None
    for k in range(n):
        if act[k][0] not in cset: continue
        if k<6 or n-k<7: continue
        c1=10**(LG[k]/k); c2=10**((LG[n]-LG[k])/(n-k))
        if c2<=c1: continue
        err=c1*c1*S2[k]-2*c1*S1[k]+k + c2*c2*(S2[n]-S2[k])-2*c2*(S1[n]-S1[k])+(n-k)
        if best is None or err<best[0]: best=(err,act[k][0])
    return best[1] if best else cand[0]
def step_onset(act, groups, cg):
    t0=groups[max(0,cg-1)][0]; t1=groups[min(len(groups)-1,cg+1)][0]
    cand=[t for t,_ in act if t0-10<=t<=t1+10] or [t for t,_ in act]
    if len(cand)>400: return _step_fast(act, cand)
    best=None
    for onset in cand:
        pre=[v for t,v in act if t<onset]; post=[v for t,v in act if t>=onset]
        if len(pre)<6 or len(post)<7: continue
        c1=med(pre); c2=med(post)
        if c2<=c1: continue
        err=sum(((c1-v)/v)**2 for v in pre)+sum(((c2-v)/v)**2 for v in post)
        if best is None or err<best[0]: best=(err,onset)
    return best[1] if best else cand[0]
def _rise_fast(act, cand):
    n=len(act); S1=[0.0]*(n+1); S2=[0.0]*(n+1); LG=[0.0]*(n+1); B=[0.0]*(n+1); C=[0.0]*(n+1); E=[0.0]*(n+1)
    for i,(t,v) in enumerate(act):
        iv=1.0/v; w=iv*iv
        S1[i+1]=S1[i]+iv; S2[i+1]=S2[i]+w; LG[i+1]=LG[i]+log10(v)
        B[i+1]=B[i]+t*w; C[i+1]=C[i]+t*t*w; E[i+1]=E[i]+t*iv
    cset=set(cand); best=None
    for k in range(n):
        o=act[k][0]
        if o not in cset: continue
        if k<6 or n-k<7: continue
        c=10**(LG[k]/k)
        A=S2[n]-S2[k]; Bv=B[n]-B[k]; Cv=C[n]-C[k]; D=S1[n]-S1[k]; Ev=E[n]-E[k]
        Bd=Bv-o*A; Cd=Cv-2*o*Bv+o*o*A; Ed=Ev-o*D
        num=(Ev-c*Bv)-o*(D-c*A); den=Cd
        if den<=0: continue
        sl=num/den
        if sl<=0: continue
        errp=c*c*S2[k]-2*c*S1[k]+k
        errq=c*c*A+2*c*sl*Bd+sl*sl*Cd-2*c*D-2*sl*Ed+(n-k)
        err=errp+errq
        if best is None or err<best[0]: best=(err,o)
    return best[1] if best else _step_fast(act, cand)
def rise_onset(act, groups, cg):
    t0=groups[max(0,cg-1)][0]; t1=groups[min(len(groups)-1,cg+1)][0]
    cand=[t for t,_ in act if t0-25<=t<=t1+25] or [t for t,_ in act]
    if len(cand)>400: return _rise_fast(act, cand)
    best=None
    for onset in cand:
        pre=[v for t,v in act if t<onset]; post=[(t,v) for t,v in act if t>=onset]
        if len(pre)<6 or len(post)<7: continue
        c=med(pre); num=den=0.0
        for t,v in post:
            d=t-onset; num+=d*(v-c)/(v*v); den+=d*d/(v*v)
        sl=num/den if den else 0
        if sl<=0: continue
        err=sum(((c-v)/v)**2 for v in pre)+sum(((c+sl*(t-onset)-v)/v)**2 for t,v in post)
        if best is None or err<best[0]: best=(err,onset)
    return best[1] if best else step_onset(act, groups, cg)
def confirm(act, label, onset):
    pre=[a for a in act if a[0]<onset]; post=[a for a in act if a[0]>=onset]
    if len(pre)<6 or (len(pre)>1 and pre[-1][0]-pre[0][0]<10):
        return {"label":"no_change","onset_time":None}
    if len(post)<7 or (len(post)>1 and post[-1][0]-post[0][0]<14):
        return {"label":"insufficient_data","onset_time":None}
    return {"label":label,"onset_time":onset}
def solve(ts, vs):
    thr=floor_threshold(ts, vs)
    act=[(t,v) for t,v in zip(ts,vs) if thr is None or v>=thr]
    if len(act)<15 or act[-1][0]-act[0][0]<14:
        return {"label":"insufficient_data","onset_time":None}
    ly=[log10(v) for _,v in act]; keep=[]
    for i in range(len(act)):
        if i<3 or i>=len(act)-3: keep.append(act[i]); continue
        lo=max(0,i-3); hi=min(len(act),i+4)
        if abs(ly[i]-med(ly[lo:hi]))<=0.35: keep.append(act[i])
    act=keep
    if len(act)<15 or act[-1][0]-act[0][0]<14:
        return {"label":"insufficient_data","onset_time":None}
    G=10; groups=[]
    for gi in range(G):
        grp=act[gi*len(act)//G:(gi+1)*len(act)//G]
        if grp: groups.append((med([t for t,_ in grp]), med([log10(v) for _,v in grp]), grp))
    m=[g[1] for g in groups]; tt=[g[0] for g in groups]
    M0=med(m); sse0=sum((x-M0)**2 for x in m)
    best_step=None
    for s in range(2, len(m)-1):
        pre=med(m[:s]); post=med(m[s:])
        sse=sum((x-pre)**2 for x in m[:s])+sum((x-post)**2 for x in m[s:])
        if best_step is None or sse<best_step[0]: best_step=(sse,s,pre,post)
    best_rise=None
    for s in range(2, len(m)-1):
        pre=med(m[:s]); pts=list(zip(tt[s:], m[s:]))
        if len(pts)<2: continue
        n=len(pts); sx=sum(p[0] for p in pts); sy=sum(p[1] for p in pts); sxx=sum(p[0]**2 for p in pts); sxy=sum(p[0]*p[1] for p in pts)
        den=n*sxx-sx*sx
        if den==0: continue
        slope=(n*sxy-sx*sy)/den; inter=(sy-slope*sx)/n
        if slope<=0: continue
        sse=sum((x-pre)**2 for x in m[:s])+sum((y-(inter+slope*t))**2 for t,y in pts)
        if best_rise is None or sse<best_rise[0]: best_rise=(sse,s,pre,slope,inter)
    best_spike=None
    for s in range(2, len(m)-2):
        for e in range(s+1, len(m)):
            pre=med(m[:s]); sp=med(m[s:e]); rec=med(m[e:]) if e<len(m) else pre
            if sp-pre<0.12: continue
            if abs(rec-pre)>0.5*(sp-pre): continue
            sse=sum((x-pre)**2 for x in m[:s])+sum((x-sp)**2 for x in m[s:e])+sum((x-rec)**2 for x in m[e:])
            if best_spike is None or sse<best_spike[0]: best_spike=(sse,s,e,pre,sp,rec)
    sse_s, s_s, pre_s, post_s = best_step; delta_s = post_s-pre_s
    candidates=[]
    if delta_s>=0.06 and sse_s < 0.7*sse0:
        candidates.append((sse_s+0.002, "step_stable", s_s))
    if best_rise and (m[-1]-best_rise[2])>=0.06 and best_rise[0] < 0.7*sse0:
        candidates.append((best_rise[0]+0.004, "sustained_rise", best_rise[1]))
    if best_spike and best_spike[0] < 0.7*sse0:
        candidates.append((best_spike[0]+0.006, "spike_recovery", best_spike[1]))
    if not candidates:
        if tail_insufficient(act): return {"label":"insufficient_data","onset_time":None}
        return {"label":"no_change","onset_time":None}
    candidates.sort()
    _, label, cg = candidates[0]
    onset = rise_onset(act, groups, cg) if label=="sustained_rise" else step_onset(act, groups, cg)
    return confirm(act, label, onset)
def main():
    ind=os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outd=os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(outd, exist_ok=True)
    for name in sorted(os.listdir(ind)):
        if not name.endswith(".in"): continue
        stem=name[:-3]
        with open(os.path.join(ind, name), encoding="utf-8") as f:
            d=json.load(f)
        r=solve(d["timestamps"], d["values"])
        with open(os.path.join(outd, stem+".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(r)+"\n")
if __name__=="__main__":
    main()
