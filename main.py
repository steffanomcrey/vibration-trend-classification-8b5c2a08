import json, math, os

def med(a):
    a=sorted(a); n=len(a)
    return a[n//2] if n%2 else 0.5*(a[n//2-1]+a[n//2])

def solve(t,v):
    n=len(t)
    y=[math.log10(x) if x>0 else -6.0 for x in v]
    # floor split: largest log gap in sorted values
    sy=sorted(y); thr=None; best=0.5; bi=-1
    for i in range(n-1):
        g=sy[i+1]-sy[i]
        if g>best and 0.01<=(i+1)/n<=0.70: best=g; bi=i
    if bi>=0: thr=0.5*(sy[bi]+sy[bi+1])
    low=[thr is not None and yy<thr for yy in y]
    # inactive runs: >=3 consecutive lows spanning >=2 days
    inactive=[False]*n; i=0
    while i<n:
        if low[i]:
            j=i
            while j+1<n and low[j+1]: j+=1
            if j-i+1>=3 and t[j]-t[i]>=2.0:
                for k in range(i,j+1): inactive[k]=True
            i=j+1
        else: i+=1
    act=[i for i in range(n) if not inactive[i]]
    if len(act)<15: return "insufficient_data",None
    if t[act[-1]]-t[act[0]]<14.0: return "insufficient_data",None
    # trend series: active and above floor
    tt=[]; yy=[]
    for i in act:
        if thr is not None and y[i]<thr: continue
        tt.append(t[i]); yy.append(y[i])
    if len(tt)<15: tt=[t[i] for i in act]; yy=[y[i] for i in act]
    # drop isolated glitches (neighbours agree with each other, point far away)
    keep=[True]*len(tt)
    for i in range(len(tt)):
        if i>=1 and i+1<len(tt):
            mp=med(yy[max(0,i-2):i]); mn=med(yy[i+1:i+3])
            if abs(mp-mn)<0.12 and abs(yy[i]-0.5*(mp+mn))>0.35: keep[i]=False
    raw_t=[a for a,k in zip(tt,keep) if k]; raw_y=[a for a,k in zip(yy,keep) if k]
    m=len(raw_t)
    if m<15: return "insufficient_data",None
    if m>3000:  # compress dense series: q75 value, median time per chunk
        cs=(m+2999)//3000; ct=[]; cy=[]
        for a in range(0,m,cs):
            ch=raw_y[a:a+cs]; srt=sorted(ch)
            cy.append(srt[min(len(srt)-1,int(0.75*len(srt)))])
            ct.append(med(raw_t[a:a+cs]))
        raw_t,raw_y=ct,cy; m=len(raw_t)
    # ---- bin into chunks of 6 readings: value = 65th pct, time = median ----
    C=6; bt=[]; bv=[]; bstart=[]
    for a in range(0,m,C):
        chunk=raw_y[a:a+C]
        if len(chunk)<3 and bt:  # fold tail into last bin
            bv[-1]=med(bv[-1:]+chunk); continue
        cs=sorted(chunk)
        bv.append(cs[min(len(cs)-1,int(0.75*len(cs)))])
        bt.append(med(raw_t[a:a+C])); bstart.append(a)
    B=len(bt)
    # light smoothing: median of 3 consecutive bins
    s=[med(bv[max(0,i-1):i+2]) for i in range(B)]
    diffs=[abs(s[i+1]-s[i]) for i in range(B-1)]
    noise=max(0.006, min(0.06, (med(diffs) if diffs else 0.02)/0.954))
    P=[0.0]*(B+1)
    for i,x in enumerate(s): P[i+1]=P[i]+x
    def segmean(a,b): return (P[b]-P[a])/(b-a) if b>a else 0.0
    base=med(s[:max(3,B//2)])
    def raw_before(time):  # raw readings strictly before time
        import bisect; return bisect.bisect_left(raw_t,time)
    def guards(onset_t, post_end=True):
        pre_n=raw_before(onset_t); post_n=m-pre_n
        return pre_n>=6 and onset_t-raw_t[0]>=10.0-1e-9 and post_n>=7 and raw_t[-1]-onset_t>=14.0-1e-9
    def tail_check():
        k=m
        lim=base+max(0.10,4*noise)
        while k>0 and raw_y[k-1]>lim: k-=1
        cnt=m-k
        if 2<=cnt<=5 and k>=1:
            mid=0.5*(raw_t[k-1]+raw_t[k])
            if raw_t[-1]-mid<7.0: return True
        return False
    # ---------- spike: rolling q75 window (5 readings) on raw series ----------
    W=7; rs=[]
    for i in range(m):
        w=sorted(raw_y[max(0,i-3):i+4])
        rs.append(w[min(len(w)-1,int(0.75*len(w)))])
    rd=[abs(rs[i+1]-rs[i]) for i in range(m-1)]
    rnoise=max(0.008, min(0.06,(med(rd) if rd else 0.02)/0.954))
    D=max(0.10,6*rnoise)
    spike=None; i=3
    while i<m:
        pre=rs[max(0,i-40):i]
        lb=med(pre)
        hi=sorted(pre)[min(len(pre)-1,int(0.85*len(pre)))] if pre else lb
        if rs[i]>hi+D*0.8 and i>=6 and raw_t[i-1]-raw_t[0]>=10.0 and raw_t[-1]-raw_t[i]>=14.0:
            j=i; peak=rs[i]
            while j+1<m and rs[j+1]>hi+max(D*0.7,0.55*(peak-hi)):
                j+=1; peak=max(peak,rs[j])
            if j-i+1>=3 and raw_t[j]-raw_t[i]>=1.0:
                if m-(j+1)>=7:
                    recw=rs[j+3:]
                    rec=med(recw[:max(1,len(recw)//2)]) if recw else lb
                    if abs(rec-lb)<=min(max(0.17,1.1*D),0.45*(max(rs[i:j+1])-lb)) and max(rs[i:j+1])-lb>=max(D,0.12):
                        spike=(i,j,lb); break
            i=j+1 if j-i<=25 else i+1
        else: i+=1
    if spike:
        i,j,lb=spike
        onset=raw_t[i]
        for k in range(max(0,i-2),min(m,i+3)):
            if raw_y[k]>lb+0.4*D and med(raw_y[k:k+3])>lb+0.3*D: onset=raw_t[k]; break
        return "spike_recovery",onset
    # ---------- best step change-point on bins ----------
    bestcp=-1; bestscore=0.0; bestdiff=0.0
    for cp in range(2,B-1):
        d=segmean(cp,B)-segmean(0,cp)
        se=noise*math.sqrt(1.0/cp+1.0/(B-cp))
        sc=abs(d)/max(se,1e-6)
        if sc>bestscore: bestscore=sc; bestcp=cp; bestdiff=d
    thresh=max(0.04,4*noise)
    third=max(1,B//3)
    rise_total=segmean(B-third,B)-segmean(0,third)
    if bestcp<0 or bestdiff<thresh or bestdiff<=0:
        if rise_total>max(0.15,7*noise) and segmean(B-third,B)>segmean(third,2*third)>segmean(0,third):
            target=base+max(0.04,0.10*rise_total); onset=bt[-1]
            for idx in range(B):
                if s[idx]>target: onset=bt[idx]; break
            if guards(onset): return "sustained_rise",onset
            if tail_check(): return "insufficient_data",None
            return "no_change",None
        if tail_check(): return "insufficient_data",None
        return "no_change",None
    cp=bestcp; diff=bestdiff
    kref=cp
    while kref>0 and s[kref-1]>base+0.30*diff: kref-=1
    onset_t=bt[kref]
    if not guards(onset_t):
        if tail_check(): return "insufficient_data",None
        return "no_change",None
    # post growth: slope on bins post cp
    xs=bt[cp:]; ys=s[cp:]; nn=len(xs)
    mx=sum(xs)/nn; my=sum(ys)/nn
    den=sum((x-mx)**2 for x in xs); num=sum((xs[k]-mx)*(ys[k]-my) for k in range(nn))
    slope=num/den if den>0 else 0.0
    post_rise=slope*(xs[-1]-xs[0]) if nn>1 else 0.0
    ph=max(1,nn//3)
    post_growth=segmean(B-ph,B)-segmean(cp,cp+ph)
    if slope>0 and post_rise>max(0.11,0.45*diff) and post_growth>max(0.07,0.30*diff):
        # earliest bin where the local level starts rising and keeps rising
        target=base+max(0.05,0.16*diff); k=0
        for idx in range(B):
            if s[idx]>target and all(x>target-0.06 for x in s[idx:idx+3]): k=idx; break
        interp=bt[k]
        if k>0 and s[k]>s[k-1]:
            fr=(target-s[k-1])/(s[k]-s[k-1])
            fr=min(1.0,max(0.0,fr))
            interp=bt[k-1]+fr*(bt[k]-bt[k-1])
        kk=-1
        for idx in range(1,B-1):
            loc=segmean(idx,min(B,idx+3))-segmean(max(0,idx-3),idx)
            if loc>max(0.04,3.5*noise) and s[idx]>base+max(0.03,2*noise) and s[-1]>s[idx]:
                kk=idx; break
        if kk>0:
            slope_t=bt[kk]  # bin centre of first rising bin
            return "sustained_rise",min(interp,slope_t) if slope_t>=bt[max(0,kk-1)] else interp
        return "sustained_rise",interp
    # step: onset = first raw reading of cp bin region above base+0.35*diff, else bin start raw time
    target=base+0.35*diff; onset=raw_t[bstart[kref]]
    a=max(0,bstart[kref]-2*C)
    for k in range(a,min(m,bstart[kref]+2*C)):
        if raw_y[k]>target and med(raw_y[k:k+3])>target: onset=raw_t[k]; break
    return "step_stable",onset

def main():
    idir=os.environ.get("MAKEFUN_INPUT_DIR","/input")
    odir=os.environ.get("MAKEFUN_OUTPUT_DIR","/output")
    os.makedirs(odir,exist_ok=True)
    for f in sorted(x for x in os.listdir(idir) if x.endswith(".in")):
        with open(os.path.join(idir,f),encoding="utf-8") as fh:
            data=json.loads(fh.readline())
        label,onset=solve(data["timestamps"],data["values"])
        with open(os.path.join(odir,f[:-3]+".out"),"w",encoding="utf-8") as fh:
            fh.write(json.dumps({"label":label,"onset_time":onset})+"\n")

if __name__=="__main__":
    main()
