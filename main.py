import json,os,math
def med(a):
 a=sorted(a);n=len(a);return a[n//2] if n%2 else .5*(a[n//2-1]+a[n//2])
def qt(a,p):
 a=sorted(a);n=len(a)
 if n==1:return a[0]
 x=p*(n-1);i=int(x);f=x-i;return a[i]*(1-f)+a[min(i+1,n-1)]*f
def solve(t,v):
 n=len(t);s=sorted(v);cut=None;best=0.0
 for i in range(n-1):
  if s[i]<=0:continue
  r=s[i+1]/s[i]
  if r>best and i+1<=0.92*n:
   ml=s[i//2] if i%2==0 else .5*(s[i//2]+s[i//2+1])
   if ml*7.0<=s[i+1+int(0.25*(n-i-2))]:best=r;cut=s[i+1]
 idx=[i for i in range(n) if v[i]>=cut] if cut is not None and best>=3.2 else list(range(n))
 at=[t[i] for i in idx];av=[v[i] for i in idx];na=len(at)
 if na<15 or at[-1]-at[0]<14.0:return "insufficient_data",None
 sm=[med(av[max(0,i-2):i+3]) for i in range(na)]
 NB=44;t0=at[0];w=(at[-1]-t0)/NB
 G=[[] for _ in range(NB)]
 for i in range(na):G[min(NB-1,int((at[i]-t0)/w))].append(i)
 B=[]
 for g in G:
  if not g:continue
  vs=[sm[i] for i in g];ts=[at[i] for i in g]
  sub=vs if len(vs)<=16 else [vs[int(j*len(vs)/16)] for j in range(16)]
  B.append([med(ts),med(vs),0.0,len(g),ts[0],ts[-1],sub])
 nb=len(B)
 if nb<4:return "no_change",None
 for b in range(nb):B[b][2]=qt([x for bb in B[max(0,b-2):b+3] for x in bb[6]],0.2)
 def seg(bs):
  return (med([b[1] for b in bs]),qt([x for b in bs for x in b[6]],0.15),
   sum(b[3] for b in bs),bs[-1][5]-bs[0][4])
 cp=None
 for si in range(3,nb-1):
  pre=B[:si];post=B[si:]
  pm,plo,pc,psp=seg(pre);qm,qlo,qc,qsp=seg(post)
  if pc<6 or psp<10.0 or qc<7 or qsp<12.0:continue
  mt=0.5*(post[0][4]+post[-1][5]);mid=[b for b in post if b[0]<=mt] or post[:1]
  r=(qm/pm,qlo/plo,med([b[1] for b in mid])/pm,med([b[1] for b in post[max(0,len(post)*2//3):]])/pm,med([b[2] for b in post])/med([b[2] for b in pre]))
  sc=min(math.log(r[0]),math.log(r[1])+0.03,math.log(r[2])+0.02,math.log(r[3])+0.05)
  if cp is None or sc>cp[0]:cp=(sc,si)+r
 cp_ok=cp is not None and cp[2]>=1.14 and cp[3]>=1.095 and cp[4]>=1.095 and cp[5]>=1.065 and cp[6]>=1.10
 bm=[b[1] for b in B];bm3=[med(bm[max(0,i-1):i+2]) for i in range(nb)]
 pk=max(range(nb),key=lambda i:bm3[i]);spike=None
 if 2<=pk<=nb-3:
  pre=B[:pk];pm0,plo,pc,psp=seg(pre);pm=qt([b[1] for b in pre],0.65)
  if pc>=6 and psp>=9.0:
   te=max(pm*1.18,bm3[pk]*0.75);e0=pk
   while e0>0 and bm3[e0-1]>te:e0-=1
   e1=pk
   while e1<nb-1 and bm3[e1+1]>te:e1+=1
   rec=B[e1+1:]
   if rec:
    rm=qt([b[1] for b in rec],0.65);rc=sum(b[3] for b in rec);peak=max(bm[e0:e1+1])
    et0,et1=B[e0][4],B[e1][5]
    elev=[i for i in range(na) if et0<=at[i]<=et1 and sm[i]>pm*1.15]
    psp2=at[-1]-et0;esp=(at[elev[-1]]-at[elev[0]]) if len(elev)>=2 else 0.0
    fr=math.log(rm/pm)/math.log(peak/pm) if peak>pm*1.05 and rm>pm else 0.0
    ne=sum(1 for j in range(max(0,e0-2)) if bm3[j]>=peak*0.85)
    if (peak>=pm*1.26 and peak>=rm*1.20 and rc>=3 and len(elev)>=4 and esp>=2.5
     and psp2>=13.0 and (rm<=pm*1.14 or fr<=0.46) and ((et1-et0)/psp2<=0.45 or peak>=rm*1.35)
     and not (ne>=2 or (ne>=1 and peak<pm*1.45))):
     spike=(e0,e1,pm,peak,rm,fr)
 def hinge(Bw,taus,models,cap=None,key=1):
  ys=[math.log(b[key]) for b in Bw];ws=[min(b[3],10) for b in Bw];ts=[b[0] for b in Bw]
  wy=[wi*y for wi,y in zip(ws,ys)];sw=sum(ws);sy=sum(wy);best=None;T1=Bw[-1][0];nn=len(ts)
  for tau in taus:
   for mo in models:
    sf=sff=sfy=0.0;fs=[0.0]*nn
    if mo[0]=="s":
     for k in range(nn):
      f=1.0 if ts[k]>=tau else 0.0;fs[k]=f;sf+=ws[k]*f;sff+=ws[k]*f*f;sfy+=f*wy[k]
    elif mo[0]=="r":
     R=mo[1]
     for k in range(nn):
      f=(ts[k]-tau)/R;f=0.0 if f<0 else (1.0 if f>1 else f);fs[k]=f;sf+=ws[k]*f;sff+=ws[k]*f*f;sfy+=f*wy[k]
    else:
     T=max(1.0,T1-tau);p=mo[1]
     for k in range(nn):
      d=ts[k]-tau;f=(d/T)**p if d>0 else 0.0;fs[k]=f;sf+=ws[k]*f;sff+=ws[k]*f*f;sfy+=f*wy[k]
    det=sw*sff-sf*sf
    if det<=1e-12:continue
    A=(sy*sff-sf*sfy)/det;sl=(sw*sfy-sf*sy)/det
    if sl<=0.05:continue
    sse=0.0
    if cap:
     cc=cap*cap
     for k in range(nn):
      e=ys[k]-A-sl*fs[k];e=e*e;sse+=ws[k]*(e if e<cc else cc)
    else:
     for k in range(nn):
      e=ys[k]-A-sl*fs[k];sse+=ws[k]*e*e
    pen=1.0 if mo[0]=="s" else 1.05
    if best is None or sse*pen<best[0]*0.999 or (sse*pen<=best[0]*1.04 and tau>best[1]):best=(sse*pen,tau,mo,sl,sse)
  return best
 def clamp(x):return min(max(x,t[0],at[5] if na>5 else t[0]),t[-1])
 if spike is not None and (not cp_ok or spike[5]<=0.5 or spike[4]<=spike[2]*1.15):
  e0,e1,pm,peak,rm,fr=spike
  tb=0.5*(B[e0-1][5]+B[e0][4]) if e0>0 else B[e0][4]
  h=hinge(B[max(0,e0-16):e1+1],[tb-28.0+j for j in range(36)],[("u",1.0),("u",1.6),("s",0)],cap=0.12,key=2)
  on=h[1] if h else tb;fe=None
  for i in range(na):
   if at[i]>=tb-30.0 and sm[i]>=pm*1.22 and med(sm[i:i+3])>=pm*1.15:fe=at[i];break
  lt=None
  for j in range(max(0,e0-8),e1):
   if bm[j]>=pm*1.07 and bm[j+1]>=pm*1.07 and (j+2>e1 or bm[j+2]>=pm*1.12):lt=B[j][0]-1.0;break
  if lt is not None:on=lt
  elif fe is not None:on=max(on,fe-4.0)
  if fe is not None:on=min(on,fe)
  return "spike_recovery",clamp(on)
 if cp_ok:
  si=cp[1];tb=0.5*(B[si-1][5]+B[si][4]);taus=[tb-36.0+j for j in range(46)]
  hs=hinge(B,taus,[("s",0),("r",4.0),("r",9.0),("r",15.0)])
  hr=hinge(B,taus,[("u",0.55),("u",1.0),("u",1.6),("u",2.2)])
  rise=False
  if hr:
   post=[b for b in B if b[0]>=hr[1]]
   if len(post)>=4:
    early=post[:max(1,len(post)*2//5)];late=post[max(0,len(post)*3//5):]
    le=med([b[1] for b in late])/med([b[1] for b in early])
    lx=[b[0] for b in late];ly=[math.log(b[1]) for b in late]
    mx=sum(lx)/len(lx);my=sum(ly)/len(ly);den=sum((x-mx)**2 for x in lx)
    lr=(sum((x-mx)*(y-my) for x,y in zip(lx,ly))/den*(lx[-1]-lx[0])) if den>0 else 0.0
    if hs and hr[4]<hs[4]*0.97 and (le>=1.13 or lr>=0.08):rise=True
    if hs and hr[4]<hs[4]*1.05 and le>=1.18 and lr>=0.04:rise=True
  if rise:
   he=hinge(B,taus,[("u",1.0),("u",1.6),("u",2.2)],cap=0.12,key=2)
   hm=hinge(B,taus,[("u",1.0),("u",1.6),("u",2.2)],cap=0.12)
   base=qt([b[1] for b in B[:si]],0.3);cross=None
   for i in range(na):
    if at[i]>=tb-38.0 and sm[i]>=base*1.17 and med(sm[i:i+3])>=base*1.11:cross=at[i];break
   cand=he[1] if he else tb
   if hm and he:cand=hm[1] if abs(hm[1]-he[1])<=6.0 else min(hm[1],he[1])
   hu=hinge(B,taus,[("u",1.0),("u",1.6),("u",2.2)])
   if hu and cross is not None and cross-22.0<=hu[1]<=cross:cand=hu[1]
   if cross is not None:
    bw=[b for b in B if b[0]>=cross-30.0];per={};ws=[min(b[3],10) for b in bw]
    for pa in (1.5,2.0,2.5):
     ba=None
     for ta in [cross-36.0+j for j in range(37)]:
      fs=[max(0.0,b[0]-ta)**pa for b in bw]
      den=sum(wi*f*f for wi,f in zip(ws,fs))
      if den<=0:continue
      sa=sum(wi*f*(b[1]-base) for wi,f,b in zip(ws,fs,bw))/den
      if sa<=0:continue
      sse=sum(wi*min(((b[1]-base-sa*f)/base)**2,0.02) for wi,f,b in zip(ws,fs,bw))
      if ba is None or sse<ba[0]:ba=(sse,ta,pa)
     if ba:per[pa]=ba
    ch=None
    if 2.5 in per and 2.0 in per and per[2.5][0]<=per[2.0][0]*0.97:ch=per[2.5]
    elif 2.0 in per and 1.5 in per and per[2.0][0]<=per[1.5][0]*1.12:ch=per[2.0]
    cb=next((j for j in range(nb) if B[j][5]>=cross),nb-1)
    abrupt=cb>=2 and bm3[cb]/max(bm3[cb-2],1e-9)>=1.18
    if ch and not abrupt and ch[1]>=cross-33.0 and ch[1]>=at[5]:cand=min(cand,ch[1]+1.0)
   if cross is None:on=cand
   else:
    pb=[bm3[j] for j in range(nb) if cross-38.0<=B[j][0]<=cross-4.0]
    cyc=(max(pb)/min(pb)>=1.22) if len(pb)>=4 else False
    if cand>cross:on=cross-1.0
    elif cyc and he and he[2][1]<1.6:on=max(cand,cross-4.0)
    else:on=cand
   return "sustained_rise",clamp(on)
  pe=med([b[2] for b in B[:si]]);qe=med([b[2] for b in B[si:]]);te=math.sqrt(pe*qe)
  Bb=med([b[1] for b in B[:si]]);P=med([b[1] for b in B[max(si,nb-max(3,(nb-si)//2)):]])
  ct=None;ci=None
  for b in range(nb):
   if B[b][4]<tb-32.0:continue
   if B[b][2]>=te and (b+1>=nb or B[b+1][2]>=pe*1.07) and (b+2>=nb or B[b+2][2]>=pe*1.07):
    for i in range(na):
     if at[i]>=B[b][4]-2.0*w and sm[i]>=Bb*1.12 and med(sm[i:i+3])>=Bb*1.09:ct=at[i];ci=i;break
    if ct is None:ct=B[b][0]
    break
  if ct is None:return "step_stable",clamp(hs[1] if hs else tb)
  gap=0.0;pt=ct
  if ci:
   for j in range(ci-1,-1,-1):
    if sm[j]<=Bb*1.08:pt=at[j];gap=ct-pt;break
  if gap>=6.0:on=0.5*(pt+ct)
  elif hs and hs[2][0]=="r":
   R=hs[2][1];mt2=math.sqrt(Bb*P)
   inter=sum(1 for i in range(na) if ct-R<=at[i]<ct and Bb*1.05<sm[i]<mt2)
   on=max(hs[1],ct-R*0.55) if inter>=2 else ct
  else:on=ct
  return "step_stable",clamp(on)
 pb=[b for b in B if b[0]<=at[-1]-7.0]
 if pb:
  base=med([b[1] for b in pb]);tz=base*1.10;tc=base*1.17;i=na-1
  if av[i]<=tz and na>=3 and av[na-2]>tc and av[na-3]>tc:i=na-2
  zone=[]
  while i>=0:
   if av[i]>tz:zone.append(i);i-=1
   elif zone and i>0 and av[i-1]>tz and len(zone)<8:i-=1
   else:break
  elev=[j for j in zone if av[j]>tc];k=len(elev)
  if 2<=k<=5 and zone and zone[-1]>=8:
   tail=[av[j] for j in reversed(elev)]
   if med(tail)>=base*1.17 and med([sm[j] for j in elev])>=base*1.12:
    ft=at[elev[-1]];lp=at[elev[-1]-1]
    if at[-1]-0.5*(lp+ft)<10.5:
     mtail=med(tail)
     if not (tail[-1]<=mtail*0.90 and tail[-1]<=base*1.28) and not (ft-lp>=3.0 and tail[-1]<tail[0]*0.88 and tail[0]==max(tail)) \
      and sum(1 for b in B if b[5]<ft and b[1]>=mtail*0.93)<2 \
      and sum(1 for j in range(na) if at[j]<ft-3.0 and av[j]>=mtail*0.90)<3:return "insufficient_data",None
 return "no_change",None
def main():
 idir=os.environ.get("MAKEFUN_INPUT_DIR","/input");odir=os.environ.get("MAKEFUN_OUTPUT_DIR","/output")
 os.makedirs(odir,exist_ok=True)
 for fn in sorted(os.listdir(idir)):
  if not fn.endswith(".in"):continue
  with open(os.path.join(idir,fn),encoding="utf-8") as fh:d=json.load(fh)
  lab,on=solve(d["timestamps"],d["values"])
  with open(os.path.join(odir,fn[:-3]+".out"),"w",encoding="utf-8") as fh:
   fh.write(json.dumps({"label":lab,"onset_time":on})+"\n")
if __name__=="__main__":main()
