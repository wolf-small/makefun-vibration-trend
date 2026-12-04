import math,json,os
from statistics import median as M
def S(a,m=None):
 if m is None:m=M(a)
 return 1.4826*M([abs(x-m) for x in a]) if a else 0.0
def L(ts,ys):
 n=len(ts)
 if n<2:return (ys[0] if ys else 0.0),0.0
 mt=sum(ts)/n;my=sum(ys)/n
 sxx=sum((x-mt)**2 for x in ts);sxy=sum((x-mt)*(y-my) for x,y in zip(ts,ys))
 b=sxy/sxx if sxx else 0.0
 return my-b*mt,b
def R(y,w=5):
 n=len(y);h=w//2
 return [M(y[max(0,i-h):min(n,i+h+1)]) for i in range(n)]
def I(x0,x1,y0,y1,lvl):
 return x0+(x1-x0)*(lvl-y0)/(y1-y0) if y1!=y0 else x1
def K(x,t):
 return min(max(x,t[0]),t[-1])
def G(a,c0,c1):
 return [x for x in a if abs(x-c0)<=abs(x-c1)],[x for x in a if abs(x-c0)>abs(x-c1)]
def C(t,v):
 n=len(t);y=[math.log(max(x,1e-300)) for x in v]
 gl=set()
 for j in range(1,n-1):
  d1=y[j]-y[j-1];d2=y[j]-y[j+1]
  if d1*d2>0 and min(abs(d1),abs(d2))>0.8:gl.add(j)
 ng=[j for j in range(n) if j not in gl]
 s=sorted(y[j] for j in ng);act=list(range(n))
 if len(s)>1:
  g,i=max((s[j+1]-s[j],j) for j in range(len(s)-1))
  if g>=0.4:
   cut=(s[i]+s[i+1])/2
   low=[j for j in ng if y[j]<=cut];high=[j for j in ng if y[j]>cut]
   if len(low)>=5 and len(high)>=5:
    rl=M([y[j] for j in high])-M([y[j] for j in low])
    if rl>=1.1:
     tlo=[t[j] for j in low];thi=[t[j] for j in high]
     a,b=min(thi),max(thi);c,d=min(tlo),max(tlo)
     ctd=sum(1 for x in tlo if x<a)>=2 and sum(1 for x in tlo if x>b)>=2
     cp=d<a
     cf=len(low)>=6 and d-c>=10 and len(high)>=7 and b-a>=14
     sp=len(low)/max(d-c,1e-9)<0.6*len(high)/max(b-a,1e-9)
     if not ctd and not (cp and len(high)<7) and not (cp and rl<2.1 and cf and not sp):
      act=[j for j in range(n) if y[j]>cut]
 at=[t[j] for j in act];ay=[y[j] for j in act];m=len(at)
 if m<15 or at[-1]-at[0]<14:return "insufficient_data",None
 keep=[j for j in act if j not in gl]
 if len(keep)>=15:ct=[t[j] for j in keep];cy=[y[j] for j in keep]
 else:ct,cy=at,ay
 cn=len(ct);sm=R(cy,5);end_med=M(cy[-max(6,cn//5):])
 pk_idx=max(range(cn),key=lambda j:sm[j]);pk=sm[pk_idx];wstart=max(0,pk_idx-2)
 if wstart>=6 and ct[wstart-1]-ct[0]>=10:
  spre0=M(cy[:wstart])
  if pk-spre0>0.25:
   midlvl=spre0+0.5*(pk-spre0);j=pk_idx
   while j>0 and sm[j-1]>midlvl:j-=1
   if j>=6 and ct[j-1]-ct[0]>=10:
    pre_seg=cy[:j];spre=M(pre_seg);ssig=S(pre_seg,spre);rng=pk-spre
    if rng>0.25 and rng>4*1.25*ssig/math.sqrt(len(pre_seg)):
     rec=(pk-end_med)/rng;midlvl=spre+0.5*rng
     elev=[jj for jj in range(j,cn) if cy[jj]>midlvl]
     elev_span=ct[elev[-1]]-ct[elev[0]] if len(elev)>=2 else 0
     pre_above=sum(1 for x in pre_seg if x>midlvl)/max(len(pre_seg),1)
     decay=False
     if elev_span<6:
      if len(elev)>=4:
       h=len(elev)//2
       if M([cy[x] for x in elev[:h]])-M([cy[x] for x in elev[h:]])>0.45:decay=True
      elif len(elev)==3 and cy[elev[0]]-cy[elev[-1]]>0.45:decay=True
     so=I(ct[j-1],ct[j],sm[j-1],sm[j],midlvl)
     post_cnt=sum(1 for x in ct if x>=so)
     if rec>0.45 and len(elev)>=3 and elev_span>=2 and post_cnt>=7 and ct[-1]-so>=14 and pre_above<0.2 and not decay:
      return "spike_recovery",K(so,t)
 def F(cy2):
  nn=len(cy2);SS=[0.0];SS2=[0.0]
  for x in cy2:SS.append(SS[-1]+x);SS2.append(SS2[-1]+x*x)
  def e(a,b):
   mm=b-a;ss=SS[b]-SS[a];return SS2[b]-SS2[a]-ss*ss/mm
  return min(range(5,nn-4),key=lambda kk:e(0,kk)+e(kk,nn))
 def T(ct2,cy2):
  nn=len(cy2);St=[0.0];Sy=[0.0];Stt=[0.0];Sty=[0.0];Syy=[0.0]
  for x,yy in zip(ct2,cy2):
   St.append(St[-1]+x);Sy.append(Sy[-1]+yy);Stt.append(Stt[-1]+x*x);Sty.append(Sty[-1]+x*yy);Syy.append(Syy[-1]+yy*yy)
  def e(a,b):
   mm=b-a
   if mm<2:return 0.0
   st=St[b]-St[a];sy=Sy[b]-Sy[a];stt=Stt[b]-Stt[a];sty=Sty[b]-Sty[a];syy=Syy[b]-Syy[a]
   den=mm*stt-st*st
   if den<=0:return syy-sy*sy/mm
   b=(mm*sty-st*sy)/den;a=(sy-b*st)/mm
   return syy-b*sty-a*sy
  return min(range(5,nn-4),key=lambda kk:e(0,kk)+e(kk,nn))
 def A(ct2,cy2):
  nn=len(cy2)
  if nn<10:return False,None,None
  kk=F(cy2);pre=cy2[:kk];post=cy2[kk:]
  pre_med=M(pre);post_med=M(post);shift=post_med-pre_med
  sig_pre=S(pre,pre_med);sig_post=S(post,post_med)
  se=math.sqrt((1.25*sig_pre)**2/max(len(pre),1)+(1.25*sig_post)**2/max(len(post),1))
  if not (shift>0.12 and (se==0 or shift>4*se)):return False,None,None
  sm9=R(cy2,9);thr=pre_med+max(0.04*(post_med-pre_med),0.5*sig_pre);j=kk
  while j>0 and sm9[j-1]>thr:j-=1
  oi=j
  if not (oi>=6 and ct2[oi-1]-ct2[0]>=10 and nn-oi>=7 and ct2[-1]-ct2[oi]>=14):return False,None,None
  _,b_pre=L(ct2[:oi],sm9[:oi]);_,b_post=L(ct2[oi:],sm9[oi:])
  if b_post>0 and b_pre>0.5*b_post and b_pre*(ct2[oi-1]-ct2[0])>0.2:return False,None,None
  srt=sorted(cy2);c0=srt[len(srt)//4];c1=srt[3*len(srt)//4]
  for _ in range(12):
   g0,g1=G(cy2,c0,c1)
   if not g0 or not g1:break
   nc0=sum(g0)/len(g0);nc1=sum(g1)/len(g1)
   if abs(nc0-c0)<1e-9 and abs(nc1-c1)<1e-9:c0,c1=nc0,nc1;break
   c0,c1=nc0,nc1
  g0,g1=G(cy2,c0,c1)
  if g0 and g1 and min(len(g0),len(g1))>=0.2*nn:
   sw=math.sqrt((S(g0)**2*len(g0)+S(g1)**2*len(g1))/nn)
   if sw>0 and abs(c1-c0)>4*sw:
    shifts=[]
    for c in (c0,c1):
     o=c1 if c==c0 else c0
     pc=[cy2[i] for i in range(kk) if abs(cy2[i]-c)<=abs(cy2[i]-o)]
     qc=[cy2[i] for i in range(kk,nn) if abs(cy2[i]-c)<=abs(cy2[i]-o)]
     if len(pc)>=4 and len(qc)>=4:shifts.append(M(qc)-M(pc))
    if len(shifts)==2 and min(shifts)<=0.12:return False,None,None
  end_lvl=M(cy2[-max(5,nn//10):]);post2_t=ct2[oi:];post2_y=cy2[oi:];span2=post2_t[-1]-post2_t[0]
  q1=[yy for xx,yy in zip(post2_t,post2_y) if post2_t[0]+0.25*span2<=xx<=post2_t[0]+0.5*span2]
  if len(q1)<3:
   a1=int(len(post2_y)*0.25);a2=max(a1+1,int(len(post2_y)*0.5));q1=post2_y[a1:a2]
  q1_med=M(q1) if q1 else M(post2_y)
  if end_lvl-q1_med>0.18 and b_post*span2>0.25:
   onset_w=ct2[0] if oi==0 else I(ct2[oi-1],ct2[oi],sm9[oi-1],sm9[oi],thr)
   k2=T(ct2,cy2)
   onset=min(onset_w,ct2[k2]) if ct2[k2]>=onset_w-12 else onset_w
   return True,"sustained_rise",onset
  onset=I(ct2[kk-1],ct2[kk],cy2[kk-1],cy2[kk],(pre_med+post_med)/2)
  return True,"step_stable",onset
 conf,label,onset=A(ct,cy)
 if conf:return label,K(onset,t)
 if cn>=12:
  base_seg=cy[:-6];bmed=M(base_seg);bsig=S(base_seg,bmed);thr=bmed+max(0.3,4*bsig)
  j=cn;miss=0;elev=0;first_elev=None
  while j>0:
   if cy[j-1]>thr:elev+=1;first_elev=j-1;j-=1
   elif miss==0 and elev>0:miss+=1;j-=1
   else:break
  if 2<=elev<=5 and j>=6 and ct[j-1]-ct[0]>=10 and first_elev is not None:
   conf2,label2,onset2=A(ct[:j],cy[:j])
   if conf2:return label2,K(onset2,t)
   if max(cy[:j])<M(cy[first_elev:])-0.1:
    pre_times=[x for x in at if x<ct[first_elev]]
    if pre_times and at[-1]-(pre_times[-1]+ct[first_elev])/2<7:return "insufficient_data",None
 return "no_change",None
def main():
 idir=os.environ.get("MAKEFUN_INPUT_DIR","/input");odir=os.environ.get("MAKEFUN_OUTPUT_DIR","/output")
 os.makedirs(odir,exist_ok=True)
 for fn in sorted(os.listdir(idir)):
  if not fn.endswith(".in"):continue
  try:
   d=json.load(open(os.path.join(idir,fn)))
   lab,on=C(d["timestamps"],d["values"])
   if lab in ("no_change","insufficient_data"):on=None
   elif on is None or not math.isfinite(on):lab,on="no_change",None
   else:on=min(max(float(on),float(d["timestamps"][0])),float(d["timestamps"][-1]))
  except Exception:
   lab,on="no_change",None
  with open(os.path.join(odir,fn[:-3]+".out"),"w") as f:
   f.write(json.dumps({"label":lab,"onset_time":on})+"\n")
if __name__=="__main__":main()
