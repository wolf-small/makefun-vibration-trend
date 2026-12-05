import math as m,json,os
from statistics import median as M
Q,Z,U,W,Y=range,len,sum,min,max
D="insufficient_data";N="no_change"
def S(a,p=None):
 if p is None:p=M(a)
 return 1.4826*M([abs(x-p) for x in a]) if a else 0.0
def L(ts,ys):
 n=Z(ts)
 if n<2:return (ys[0] if ys else 0.0),0.0
 mt=U(ts)/n;my=U(ys)/n
 sxx=U((x-mt)**2 for x in ts);sxy=U((x-mt)*(y-my) for x,y in zip(ts,ys))
 b=sxy/sxx if sxx else 0.0
 return my-b*mt,b
def R(y,w):
 n=Z(y);h=w//2
 return [M(y[Y(0,i-h):W(n,i+h+1)]) for i in Q(n)]
def I(x0,x1,y0,y1,l):
 return x0+(x1-x0)*(l-y0)/(y1-y0) if y1!=y0 else x1
def K(x,t):
 return W(Y(x,t[0]),t[-1])
def G(a,c0,c1):
 return [x for x in a if abs(x-c0)<=abs(x-c1)],[x for x in a if abs(x-c0)>abs(x-c1)]
def C(t,v):
 n=Z(t);y=[m.log(Y(x,1e-300)) for x in v]
 gl=set()
 for j in Q(1,n-1):
  d1=y[j]-y[j-1];d2=y[j]-y[j+1]
  if d1*d2>0 and W(abs(d1),abs(d2))>0.8:gl.add(j)
 ng=[j for j in Q(n) if j not in gl]
 s=sorted(y[j] for j in ng);act=list(Q(n))
 if Z(s)>1:
  g,i=Y((s[j+1]-s[j],j) for j in Q(Z(s)-1))
  if g>=0.4:
   cut=(s[i]+s[i+1])/2
   low=[j for j in ng if y[j]<=cut];high=[j for j in ng if y[j]>cut]
   if Z(low)>=5 and Z(high)>=5:
    rl=M([y[j] for j in high])-M([y[j] for j in low])
    if rl>=1.1:
     tlo=[t[j] for j in low];thi=[t[j] for j in high]
     a,b=W(thi),Y(thi);c,d=W(tlo),Y(tlo)
     ctd=U(1 for x in tlo if x<a)>=2 and U(1 for x in tlo if x>b)>=2
     cp=d<a
     cf=Z(low)>=6 and d-c>=10 and Z(high)>=7 and b-a>=14
     sp=Z(low)/Y(d-c,1e-9)<0.6*Z(high)/Y(b-a,1e-9)
     if not ctd and not (cp and Z(high)<7) and not (cp and rl<2.1 and cf and not sp):
      act=[j for j in Q(n) if y[j]>cut]
 at=[t[j] for j in act];ay=[y[j] for j in act];k=Z(at)
 if k<15 or at[-1]-at[0]<14:return D,None
 keep=[j for j in act if j not in gl]
 if Z(keep)>=15:ct=[t[j] for j in keep];cy=[y[j] for j in keep]
 else:ct,cy=at,ay
 cn=Z(ct);sm=R(cy,5);em=M(cy[-Y(6,cn//5):])
 pi=Y(Q(cn),key=lambda j:sm[j]);pk=sm[pi];ws=Y(0,pi-2)
 if ws>=6 and ct[ws-1]-ct[0]>=10:
  s0=M(cy[:ws])
  if pk-s0>0.25:
   ml=s0+0.5*(pk-s0);j=pi
   while j>0 and sm[j-1]>ml:j-=1
   if j>=6 and ct[j-1]-ct[0]>=10:
    ps=cy[:j];sp2=M(ps);sg=S(ps,sp2);rg=pk-sp2
    if rg>0.25 and rg>4*1.25*sg/m.sqrt(Z(ps)):
     rec=(pk-em)/rg;ml=sp2+0.5*rg
     el=[q for q in Q(j,cn) if cy[q]>ml]
     es=ct[el[-1]]-ct[el[0]] if Z(el)>=2 else 0
     pa=U(1 for x in ps if x>ml)/Y(Z(ps),1)
     dc=False
     if es<6:
      if Z(el)>=4:
       h=Z(el)//2
       if M([cy[x] for x in el[:h]])-M([cy[x] for x in el[h:]])>0.45:dc=True
      elif Z(el)==3 and cy[el[0]]-cy[el[-1]]>0.45:dc=True
     so=I(ct[j-1],ct[j],sm[j-1],sm[j],ml)
     pc=U(1 for x in ct if x>=so)
     if rec>0.45 and Z(el)>=3 and es>=2 and pc>=7 and ct[-1]-so>=14 and pa<0.2 and not dc:
      return "spike_recovery",K(so,t)
 def F(cy2):
  nn=Z(cy2);SS=[0.0];S2=[0.0]
  for x in cy2:SS.append(SS[-1]+x);S2.append(S2[-1]+x*x)
  def e(a,b):
   mm=b-a;ss=SS[b]-SS[a];return S2[b]-S2[a]-ss*ss/mm
  return W(Q(5,nn-4),key=lambda kk:e(0,kk)+e(kk,nn))
 def T(ct2,cy2):
  nn=Z(cy2);St=[0.0];Sy=[0.0];Stt=[0.0];Sty=[0.0];Syy=[0.0]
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
  return W(Q(5,nn-4),key=lambda kk:e(0,kk)+e(kk,nn))
 def A(ct2,cy2):
  nn=Z(cy2)
  if nn<10:return False,None,None
  kk=F(cy2);pre=cy2[:kk];post=cy2[kk:]
  pm=M(pre);qm=M(post);sh=qm-pm
  sp=S(pre,pm);sq=S(post,qm)
  se=m.sqrt((1.25*sp)**2/Y(Z(pre),1)+(1.25*sq)**2/Y(Z(post),1))
  if not (sh>0.12 and (se==0 or sh>4*se)):return False,None,None
  s9=R(cy2,9);thr=pm+Y(0.04*(qm-pm),0.5*sp);j=kk
  while j>0 and s9[j-1]>thr:j-=1
  oi=j
  if not (oi>=6 and ct2[oi-1]-ct2[0]>=10 and nn-oi>=7 and ct2[-1]-ct2[oi]>=14):return False,None,None
  _,bp=L(ct2[:oi],s9[:oi]);_,bq=L(ct2[oi:],s9[oi:])
  if bq>0 and bp>0.5*bq and bp*(ct2[oi-1]-ct2[0])>0.2:return False,None,None
  sr=sorted(cy2);c0=sr[Z(sr)//4];c1=sr[3*Z(sr)//4]
  for _ in Q(12):
   g0,g1=G(cy2,c0,c1)
   if not g0 or not g1:break
   nc0=U(g0)/Z(g0);nc1=U(g1)/Z(g1)
   if abs(nc0-c0)<1e-9 and abs(nc1-c1)<1e-9:c0,c1=nc0,nc1;break
   c0,c1=nc0,nc1
  g0,g1=G(cy2,c0,c1)
  if g0 and g1 and W(Z(g0),Z(g1))>=0.2*nn:
   sw=m.sqrt((S(g0)**2*Z(g0)+S(g1)**2*Z(g1))/nn)
   if sw>0 and abs(c1-c0)>4*sw:
    shs=[]
    for c in (c0,c1):
     o=c1 if c==c0 else c0
     pc=[cy2[i] for i in Q(kk) if abs(cy2[i]-c)<=abs(cy2[i]-o)]
     qc=[cy2[i] for i in Q(kk,nn) if abs(cy2[i]-c)<=abs(cy2[i]-o)]
     if Z(pc)>=4 and Z(qc)>=4:shs.append(M(qc)-M(pc))
    if Z(shs)==2 and W(shs)<=0.12:return False,None,None
  el2=M(cy2[-Y(5,nn//10):]);pt=ct2[oi:];py=cy2[oi:];s2=pt[-1]-pt[0]
  q1=[yy for xx,yy in zip(pt,py) if pt[0]+0.25*s2<=xx<=pt[0]+0.5*s2]
  if Z(q1)<3:
   a1=int(Z(py)*0.25);a2=Y(a1+1,int(Z(py)*0.5));q1=py[a1:a2]
  qm2=M(q1) if q1 else M(py)
  if el2-qm2>0.18 and bq*s2>0.25:
   ow=ct2[0] if oi==0 else I(ct2[oi-1],ct2[oi],s9[oi-1],s9[oi],thr)
   k2=T(ct2,cy2)
   onset=W(ow,ct2[k2]) if ct2[k2]>=ow-12 else ow
   return True,"sustained_rise",onset
  onset=I(ct2[kk-1],ct2[kk],cy2[kk-1],cy2[kk],(pm+qm)/2)
  return True,"step_stable",onset
 ok,lb,on=A(ct,cy)
 if ok:return lb,K(on,t)
 if cn>=12:
  bs=cy[:-6];bm=M(bs);bg=S(bs,bm);thr=bm+Y(0.3,4*bg)
  j=cn;ms=0;ev=0;fe=None
  while j>0:
   if cy[j-1]>thr:ev+=1;fe=j-1;j-=1
   elif ms==0 and ev>0:ms+=1;j-=1
   else:break
  if 2<=ev<=5 and j>=6 and ct[j-1]-ct[0]>=10 and fe is not None:
   ok2,lb2,on2=A(ct[:j],cy[:j])
   if ok2:return lb2,K(on2,t)
   if Y(cy[:j])<M(cy[fe:])-0.1:
    pt2=[x for x in at if x<ct[fe]]
    if pt2 and at[-1]-(pt2[-1]+ct[fe])/2<7:return D,None
 return N,None
def main():
 E,J=os.environ.get,os.path.join
 idir=E("MAKEFUN_INPUT_DIR","/input");odir=E("MAKEFUN_OUTPUT_DIR","/output")
 os.makedirs(odir,exist_ok=True)
 for fn in sorted(os.listdir(idir)):
  if not fn.endswith(".in"):continue
  try:
   d=json.load(open(J(idir,fn)));ts=d["timestamps"]
   lab,on=C(ts,d["values"])
   if lab in (N,D):on=None
   elif on is None or not m.isfinite(on):lab,on=N,None
   else:on=W(Y(float(on),float(ts[0])),float(ts[-1]))
  except Exception:
   lab,on=N,None
  with open(J(odir,fn[:-3]+".out"),"w") as f:
   f.write(json.dumps({"label":lab,"onset_time":on})+"\n")
if __name__=="__main__":main()
