import os,json,math
def m(a):
 s=sorted(a);n=len(s)
 return s[n//2]if n%2 else(s[n//2-1]+s[n//2])/2
def Y(a):return[y for _,y in a]
def W(B,i,j):
 p=sorted((b[1],b[2])for b in B[i:j]);t=sum(c for _,c in p);a=0
 for y,c in p:
  a+=c
  if a*2>=t:return y
 return p[-1][0]if p else 0.
def K(B,i,j):
 if j-i<1:return 0.
 q=W(B,i,j);return sum(b[2]*abs(b[1]-q)for b in B[i:j])
def L(B,i,j):
 w=sum(b[2]for b in B[i:j])
 if w<2 or j-i<2:return K(B,i,j),0.,W(B,i,j)
 x=sum(b[2]*b[0]for b in B[i:j])/w;y=sum(b[2]*b[1]for b in B[i:j])/w
 s=sum(b[2]*(b[0]-x)**2 for b in B[i:j])
 if s<=0:return K(B,i,j),0.,y
 l=sum(b[2]*(b[0]-x)*(b[1]-y)for b in B[i:j])/s;c=y-l*x
 return sum(b[2]*abs(b[1]-c-l*b[0])for b in B[i:j]),l,c
def F(T,V):
 n=len(T)
 if not n:return"insufficient_data",None
 v=sorted(math.log10(x)for x in V);h=None;g0=.18
 for j in range(n-1):
  k=j+1
  if n-k<4:continue
  g=v[j+1]-v[j];r=m(v[k:])-m(v[:k])
  if((k<=.6*n and r>=.477)or(k<=.85*n and r>=.903 and g>=.3))and g>g0:g0=g;h=10**((v[j]+v[j+1])/2)
 A=[(t,x)for t,x in zip(T,V)if h is None or x>h]
 if len(A)<15 or A[-1][0]-A[0][0]<14:return"insufficient_data",None
 TT=[a[0]for a in A];Yv=[math.log(a[1])for a in A]
 def cl(w,th):
  C=[]
  for i in range(len(A)):
   q=[Yv[j]for j in range(max(0,i-w),min(len(A),i+w+1))if j!=i]
   if q and abs(Yv[i]-m(q))>th:continue
   C.append((TT[i],Yv[i]))
  return C if len(C)>=15 else list(zip(TT,Yv))
 C=cl(4,.3);D=cl(2,.9)
 t0,t1=C[0][0],C[-1][0];sp=t1-t0;w=sp/60 if sp>0 else 1.
 bk={}
 for t,y in C:bk.setdefault(min(59,int((t-t0)/w))if w>0 else 0,[]).append((t,y))
 B=[(m([p[0]for p in bk[k]]),m(Y(bk[k])),len(bk[k]))for k in sorted(bk)]
 nb=len(B)
 sg=max(1.4826*m([abs(B[i+1][1]-B[i][1])for i in range(nb-1)])/math.sqrt(2)if nb>2 else .05,.005)
 tw=sum(b[2]for b in B)
 def bc(c,k):return tw*math.log(max(c,1e-9)/tw)+k*math.log(max(tw,2))
 bs=(bc(K(B,0,nb),1),None)
 for s in range(2,nb-2):
  if B[s-1][0]-B[0][0]<8 or B[-1][0]-B[s][0]<10:continue
  e=K(B,0,s);pm=W(B,0,s)
  if W(B,s,nb)>pm+.03:
   b=bc(e+K(B,s,nb),3)
   if b<bs[0]:bs=(b,s)
  er,sl,ic=L(B,s,nb)
  if sl>0 and ic+sl*B[-1][0]>pm+.03:
   b=bc(e+er,4)
   if b<bs[0]:bs=(b,s)
 for s in range(2,nb-3):
  if B[s-1][0]-B[0][0]<8:continue
  e=K(B,0,s);pm=W(B,0,s)
  for e2 in range(s+1,nb-1):
   if B[-1][0]-B[e2][0]<5:continue
   mm=W(B,s,e2)
   if mm<=pm+.03 or W(B,e2,nb)>=mm-.03:continue
   b=bc(e+K(B,s,e2)+K(B,e2,nb),5)
   if b<bs[0]:bs=(b,s)
 s=bs[1]
 def cm(a):
  q=m(a);c=[y for y in a if abs(y-q)<=.18]
  return m(c)if len(c)>=3 else q
 def fo(E,P,f,lo,hi):
  lv=E+f*(P-E)
  for i in range(1,len(C)-1):
   if i<6 or C[i-1][0]-C[0][0]<10 or C[i][0]<lo or C[i][0]>hi:continue
   if m([C[i-1][1],C[i][1],C[i+1][1]])<=lv:continue
   if m(Y(C[i:i+7]))<=lv or m(Y(C[i:i+15]))<=lv:continue
   return i
 def sa(idx):
  E=cm(Y(C[:idx]));po=C[idx:];k=max(4,len(po)//4)
  en=cm(Y(po[-k:]));md=cm(Y(po[len(po)//3:2*len(po)//3]))if len(po)>=6 else en
  pm=cm(Y(po));wn=min(5,len(po));pk=pm
  for i in range(len(po)-wn+1):pk=max(pk,m([po[i+d][1]for d in range(wn)]))
  fh=sum(1 for _,y in po if y>E+.5*(pk-E))/len(po)
  if pk-E>.1 and en-E<.6*(pk-E)and en<pk-.12 and fh<.7:return"spike_recovery",E,pk
  x=sum(t for t,_ in po)/len(po);y=sum(Y(po))/len(po)
  xx=sum((t-x)**2 for t,_ in po);sl=sum((t-x)*(yy-y)for t,yy in po)/xx if xx>0 else 0.
  if en-md>max(.1,.2*(en-E))or(sl*(po[-1][0]-po[0][0])>.3 and en-md>.05):return"sustained_rise",E,en
  return"step_stable",E,pm
 if s is not None:
  st=B[s][0];lo=st-.25*sp;hi=st+.4*sp
  pr=[y for t,y in C if t<st];po=[(t,y)for t,y in C if t>=st]
  if len(pr)>=3 and len(po)>=3:
   idx=fo(cm(pr),cm(Y(po)),.3,lo,hi)
   if idx is None:idx=next((i for i,(t,_)in enumerate(C)if t>=st),len(C)-1)
   lb,E,P=sa(idx)
   for _ in range(3):
    i2=fo(E,P,.08 if lb=="sustained_rise"else .5,lo,hi)
    if i2 is None or i2==idx:break
    idx=i2;lb,E,P=sa(idx)
   if P-E>max(.1,2*sg):
    on=(C[idx-1][0]+C[idx][0])/2 if 0<idx<len(C)else st
    if idx>=6 and C[idx-1][0]-C[0][0]>=10 and len(C)-idx>=7 and C[-1][0]-C[idx][0]>=14:
     return lb,min(max(on,T[0]),T[-1])
 for k in(2,3,4,5):
  if len(D)-k<10:continue
  tl=D[-k:];pr=D[:-k]
  pm=m(Y(pr[-max(10,len(pr)//3):]));tm=m(Y(tl));hh=max(.12,2.5*sg)
  if tm-pm<=hh or min(Y(tl))<=pm+.5*hh:continue
  if tl[-1][1]<tl[0][1]-.5*(tm-pm):continue
  pp=max(m([pr[i][1],pr[i+1][1],pr[i+2][1]])for i in range(len(pr)-2))if len(pr)>2 else pm
  if pp>=tm-.05:continue
  if A[-1][0]-(pr[-1][0]+tl[0][0])/2<7:return"insufficient_data",None
 return"no_change",None
def main():
 i=os.environ.get("MAKEFUN_INPUT_DIR","/input");o=os.environ.get("MAKEFUN_OUTPUT_DIR","/output")
 os.makedirs(o,exist_ok=True)
 for nm in sorted(os.listdir(i)):
  if not nm.endswith(".in"):continue
  d=json.loads(open(os.path.join(i,nm),encoding="utf-8").read().strip().splitlines()[0])
  lb,on=F([float(x)for x in d["timestamps"]],[float(x)for x in d["values"]])
  p=os.path.join(o,nm[:-3]+".out")
  open(p,"w",encoding="utf-8").write(json.dumps({"label":lb,"onset_time":on})+"\n")
  os.chmod(p,0o644)
if __name__=="__main__":main()
