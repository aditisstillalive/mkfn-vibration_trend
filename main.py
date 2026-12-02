import json,os,math
from statistics import median as M
L=math.log
def Q(a):a=sorted(a);return a[int(.85*len(a))]
def C(T,V):
 n=len(T);Y=[L(v)for v in V];S=sorted(Y);c=-1e9
 for g in sorted(range(n-1),key=lambda k:S[k]-S[k+1])[:30]:
  if S[g+1]-S[g]<L(1.4):break
  x=(S[g]+S[g+1])/2;h=[k for k in range(n)if Y[k]>x];z=len(h)
  if z>5 and M(S[:g+1])<M(S[g+1:])-L(8 if n-h[0]-z<.1*(n-z)else 3):c=x;break
 A=[k for k in range(n)if Y[k]>c];ta=[T[k]for k in A]
 if len(A)<15 or ta[-1]-ta[0]<14:return'insufficient_data',None
 ya=[Y[k]for k in A];m=len(A)
 R={0}|{j for j in range(1,m)if ta[j]-ta[j-1]>(1.5 if A[j]-A[j-1]>1 else 4)}
 sg=1.4826*M([abs(ya[j]-ya[j-1])for j in range(1,m)])/2**.5
 G=max(L(1.6),6*sg);gl=set();p=0
 for j in range(1,m):
  a=ya[j]-ya[p]
  if j<m-1:
   b=ya[j]-ya[j+1]
   if abs(a)>G<abs(b)and a*b>0 and abs(ya[p]-ya[j+1])<G:gl.add(j);continue
  elif m>2 and abs(a)>G>abs(ya[p]-ya[p-1]):gl.add(j);continue
  p=j
 t,y,rw,sd,st=[],[],[],[],[];lr=-1e9;i=0
 for j in range(m):
  if j in R:lr=ta[j];i+=1
  if j not in gl:
   if t and ta[j]-t[-1]>3:i+=1
   t+=[ta[j]];y+=[ya[j]];rw+=[j and ta[j]-lr<3];sd+=[i];st+=[j>0 and j in R]
 N=len(t);w=-(-N//1500);x=range(0,N,w);t=[t[i]for i in x];y=[M(y[i:i+w])for i in x];rw=[rw[i]for i in x];sd=[sd[i]for i in x];st=[any(st[i:i+w])for i in x];N=len(t)
 s=[M([y[j]for j in range(max(0,k-2),min(N,k+3))if sd[j]==sd[k]])for k in range(N)]
 d=max(L(1.1),3*sg);k=0
 while k<N:
  if k<6 or t[k]-t[0]<10:k+=1;continue
  P=[j for j in range(k)if not rw[j]and t[j]<t[k]-5]
  if len(P)<6:P=range(k)
  e=Q([s[j]for j in P]);h=e+d
  if s[k]<=h:k+=1;continue
  j=k
  while j<N and s[j]>h:j+=1
  if j-k<3 or t[j-1]-t[k]<1 and j<N:k=j;continue
  i=k;h=e+d/2
  while i<j-1 and y[i]<=h:i+=1
  while i and y[i-1]>h:i-=1
  o=(t[i-1]+t[i])/2 if i else t[0];b=M([y[x]for x in P]);po=[x for x in range(N)if t[x]>=o];pr=[x for x in range(N)if t[x]<o]
  if len(pr)<6 or t[pr[-1]]-t[pr[0]]<10:k=j;continue
  if len(po)<7 or t[po[-1]]-t[po[0]]<14:break
  u,v=t[po[0]],t[po[-1]];D=v-u;q=v-max(2,.15*D);E=M([y[x]for x in po if t[x]>=q]);a=[y[x]for x in po if u+D/3<=t[x]<q]
  if E-b<.5*(max(s[x]for x in po)-b):
   if st[i]:k=j;continue
   U=max(s[k:j]);r=0
   for x in range(next((x for x in range(s.index(U,k),N)if s[x]<b+.5*(U-b)),N),N):
    r=r+1 if s[x]>b+.8*(U-b)else 0
    if r>2:break
   if r>2:k=j;continue
   return'spike_recovery',o
  if E-(M(a)if a else E)<=max(.08*(E-b),2*sg):return'step_stable',o
  W=[x for x in range(N)if o-20<=t[x]<=t[k]+max(3,t[k]-o)];c=M([y[x]for x in range(N)if o-15<=t[x]<o-3]or[b]);B=1e18;q=o
  for u in[t[x]for x in W if o-12<=t[x]<=t[k]]:
   a=v=e=0
   for x in W:
    r=y[x]-c;e+=r*r
    if t[x]>=u:z=t[x]-u;a+=z*z;v+=z*r
   if a:e-=v*v/a
   if e<B:B=e;q=u
  return'sustained_rise',q
 P=[j for j in range(N-6)if not rw[j]]or range(N)
 e=Q([s[j]for j in P])+d;X=max(s[j]for j in P)
 yc=[ya[j]for j in range(m)if j not in gl];tc=[ta[j]for j in range(m)if j not in gl];k=len(yc)
 while k and yc[k-1]>e:k-=1
 if 2<=len(yc)-k<=5 and k:
  f=tc[k];p=max(x for x in ta if x<f);r=max(ta[x]for x in R if ta[x]<=f)
  if ta[-1]-(p+f)/2<7 and(r==ta[0]or f>r)and M(yc[k:])>X+d:return'insufficient_data',None
 return'no_change',None
I=os.environ.get('MAKEFUN_INPUT_DIR','/input');O=os.environ.get('MAKEFUN_OUTPUT_DIR','/output')
for f in os.listdir(I):
 if f.endswith('.in'):
  b='insufficient_data'
  try:d=json.load(open(I+'/'+f));T=d['timestamps'];b=[b,'no_change'][len(T)>14];l,o=C(T,d['values'])
  except Exception:l,o=b,None
  open(O+'/'+f[:-3]+'.out','w').write(json.dumps({'label':l,'onset_time':o}))
