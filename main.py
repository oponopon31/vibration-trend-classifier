# Vibration trend classifier: log-space, floor/glitch-robust model comparison.
# Flat/step/kink/spike fits with prefix sums, plus the brief's rules A/B/C.
import json,math,os
def m(a):
 a=sorted(a);return a[len(a)//2]
def c(t,v):
 y=[math.log(x) for x in v];n=len(y);s=sorted(y);d=s[n//2];f=set()
 k=[(s[i+1]-s[i],i) for i in range(n-1) if s[i]<d and s[i+1]<d and s[i+1]-s[i]>.4]
 k=sorted(k,reverse=True) or sorted([(s[i+1]-s[i],i) for i in range(n-1) if s[i+1]-s[i]>1],reverse=True)
 for g,i in k:
  h=(s[i]+s[i+1])/2;L=[j for j in range(n) if y[j]<h];U=[j for j in range(n) if y[j]>=h]
  if len(L)>1 and len(U)>4:
   a=min(t[j] for j in U);b=max(t[j] for j in U)
   if sum(1 for j in L if a<t[j]<b)>1 or g>2 or (b-a)/(t[-1]-t[0])<.15 and g>1.2:f=set(L);break
 A=[(t[i],y[i]) for i in range(n) if i not in f];z=len(A)
 if z<15 or A[-1][0]-A[0][0]<14:return 'insufficient_data',None
 w=[a[1] for a in A];e=[]
 for i in range(z):
  x=sorted(w[max(0,i-1):i+2]);e.append(x[len(x)//2])
 q=[a[0] for a in A]
 if z>240:
  h=z//240;q=q[::h];e=e[::h];z=len(q)
 P=[0.]*(z+1);Q=[0.]*(z+1);R=[0.]*(z+1);S=[0.]*(z+1);W=[0.]*(z+1)
 for i in range(z):
  P[i+1]=P[i]+q[i];Q[i+1]=Q[i]+e[i];R[i+1]=R[i]+q[i]*q[i];S[i+1]=S[i]+q[i]*e[i];W[i+1]=W[i]+e[i]*e[i]
 def F(a,b):
  x=b-a;return W[b]-W[a]-(Q[b]-Q[a])**2/x
 def G(a,b):
  x=b-a
  if x<2:return 9e18,0.
  p=P[b]-P[a];s=Q[b]-Q[a];r=R[b]-R[a];u=S[b]-S[a];w=W[b]-W[a];X=r-p*p/x;Y=w-s*s/x;Z=u-p*s/x
  if X<=0:return Y,0.
  v=Y-Z*Z/X
  return (v if v>0 else 0.),Z/X
 def K(a,b):
  x=b-a
  if x<2:return 9e18,0.
  o=Q[a]/a;k=q[a];p=(P[b]-P[a])-x*k;r=(R[b]-R[a])-2*k*(P[b]-P[a])+x*k*k;u=(S[b]-S[a])-k*(Q[b]-Q[a])-o*p;w=W[b]-W[a];B=w-2*o*(Q[b]-Q[a])+x*o*o
  if r<=0:return B,0.
  v=B-u*u/r
  return (v if v>0 else 0.),u/r
 O=F(0,z);a=q[0];b=q[-1];B=m(e[:max(6,z//2)])
 for j in range(2,6):
  if z-j>5 and b-q[z-j]<7 and m(e[z-j:])>B+.4 and m(e[z-j-5:z-j])<B+.4:return 'insufficient_data',None
 D=[];s=None;r=None;p=None;T=[]
 for k in range(6,z-6):
  if q[k-1]-a<10 or b-q[k]<14:continue
  x=F(0,k)+F(k,z)
  if s is None or x<s[0]:s=(x,k)
  x,l=K(k,z);x+=F(0,k)
  if r is None or x<r[0]:r=(x,k,l)
  s1,l1=G(0,k);s2,l2=G(k,z)
  if l2>l1 and l2>0:
   x=s1+s2
   if p is None or x<p[0]:p=(x,k,l2)
 if s:
  x,k=s;d=(Q[z]-Q[k])/(z-k)-Q[k]/k
  if x<.75*O and d>.15:D.append((x,'step_stable',k))
 if r:
  x,k,l=r
  if x<.75*O and l>0 and l*(b-q[k])>.25:D.append((x,'sustained_rise',k));T.append(q[k])
 if p:
  x,k,l=p
  if x<.75*O and l*(b-q[k])>.25:D.append((x,'sustained_rise',k));T.append(q[k])
 o=None
 for k1 in range(6,z-9):
  if q[k1-1]-a<10 or b-q[k1]<14:continue
  for k2 in range(k1+3,z-1):
   x=F(0,k1)+F(k1,k2)+F(k2,z)
   if o is None or x<o[0]:o=(x,k1,k2)
 if o:
  x,k1,k2=o;d=Q[k1]/k1;h=(Q[k2]-Q[k1])/(k2-k1);j=(Q[z]-Q[k2])/(z-k2)
  if x<.75*O and h-d>.25 and abs(j-d)<.5*(h-d):D.append((x,'spike_recovery',k1))
 if D:
  D.sort(key=lambda z:z[0])
  x,y,k=D[0]
  if y=='sustained_rise' and len(T)>1:return y,sum(T)/len(T)
  return y,(q[k-1]+q[k])/2
 return 'no_change',None
def main():
 D=os.environ.get('MAKEFUN_INPUT_DIR','/input');O=os.environ.get('MAKEFUN_OUTPUT_DIR','/output')
 os.makedirs(O,exist_ok=True)
 for n in os.listdir(D):
  if n.endswith('.in'):
   d=json.load(open(os.path.join(D,n)));l,o=c(d['timestamps'],d['values'])
   open(os.path.join(O,n[:-3]+'.out'),'w').write(json.dumps({'label':l,'onset_time':o}))
if __name__=='__main__':main()
