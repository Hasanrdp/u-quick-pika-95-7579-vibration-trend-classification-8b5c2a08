import json,os
m=lambda a:sorted(a)[len(a)//2]
def c(t,v):
 h=min(.15,.35*m(v));A=[(a,b)for a,b in zip(t,v)if b>=h]
 if len(A)<15 or A[-1][0]-A[0][0]<14:return'insufficient_data',None
 C=[x for i,x in enumerate(A)if i in(0,len(A)-1)or not(x[1]>2.5*max(u:=A[i-1][1],v:=A[i+1][1])or x[1]<min(u,v)/2.5)]
 n=len(C);T=[a for a,_ in C];V=[b for _,b in C]
 G=[m(V[k*n//10:(k+1)*n//10])for k in range(10)]
 e=m(V[-5:]);b0=m(G[:5]);s=m([abs(x-b0)for x in V[:n//2]]);s=max(s,.005*b0);p=max(G);w=max(.12*b0,2.5*s)
 r=0
 while r<n and V[-1-r]>b0+3*s:r+=1
 if r>=2 and T[-1]-T[-r]<14 and m(V[-r:])>b0+max(.2*b0,4*s):return'insufficient_data',None
 if p-b0<w and e-b0<w:return'no_change',None
 q=b0+max(.08*b0,1.25*s);k=next((K for K in range(1,9)if G[K]>q and G[K+1]>q),None)or next((K for K in range(1,10)if G[K]>b0+2.5*s),None)
 if k is None:return'no_change',None
 H=b0+max(3*s,.3*(p-b0));L=b0+1.5*s;o=next((T[j]for j in range((k-1)*n//10,k*n//10)if V[j]>H),None)
 if o is None:o=next((T[j]for j in range(k*n//10,(k+1)*n//10)if V[j]>L),T[k*n//10])
 i=next(j for j,a in enumerate(T)if a>=o)
 if n-i<7 or T[-1]-o<14 or i<6 or T[i-1]-T[0]<10:return'insufficient_data',None
 r=b0+.35*(p-b0)
 if e<=r:
  d=next((j-2 for j in range(i+2,n)if V[j]<=r and V[j-1]<=r and V[j-2]<=r),n-1)
  if d-i>=5:return'spike_recovery',o
  if d-i<5:return'no_change',None
 y=sorted(V)[9*n//10]
 if e<.85*y and e>b0:return'spike_recovery',o
 if e-b0<.4*(p-b0):return'spike_recovery',o
 f=m(V[-n*15//100:]);z=m(V[-n*30//100:-n*15//100])
 return('step_stable'if f-z<max(2.5*s,.05*(e-b0))else'sustained_rise'),o
I=os.getenv('MAKEFUN_INPUT_DIR','/input');O=os.getenv('MAKEFUN_OUTPUT_DIR','/output')
for f in os.listdir(I):
 if f.endswith('.in'):
  d=json.load(open(I+'/'+f));l,o=c(d['timestamps'],d['values']);open(O+'/'+f[:-3]+'.out','w').write(json.dumps({'label':l,'onset_time':o}))
