"""HV 2153 in two OGLE campaigns. All inputs are local."""
from pathlib import Path
import numpy as np,pandas as pd,io,zipfile,hashlib,json,erfa
from scipy.optimize import least_squares
from scipy.linalg import eigh
from scipy.interpolate import BSpline
from astropy.wcs import WCS
from astropy.io import fits
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ap=Path(__file__).resolve().parent/'input'
dest=ap.parent/'replay'
dest.mkdir(exist_ok=True)
for path,digest in json.loads((ap/'hashes.json').read_bytes()).items():
 assert hashlib.sha256((ap/path).read_bytes()).hexdigest()==digest,path
def save(p,d):
 (dest/p).write_text(json.dumps(d,sort_keys=True,indent=2,ensure_ascii=True,allow_nan=False,default=lambda v:v.tolist())+'\n','ascii')
def output(p,d):
 d.to_csv(dest/(p+'.csv'),index=False,float_format='%.12g')


def df(p,**kwargs):
    import pandas as pd
    return pd.read_csv(p,dtype={'source_id':'str','dr3_source_id':'str','tic':'str'},**kwargs)


def robust(y):
    return 1.4826*np.median(np.abs(y-np.median(y)))


def data(oid,band='I'):
 p=ap/'phot'/band/(oid+'.dat')
 t,m,e=np.loadtxt(p).T
 keep=np.isfinite(t+m+e)&(e>0)&(e<.17)&(np.abs(m-np.median(m))<2.1)
 t,m,e=t[keep],m[keep],e[keep]
 y=10**(-.4*(m-np.percentile(m,15.)))
 return t,y,np.hypot(y*(.4*np.log(10))*e,.008)
def reg(x,y,e,grp=None):
 m=np.ones(len(y),bool)
 err=e.copy()
 for j in range(4):
  A=x[m]/err[m,None]
  z=np.linalg.pinv(A)
  b=z@(y[m]/err[m])
  rr=y-x@b
  if j==3:break
  floor=robust(rr[m])
  err=np.hypot(e,floor)
  m&=np.abs(rr)<5.*err
 if grp is not None:
  g=grp[m];v=rr[m]/err[m]
  a=np.stack([z[:,g==k]@v[g==k]for k in np.unique(g)])
  cov=a.T@a*len(a)/(len(a)-1)*m.sum()/(m.sum()-len(b))
 else:cov=z@z.T
 return b,cov,m,rr
def residual(u):
 return (u+.5)%1.-.5
def harmonics(u,n=2):
 return np.column_stack([f(i*2*np.pi*u)for i in range(1,n+1) for f in [np.cos,np.sin]])


def regions(t,y,e,r,core=.05,wide=.09,N=2,poly=4):
 u=(t-r.E)/r.P
 w=(t-r.TL)/r.L
 X=harmonics(w,N)
 b=[];c=[];masks=[]
 for phase in [0,.5,.25,.75]:
  dx=residual(u-phase)/(core if phase in (0.,.5)else wide)
  mask=np.abs(dx)<1
  if mask.sum()<N*2+poly+4 or np.ptp(t[mask])<1.3*r.L:raise ValueError((r.id,phase,mask.sum()))
  a=np.column_stack([X[mask],np.polynomial.legendre.legvander(dx[mask],poly)])
  z,v,m,err=reg(a,y[mask],e[mask],np.floor(w[mask]+.5))
  b.append(z[:2*N+1])
  c.append(v[:2*N+1,:2*N+1])
  masks.append(m.sum())
 return np.stack(b),np.stack(c),np.array(masks)
def stat(B):
 q=(B[2]+B[3])*.5
 h=q[:-1];den=h@h
 amp=np.sqrt(den)
 dot=B[:,:-1]@h/max(den,.015**2)
 rel=B[:,-1]/q[-1]
 a,b,l,r=dot
 s,t=rel[:2]
 return np.array([amp,a,b,a-b,a-s,b-t,(a-s)-(b-t),l,r,s,t])
fields='amp prim sec diff pabs sabs rel q1 q2 dpri dsec'.split()


def ring(r,core=.022,k=40):
 t,y,e=data(r.id)
 u=(t-r.E)/r.P
 w=(t-r.TL)/r.L
 X=harmonics(w)
 b,c,n=regions(t,y,e,r)
 q=b[2:,:-1].mean(axis=0)
 out=[]
 for phase in np.arange(k)/k:
  dx=residual(u-phase)/core
  m=np.abs(dx)<1
  if m.sum()<15:continue
  A=np.column_stack([X[m],np.polynomial.legendre.legvander(dx[m],2)])
  v,V,sel,err=reg(A,y[m],e[m],np.floor(w[m]+.5))
  out.append([phase,sel.sum(),v[4],v[:4]@q/(q@q),np.sqrt(q@V[:4,:4]@q)/(q@q),np.linalg.norm(v[:4])/np.linalg.norm(q)])
 return np.array(out)


def older(r):
 t,y,e=np.loadtxt(ap/'iii'/(r.old+'.dat')).T
 t+=2450000.
 keep=np.isfinite(t+y+e)&(e>0)&(e<.17)&(np.abs(y-np.median(y))<2.1)
 t,m,e=t[keep],y[keep],e[keep]
 y=10**(-.4*(m-np.percentile(m,15.)))
 return t,y,np.hypot(y*(.4*np.log(10))*e,.008)
def xlist():
 x=df(ap/'ap_magellanic.csv').merge(df(ap/'ap_alias.csv'),on='id',validate='one_to_one')
 return x


def sun(t,ra,dec):
 t=np.array(t)
 g=np.linspace(t.min()-.2,t.max()+.2,int((t.max()-t.min())/3.)+3)
 h,b=erfa.epv00(2450000.,g-2450000.)
 a,d=np.deg2rad(ra),np.deg2rad(dec)
 s=(h['p']-b['p'])@np.array([np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)])
 return np.interp(t,g,s)*499.00478384/86400
def asas(r,band='g'):
 d=df(ap/(r.id+'_asas.csv'))
 d=d[(d.quality==0)&(d.band==band)&(d.flux_err>0)&np.isfinite(d.flux)].copy()
 s=next(df(ap/'ap_gaia.csv').query("name==@r.id").itertuples())
 t=d.bjd.to_numpy()
 # From UTC JD and the archive light time, apply the Sun-barycentre correction.
 t=t+sun(t,s.ra,s.dec)-np.where(t<2457754.5,68.184,69.184)/86400
 y=d.flux.to_numpy()
 e=d.flux_err.to_numpy()
 return t,y,e,d.camera.to_numpy()
def reference(r):
 t,y,e=data(r.id)
 b,c,m=regions(t,y,e,r)
 return b[2:,:-1].mean(axis=0)
def asfit(r,band='g',N=2,poly=4):
 t,y,e,cam=asas(r,band)
 u=(t-r.E)/r.P
 w=(t-r.TL)/r.L
 X=harmonics(w,N)
 Q=reference(r)[:2*N];Q=Q/np.linalg.norm(Q)
 rows=[]
 for phase in [0.,.5,.25,.75]:
  dx=residual(u-phase)/(.05 if phase in (0.,.5)else .09)
  mask=np.abs(dx)<1
  A=np.polynomial.legendre.legvander(dx[mask],poly)
  a=np.column_stack([X[mask],*[A*(cam[mask]==key)[:,None]for key in np.unique(cam)]])
  z,v,m,err=reg(a,y[mask],e[mask],np.floor(w[mask]+.5))
  p=z[:2*N];c=v[:2*N,:2*N]
  rows.append([phase,mask.sum(),m.sum(),p@Q,np.sqrt(Q@c@Q),z[0],z[1],np.sqrt(c[0,0]),np.sqrt(c[1,1]),robust(err[m])])
 return pd.DataFrame(rows,columns='phi n m f ef c s ec es noise'.split())


def local_flux(r,t,y,e,span=.10):
 u=(t-r.E)/r.P
 w=(t-r.TL)/r.L
 estimates=[]
 for ph in [.25,.75]:
  v=residual(u-ph)/.09
  m=np.abs(v)<1
  X=np.polynomial.legendre.legvander(v[m],4)
  b,c,sel,z=reg(X,y[m],e[m])
  dist=(w[:,None]-w[m][sel][None,:])/span
  wt=np.maximum(0.,1.-dist*dist)**2
  N=np.sum(wt>.05,axis=1)
  pred=(wt@z[sel])/np.maximum(wt.sum(axis=1),1.e-10)
  estimates.append(np.array([N,pred]))
 ok=(np.minimum(estimates[0][0],estimates[1][0])>=2)
 out=[]
 for phase in [0.,.5]:
  v=residual(u-phase)/.05
  m=(np.abs(v)<1)&ok
  if m.sum()<15:return [np.nan]*6
  X=np.polynomial.legendre.legvander(v[m],4)
  b,c,z,r0=reg(X,y[m],e[m])
  q=np.column_stack([estimates[0][1][m],estimates[1][1][m],r0])
  q=q[z]-X[z]@np.linalg.pinv(X[z])@q[z]
  a,h,yy=q.T
  slope=.5*(a+h)@yy/(a@h)
  out+=[int(z.sum()),slope,np.corrcoef(a,h)[0,1]]
 return out
def local_terms(t,y,e,r,poly=4,N=2,aligned=True,core=.05,wide=.09):
 u=(t-r.E)/r.P
 w=(t-r.TL)/r.L
 b=[];errors=[]
 for phase in [0.,.5,.25,.75]:
  dx=residual(u-phase)/(core if phase in (0.,.5)else wide)
  mask=np.abs(dx)<1
  x=dx[mask]
  S=np.polynomial.legendre.legvander(x,poly)
  H=np.column_stack([harmonics(w[mask],N),np.ones(len(x))])
  A=(S[:,:,None]*H[:,None,:]).reshape(len(x),-1)
  z,v,m,err=reg(A,y[mask],e[mask],np.floor(w[mask]+.5))
  B=z.reshape(poly+1,2*N+1)
  b.append(B[0])
  errors.append((x,B,A,m))
 return np.stack(b),errors


def metric(B):
 # Input rows: two cores and two quadratures. First four entries are harmonic coefficients and last is the mean.
 q=B[2:,:-1].mean(axis=0)
 x=B[:2,:-1]
 h=np.linalg.norm(q)
 p,s=x@q/(h*h)
 n=np.linalg.norm(x,axis=1).sum()/h
 f=B[:2,-1]/B[2:,-1].mean()
 k=(1-p)*(1-f[1])-(1-s)*(1-f[0])
 return np.array([p,s,p+s,max(p,0.)+max(s,0.),n,k,h,*f])
labels='p s total positive norm cross amp f0 f5'.split()
def model(t,y,e,r,which,core=.05,wide=.09,N=2,poly=None,refphase=.25,interaction=False):
 if poly is None:poly=4 if which==4 else 2
 u=(t-r.E)/r.P
 w=(t-r.TL)/r.L
 X=harmonics(w,N)
 rows=[]
 for j,phase in enumerate([0.,.5,refphase,.5+refphase]):
  dx=residual(u-phase)/(core if j<2 else wide)
  mask=np.abs(dx)<1
  A=np.polynomial.legendre.legvander(dx[mask],poly)
  H=X[mask]
  if interaction:
   Z=(A[:,1:,None]*H[:,None,:]).reshape(len(A),-1)
   a=np.column_stack([H,A,Z])
  else:a=np.column_stack([H,A])
  b,c,m,err=reg(a,y[mask],e[mask])
  rows.append(dict(mask=mask,A=a,b=b,m=m,r=err,n=int(m.sum()),e=e[mask],y=y[mask],group=np.floor(w[mask]+.5).astype(int)))
 B=np.array([v['b'][:2*N+1]for v in rows])
 return B,rows
def repeat(g,y=None,ix=None):
 if y is None:y=g['y']
 if ix is None:ix=np.ones(len(y),bool)
 b,c,m,rr=reg(g['A'][ix],y[ix],g['e'][ix])
 return b[:5]
def jackknife(rows):
 u=np.unique(np.concatenate([g['group']for g in rows]))
 estimates=[]
 for j in u:
  h=np.stack([repeat(g,ix=(g['group']!=j))for g in rows])
  estimates.append(metric(h))
 L=np.array(estimates)
 return L.std(axis=0)*np.sqrt(len(u)-1),len(u),np.min(L[:,4]),np.max(L[:,4])
def disjoint(r,which):
 t,y,e=older(r)if which==3 else data(r.id)
 b,rows=model(t,y,e,r,which)
 x=metric(b)
 out=dict(id=r.id,camera=which,n=len(t),cycles=np.ptp(t)/r.L,**dict(zip(labels,x)))
 out.update(dict(zip(['n0','n5','n25','n75'],[z['n']for z in rows])))
 for tag,kw in [('narrow',dict(core=.025)),('wide',dict(core=.07)),('local',dict(wide=.0375,refphase=.14)),('back',dict(wide=.0375,refphase=.36)),('fund',dict(N=1)),('third',dict(N=3)),('interact',dict(interaction=True,poly=4 if which==4 else 1))]:
  B,cols=model(t,y,e,r,which,**kw)
  h=metric(B)
  for j in [2,4,5]:out[tag+'_'+labels[j]]=h[j]
 if r.id.endswith(('05637','09173','02049')):
  unc,ng,low,hi=jackknife(rows)
  out.update(dict(zip(['e'+j for j in labels],unc)),ng=ng,lo=low,hi=hi)
  grp=np.floor((t-r.TL)/r.L+.5).astype(int)
  for i,s in enumerate([grp%2==0,grp%2==1,t<np.median(t),t>=np.median(t)]):
   if min([np.sum(s&z['mask'])for z in rows])<15:continue
   B,cols=model(t[s],y[s],e[s],r,which)
   h=metric(B)
   out[f'split{i}']=h[4]
 return out
def nulltest(r,which=4,nt=499):
 t,y,e=older(r) if which==3 else data(r.id)
 b,rows=model(t,y,e,r,which)
 obs=metric(b)
 q=b[2:,:4].mean(axis=0)
 u=np.unique(np.concatenate([g['group']for g in rows]))
 for g in rows:g['ig']=np.searchsorted(u,g['group'])
 rng=np.random.default_rng(2026121805+which)
 out=[]
 for j in range(nt):
  s=rng.choice([-1.,1.],size=len(u))
  for inject in [0.,.40] if j==0 else [0.]:
   B=[]
   for ix,g in enumerate(rows):
    a=[.65*(1.-inject),.35*(1.-inject),1.,1.][ix]
    z=g['b'].copy();z[:4]=a*q
    y0=g['A']@z+g['r']*s[g['ig']]
    B.append(repeat(g,y0))
   out.append([j,inject,*metric(np.stack(B))])
 a=pd.DataFrame(out,columns=['j','injection']+labels)
 k=a[a.injection==0.]
 summary=dict(which=which,n0=nt,observed=obs[4],extreme=int(np.sum(k.norm<=obs[4])),q=np.percentile(k.norm,[1,50,99]),base=a.norm.iloc[0],inj=a.norm.iloc[1],delta=a.norm.iloc[0]-a.norm.iloc[1])
 return a,summary
def report():
 entries=[]
 for r in xlist().itertuples():
  for which in [4,3]if pd.notna(r.old)else [4]:
   entries.append(disjoint(r,which))
 return pd.DataFrame(entries)


def centre(x,y,a):
 v=a.copy()
 g=(x*x+y*y<2.6**2)
 def fun(p):
  x0,y0,u,v0,k,amp,b=p
  dx=(x[g]-x0)/u;dy=(y[g]-y0)/v0
  return amp*np.exp(-.5*(dx**2+dy**2+2*k*dx*dy))+b-a[g]
 f=least_squares(fun,[0,0,.8,.8,0,max(.01,a[g].max()),0.],bounds=([-1.9,-1.9,.45,.45,-.75,0,-10],[1.9,1.9,1.5,1.5,.75,25,10]))
 return f.x


def basis(t,step=3.0):
 d=t-t.min();n=max(2,int(np.ptp(t)/step)+1)
 nodes=np.linspace(0,np.ptp(t),n+1)
 knots=np.r_[np.zeros(3),nodes,np.full(3,np.ptp(t))]
 return BSpline.design_matrix(d,knots,3).toarray()


def img(s,r):
 x=df(ap/'ap_gaia.csv')
 src=next(x[x.name==r.id].itertuples())
 with zipfile.ZipFile(ap/f'hv{s}.zip') as z,fits.open(io.BytesIO(z.read(z.namelist()[0])))as h:
  w=h[1].data
  a,b=WCS(h[2].header).all_world2pix([[src.ra,src.dec]],0)[0]
  yy,xx=np.indices((11,11)).reshape(2,-1)
  xx=xx-a;yy=yy-b
  rad=np.hypot(xx,yy)
  t=w['TIME'].astype(float);corr=w['TIMECORR'].astype(float)
  f=w['FLUX'].astype(float).reshape(len(t),-1)
  m=(w['QUALITY']==0)&np.isfinite(t+corr)&np.isfinite(f).all(axis=1)
  t,f,corr=t[m],f[m],corr[m]
  z=np.linspace((t-corr).min()-.1,(t-corr).max()+.1,45)
  h,b=erfa.epv00(2457000.,z)
  a,d=np.deg2rad(src.ra),np.deg2rad(src.dec)
  dt=(h['p']@np.array([np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)]))*499.00478384
  t=t-corr+2457000+(np.interp(t-corr,z,dt)-69.184)/86400
 ref=rad>3.4
 h=f-np.median(f,axis=0)
 sky=np.median(h[:,ref],axis=1)
 h-=sky[:,None]
 m=(np.abs(sky)<max(5.*robust(sky),120))&(np.median(abs(h[:,ref]),axis=1)<4.*np.median(abs(h[:,ref])))
 t,h,sky=t[m],h[m],sky[m]
 window=basis(t,4.0)
 a=h[:,ref];a=a/np.maximum(np.median(np.abs(a),axis=0),.5)
 vp,v=eigh(a.T@a,subset_by_index=(a.shape[1]-5,a.shape[1]-1))
 base=np.column_stack([window,sky,a@v])
 phase=residual((t-r.E)/r.P)
 u=harmonics(phase,10)
 A=np.column_stack([u,base])
 op=np.linalg.pinv(A)
 coeff=op@h
 res=h-A@coeff
 out=[]
 for p in (0.,.5):
  x=np.array([p-.12,p+.12,p])
  D=np.array([.5,.5,-1.])@harmonics(x,10)
  image=D@coeff[:20]
  c=centre(xx,yy,image)
  o=D@op[:20]
  m=rad<1.6
  val=image[m].sum()
  g=np.floor((t-r.E)/r.P-p+.5)
  a=res[:,m].sum(axis=1)
  err=np.linalg.norm([o[g==k]@a[g==k]for k in np.unique(g)])
  out.append([s,p,len(t),min(t),max(t),val,err,*c[:2]])
 return out
def dr4(r):
 sid=next(df(ap/'ap_gaia.csv').query("name==@r.id").itertuples()).source_id
 with zipfile.ZipFile(ap/'ap3_phot.zip')as z:
  x=df(io.BytesIO(z.read(next(k for k in z.namelist()if sid in k))))
 out=[]
 for j in ['g','bp','rp']:
  q=x.dropna(subset=[j+'_obs_time',j+'_flux'])
  a,b=erfa.tcbtdb(2455197.5,q[j+'_obs_time'].to_numpy())
  t=a+b
  a=next(df(ap/'ap_gaia.csv').query("name==@r.id").itertuples())
  t=t+sun(t,a.ra,a.dec)-np.where(t<2457204.5,67.184,np.where(t<2457754.5,68.184,69.184))/86400.
  y=q[j+'_flux'].to_numpy()
  ph=np.abs(residual((t-r.E)/r.P))
  masks=[ph<.05,ph>.45,np.abs(ph-.25)<.09]
  mu=np.array([np.median(y[mask])for mask in masks])
  out.append([r.id,j,len(t),*[m.sum()for m in masks],*mu[:2]/mu[-1]])
 return out


def render(r,d,coeff,shap,A,control):
 ink='#142d43';slate='#94a6b0';sub='#415b6e';teal='#087d75';gold='#be5627';lilac='#6b558d';mist='#dce6e9'
 plt.rcParams.update({'font.size':10.4,'axes.spines.top':False,'axes.spines.right':False,'text.color':ink,'axes.edgecolor':slate,'axes.labelcolor':sub,'xtick.color':sub,'ytick.color':sub,'axes.titleweight':'bold','axes.titlecolor':ink,'axes.titlesize':13,'figure.facecolor':'white','savefig.facecolor':'white','font.family':'DejaVu Sans'})
 def page(title,line):
  fig=plt.figure(figsize=(13.2,9.3))
  fig.text(.073,.945,title,size=21,weight='bold',va='center')
  fig.text(.073,.9,line,size=11.4,color=sub)
  return fig
 def title(ax,label):
  ax.set_title(label,loc='left',pad=11)
  ax.set_axisbelow(True)
  ax.grid(axis='y',color=mist,lw=.8)
 def finish(fig,path,line):
  fig.text(.073,.024,line,fontsize=9.6,color=sub)
  fig.savefig(dest/path,dpi=150,bbox_inches='tight',pad_inches=.19)
  plt.close(fig)
 fig=page('HV 2153   |   Both eclipses weaken the long cycle','The 150-day wave weakens more than two fixed emitters can explain if each can be hidden at just one eclipse and aspect is constant.')
 grid=fig.add_gridspec(2,2,left=.078,right=.962,bottom=.116,top=.824,hspace=.48,wspace=.31)
 for i,c in enumerate([4,3]):
  ax=fig.add_subplot(grid[0,i])
  title(ax,('A    OGLE-IV   |   2,345 visits','B    OGLE-III   |   655 visits')[i])
  t,y,e=data(r.id) if c==4 else older(r)
  b,rows=model(t,y,e,r,c)
  phase=np.linspace(-.5,.5,301)
  w=(t-r.TL)/r.L
  for ix,(p,col,tag) in enumerate([(0,teal,'Primary'),(.5,gold,'Secondary'),(.25,ink,'Quadratures')]):
   pool=[ix] if ix<2 else [2,3]
   vec=b[pool,:4].mean(axis=0)
   ax.plot(phase,100*harmonics(phase)@vec,color=col,label=tag,lw=2.2,zorder=3)
   dphi=[];flux=[]
   for j in pool:
    g=rows[j]
    m=g['m'];sel=g['mask']
    dphi.extend(residual(w[sel][m]))
    flux.extend((g['y']-g['A'][:,4:]@g['b'][4:])[m])
   x=np.array(dphi);v=np.array(flux)
   group=np.floor((x+.5)*10.)
   vv=np.stack([[x[group==k].mean(),100.*v[group==k].mean(),100.*v[group==k].std()/np.sqrt((group==k).sum())]for k in np.unique(group)if (group==k).sum()>1])
   ax.errorbar(*vv.T,fmt='o',ms=4,capsize=1.6,lw=1,color=col,alpha=.72)
  ax.set(xlim=(-.515,.515),ylim=(-5.8,6.1),xlabel='Long-cycle phase',ylabel='Flux departure (% of reference)')
  if i==0:ax.legend(frameon=False,ncols=3,loc='upper center',fontsize=9,handlelength=1.5,columnspacing=1.1)
 ax=fig.add_subplot(grid[1,0])
 title(ax,'C    Same orbit, different responses')
 a=pd.concat([shap[shap.phase>=.90].assign(phase=lambda x:x.phase-1),shap[shap.phase<.91]])
 ax.plot(a.phase,a.reference/shap[abs(shap.phase-.25)<.08].reference.mean(),color=ink,label='Mean light',lw=2.4)
 ax.errorbar(a.phase,a.signed,yerr=a.error,fmt='o-',color=teal,ms=3.7,lw=1.2,capsize=1.5,label='Signed response')
 ax.axvspan(-.05,.05,color=teal,alpha=.08)
 ax.axvspan(.45,.55,color=gold,alpha=.08)
 ax.legend(frameon=False,loc='lower right',fontsize=9)
 ax.set(xlim=(-.105,.915),xlabel='Orbital phase',ylabel='Relative to quadrature')
 ax=fig.add_subplot(grid[1,1])
 title(ax,'D    Amplitude sum relative to quadrature')
 ax.axvspan(1.,1.24,color=mist,zorder=-1)
 ax.axvline(1.,color=ink,lw=1.3,ls='--')
 for i,c in enumerate([4,3]):
  v=d[(d.camera==c)&(d.id==r.id)].iloc[0]
  ax.errorbar(v.norm,1-i,xerr=v.enorm,fmt='o',color=[teal,lilac][i],capsize=4,lw=2.4,ms=8)
  ax.text(v.norm,1-i+.20,'%.3f +/- %.3f'%(v.norm,v.enorm),ha='center',color=[teal,lilac][i],weight='bold')
 ax.text(1.12,.49,'Allowed by\nthe bound',color=ink,ha='center',weight='bold')
 ax.set(xlim=(.47,1.235),ylim=(-.53,1.57),yticks=[0,1],yticklabels=['OGLE-III','OGLE-IV'],xlabel='Sum of core norms / quadrature norm')
 finish(fig,'eclipses.png','A and B show the first two long-cycle harmonics and binned data after orbital subtraction. D uses the same four coefficients and long-cycle deletion errors.')
 fig=page('Where the constraint applies','The primary test is at HV 2153. Other rows show the same measurement in the comparison set, including weak or inconsistent cases.')
 grid=fig.add_gridspec(2,2,left=.115,right=.962,bottom=.116,top=.824,hspace=.52,wspace=.38,width_ratios=[1.05,1])
 ax=fig.add_subplot(grid[:,0]);title(ax,'A    All 26 systems, selected by coverage and depth')
 order=d[d.camera==4].sort_values('norm').id.tolist()
 ax.axvline(1.,ls='--',color=sub,lw=1.3)
 ax.axvspan(0,1,color='#f2f7f8',zorder=-2)
 for i,c in enumerate([4,3]):
  h=d[d.camera==c]
  y=np.array([order.index(k)for k in h.id])
  ax.scatter(h.norm,y,marker=['o','s'][i],s=35,facecolors=teal if c==4 else 'none',edgecolors=[teal,lilac][i],lw=1.45,label=['OGLE-IV','OGLE-III'][i])
 ax.set(yticks=np.arange(26),yticklabels=[('HV 2153'if k==r.id else k[5:8]+' '+k[-5:])for k in order],xlabel='Sum of core norms / quadrature norm',xlim=(.35,max(2.35,d.norm.max()+.13)),ylim=(26.1,-.8))
 ax.get_yticklabels()[order.index(r.id)].set_weight('bold')
 ax.legend(frameon=False,ncols=2,loc='upper right',fontsize=9)
 ax=fig.add_subplot(grid[0,1]);title(ax,'B    Two distinct regions of the orbit')
 h=d[d.camera==4];sel=h.id==r.id
 ax.fill_between([0,1],[1,0],[0,0],color=mist,zorder=-2)
 ax.plot([0,1],[1,0],color=sub,lw=1.3,ls='--')
 ax.scatter(h.p,h.s,color=teal,s=40,alpha=.8)
 ax.scatter(h[sel].p,h[sel].s,color=gold,s=78)
 ax.annotate('HV 2153',(h[sel].p.iloc[0],h[sel].s.iloc[0]),xytext=(14,-9),textcoords='offset points',weight='bold',color=gold)
 ax.set(xlabel='Primary signed response',ylabel='Secondary signed response',xlim=(0,1.52),ylim=(0,1.47))
 ax=fig.add_subplot(grid[1,1]);title(ax,'C    Empirical boundary test at HV 2153')
 z=A[A.injection==0]
 ax.hist(z.norm,bins=29,color=teal,alpha=.85)
 ax.axvline(control['observed'],lw=2.3,color=gold)
 ax.axvline(1.,color=ink,lw=1.4,ls='--')
 ax.text(control['observed']+.009,ax.get_ylim()[1]*.83,'Observed\n%.3f'%control['observed'],color=gold,weight='bold')
 ax.text(.145,.5,'%d / %d trials\nas low or lower'%(control['extreme'],control['n0']),transform=ax.transAxes,color=ink)
 ax.set(xlabel='Sum of core norms / quadrature norm',ylabel='Number of trials',xlim=(.68,max(1.15,z.norm.max()+.02)))
 finish(fig,'comparison.png','A gives 21 matches in the older release. B shows signed projections in OGLE-IV. C preserves sampling with empirical long-cycle block residuals at the boundary.')


def process():
 full=df(ap/'curated.csv')
 assert len(full)==55
 full['ranking']=np.sqrt(full['ne']*full.d1*full.d2)*10**(-.17*(full.I-16.))
 selected=pd.concat([full[(full.u==0)&(full.gp==g)].nlargest(n,'ranking') for g,n in [('LMC',16),('SMC',10)]])
 assert list(selected.id)==list(xlist().id)
 output('selection',selected)
 d=report()
 output('ratios',d)
 early=d[d.camera==3]
 late=d[d.camera==4]
 w=late.merge(early,on='id',suffixes=['_iv','_iii'],validate='one_to_one')
 assert len(w)==21
 from scipy.stats import spearmanr
 same={}
 for k in ['cross','total','norm']:
  a=w[k+'_iv'].to_numpy();b=w[k+'_iii'].to_numpy()
  same[k]=dict(spearman=spearmanr(a,b).statistic,negative4=int((a<0).sum()),negative3=int((b<0).sum()),agree=int((a*b>0).sum()))
 out=[]
 for c in [3,4]:
  v=d[d.camera==c]
  for h in v.itertuples():
   out.append([h.id,c,h.p-h.f0,h.s-h.f5,h.total-h.f0-h.f5,h.p-h.s,h.cross])
 u=pd.DataFrame(out,columns='id camera primary_minus_fraction secondary_minus_fraction sum_minus_fraction primary_minus_secondary cross'.split())
 output('paired',u)
 for c in [3,4]:
  m=u[u.camera==c]
  same[str(c)]={key:dict(n=len(m),avg=m[key].mean(),sem=m[key].sem(),negative=int((m[key]<0).sum())) for key in u.columns[2:]}
 save('replication.json',same)
 r=next(i for i in xlist().itertuples() if i.id=='OGLE-SMC-ECL-05637')
 A,control=nulltest(r,4,999)
 output('boundary',A)
 save('control.json',control)
 assert control['extreme']<10 and abs(control['delta']-.40)<.13
 rows=[];nears=[];bands=[];gg=[];disks=[];sens=[]
 for obj in xlist().itertuples():
  try:
   t,y,e=data(obj.id,'V')
   b,c,n=regions(t,y,e,obj,poly=2)
   a=stat(b)
   sens.append([obj.id,len(t),*n,*a])
  except ValueError:pass
  if not obj.id.endswith(('09173','05637','02049')):continue
  t,y,e=data(obj.id)
  for span in [.08,.12]:nears.append([obj.id,span,*local_flux(obj,t,y,e,span)])
  for which in [4,3]:
   a=older(obj) if which==3 else (t,y,e)
   b,regs=model(*a,obj,which)
   for phi,v in zip([0.,.5,.25,.75],b):rows.append([obj.id,which,phi,*v])
   if obj.id==r.id:
    # Let the eclipse profile change across the modulation. Separate odd and even parts using a local Legendre tensor fit.
    B,aux=local_terms(*a,obj,poly=4 if which==4 else 1)
    for phi,v in zip([0.,.5,.25,.75],B):disks.append([obj.id,which,phi,*v])
  gg.extend(dr4(obj))
  for band in ['g','V']:
   q=asfit(obj,band,2,4 if band=='g'else 2)
   q['id']=obj.id;q['band']=band;bands.append(q)
 coeff=pd.DataFrame(rows,columns='id camera phi c1 s1 c2 s2 mean_flux'.split())
 output('vectors',coeff)
 output('tensor',pd.DataFrame(disks,columns=coeff.columns))
 output('v_sensitivity',pd.DataFrame(sens,columns=['id','n','n0','n5','n25','n75']+fields))
 output('nearby',pd.DataFrame(nears,columns='id span n0 p0 corr0 n5 p5 corr5'.split()))
 output('gaia',pd.DataFrame(gg,columns='id band n n1 n2 nq primary secondary'.split()))
 output('asas',pd.concat(bands))
 coords=pd.DataFrame(sum([img(k,r)for k in (1,2)],[]),columns='sector phi n start end depth err dx dy'.split())
 output('tess',coords)
 shap=pd.DataFrame(ring(r,core=.022,k=48),columns='phase used reference signed error norm'.split())
 output('profile',shap)
 render(r,d,coeff,shap,A,control)
 print('HV 2153 | 26 OGLE IV, 21 OGLE III | ratio IV %.4f, III %.4f | %d/%d null | injection %.4f' % (late[late.id==r.id].norm.iloc[0],early[early.id==r.id].norm.iloc[0],control['extreme'],control['n0'],control['delta']))
if __name__=='__main__':process()
