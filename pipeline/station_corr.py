import os
# Nudge model snow depth toward measured station snow depth (GHCN-Daily, mostly US/Canada)
import json, math
import numpy as np, rasterio
from PIL import Image
O=os.environ['OUT']+'/'
obs=json.load(open(os.environ['WORK']+'/ghcn/obs.json'))
g0=np.array(Image.open(O+'g_dp0.png')).astype(np.float32)*2   # cm, lon -180..180
with rasterio.open(os.environ['WORK']+'/grib/hrrr_ll.tif') as s: H=s.read(1); ht=s.transform
def gfs(lat,lon):
    x=((lon+180)/0.25)%1440; y=min(720,max(0,(90-lat)/0.25)); x0=int(x); y0=int(y); fx=x-x0; fy=y-y0; x1=(x0+1)%1440; y1=min(720,y0+1)
    return float((g0[y0,x0]*(1-fx)+g0[y0,x1]*fx)*(1-fy)+(g0[y1,x0]*(1-fx)+g0[y1,x1]*fx)*fy)
def hr(lat,lon):
    c=(lon-ht.c)/ht.a-.5; r=(lat-ht.f)/ht.e-.5
    if not (0<=r<H.shape[0]-1 and 0<=c<H.shape[1]-1): return None
    v=H[int(round(r)),int(round(c))]; return None if v<0 else float(v*100)
HW=np.load(os.environ['WORK']+'/grib/hrrr_w.npy')
def model(lat,lon):
    g=gfs(lat,lon); h=hr(lat,lon)
    if h is None: return g
    c=(lon-ht.c)/ht.a-.5; r=(lat-ht.f)/ht.e-.5; w=float(HW[int(round(r)),int(round(c))])
    return g+w*(h-g)
pts=[]
for sid,la,lo,el,name,date,v in obs:
    pts.append((la,lo,v-model(la,lo),name,v,el))
P=np.array([[p[0],p[1],p[2],p[5]] for p in pts])
SIG=20.0  # km influence
def corr_at(lat,lon,elev=None):
    d=np.hypot((P[:,0]-lat)*111,(P[:,1]-lon)*111*math.cos(math.radians(lat)))
    m=d<3*SIG
    if not m.any(): return 0.0
    w=np.exp(-(d[m]/SIG)**2)
    if elev is not None: w=w*np.exp(-((P[m,3]-elev)/500.0)**2)   # trust stations at a similar height most
    return float((w*P[m,2]).sum()/(w.sum()+0.1))
# resorts
def comfort(wc): return max(0.15,min(1.0,(wc+30)/20))
def score(dp,fr,wc,st):
    c=comfort(wc); st=max(st,0); fresh=fr+0.5*st*c; storm=1-min(0.5,st/50)*(1-c)
    base=min(1.0,max(dp,0)/20)          # no snow on the ground = 0; full credit from 20 cm
    return round(100*(0.5*math.sqrt(min(1,max(dp,0)/150))+0.5*math.sqrt(min(1,max(fresh,0)/50)))*c*storm*base)
Rs=json.load(open(O+'resorts.json')); n=0
for r in Rs:
    c=corr_at(r['la'],r['lo'],((r['tp'] or 0)+(r['bs'] or 0))/2) if -170<r['lo']<-50 and 20<r['la']<72 else 0.0
    r['ob']=1 if abs(c)>=1 else 0; n+=r['ob']
    r['dpm']=r['dp']          # keep pure model values
    r['dp']=[max(0,round(v+c)) for v in r['dpm']]
    r['gs']=[score(r['dp'][k],r['fr'][k],r['wc'][k],r['sd'][k]) for k in range(len(r['dp']))]
    r['s0']=r['dp'][0]; r['gi']=r['gs'][0]
# correction grid over North America, 0.05 deg
B=dict(lon0=-170.0,lat0=72.0,d=0.05,w=2400,h=1040)
lats=B['lat0']-(np.arange(B['h'])+.5)*B['d']; lons=B['lon0']+(np.arange(B['w'])+.5)*B['d']
C=np.zeros((B['h'],B['w']),np.float32)
from scipy.spatial import cKDTree
RP=[(r['la'],r['lo'],r['dp'][0]-r['dpm'][0],0) for r in Rs if r['ob']]
P=np.vstack([P]+[np.array(RP).reshape(-1,4)]*4) if RP else P   # resort points count 4x   # resort-level corrections shape the map near resorts
xyz=lambda la,lo:np.stack([np.cos(np.radians(la))*np.cos(np.radians(lo)),np.cos(np.radians(la))*np.sin(np.radians(lo)),np.sin(np.radians(la))],-1)*6371
tree=cKDTree(xyz(P[:,0],P[:,1]))
LA,LO=np.meshgrid(lats,lons,indexing='ij'); Q=xyz(LA.ravel(),LO.ravel())
num=np.zeros(len(Q));den=np.zeros(len(Q))+0.1
for i,js in enumerate(tree.query_ball_point(Q,3*SIG)):
    if not js: continue
    d=np.linalg.norm(Q[i]-tree.data[js],axis=1); w=np.exp(-(d/SIG)**2)
    num[i]=(w*P[js,2]).sum(); den[i]+=w.sum()
C=(num/den).reshape(LA.shape)
q=np.clip(np.round(C/2)+128,0,255).astype(np.uint8)
Image.fromarray(q,'L').save(O+'snow_corr.png',optimize=True)
open(O+'resorts.json','w').write('[\n'+',\n'.join(json.dumps(x,ensure_ascii=False,separators=(',',':')) for x in Rs)+'\n]\n')
m=json.load(open(O+'meta.json')); m['corr']=B; m['stations']=len(pts); m['obs_date']=max(o[5] for o in obs)
json.dump(m,open(O+'meta.json','w'))
print('resorts corrected',n)
for nm in ['Whistler Blackcomb','Mt Baker','Vail','Mont Tremblant']:
    r=[x for x in Rs if x['n']==nm]
    if r: r=r[0]; print(nm,r['dpm'][0],'->',r['dp'][0])
