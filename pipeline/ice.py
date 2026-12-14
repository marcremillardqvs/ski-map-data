import os
# rain + ice risk per day slot (GFS): grids g_ic{k}.png (ice risk %), g_rn{k}.png (rain mm x10), per-resort ic/rn and index factor
import sys, os, json, math, shutil, urllib.request, datetime as dt
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pygrib
from PIL import Image
import sys
run=sys.argv[1]; d,h=run.split('/'); R0=dt.datetime.strptime(d+h,'%Y%m%d%H')
W=os.environ['WORK']+'/grib/r'+d+h; O=os.environ['OUT']+'/'
def base(t): return f'https://noaa-gfs-bdp-pds.s3.amazonaws.com/gfs.{t:%Y%m%d}/{t:%H}/atmos/gfs.t{t:%H}z.pgrb2.0p25.'
idxc={}
def field(t,f,pat,nth=0):
    fn=f'{W}/{t:%d%H}_{f}_{pat.replace(" ","_").replace(":","")}_{nth}.grb2'
    if not os.path.exists(fn):
        u=base(t)+f
        if u not in idxc: idxc[u]=urllib.request.urlopen(u+'.idx',timeout=60).read().decode().splitlines()
        idx=idxc[u]; rows=[i for i,l in enumerate(idx) if pat in l]; i=rows[nth]
        s=int(idx[i].split(':')[1]); e=int(idx[i+1].split(':')[1])-1
        open(fn,'wb').write(urllib.request.urlopen(urllib.request.Request(u,headers={'Range':f'bytes={s}-{e}'}),timeout=120).read())
    g=pygrib.open(fn).read(1)[0]
    return np.nan_to_num(np.ma.filled(g.values,0.0)).astype(np.float32)
# buckets keyed by end hour e relative to R0
src={}
for fh in range(6,169,6): src[fh]=(R0,'f%03d'%fh)
for i in range(12): src[-6*i]=(R0-dt.timedelta(hours=6*(i+1)),'f006')
jobs=[]
for e,(t,f) in src.items():
    jobs+=[(t,f,':APCP:surface:',0),(t,f,':CSNOW:surface:',1),(t,f,':CRAIN:surface:',1),(t,f,':CFRZR:surface:',1),(t,f,':TMP:2 m above ground:',0)]
jobs.append((R0,'f000',':HGT:surface:',0))
with ThreadPoolExecutor(12) as ex: res=list(ex.map(lambda j:field(*j),jobs))
F={(j[0],j[1],j[2]):r for j,r in zip(jobs,res)}
E=sorted(src)
B={}
for e in E:
    t,f=src[e]; P=F[(t,f,':APCP:surface:')]
    B[e]=dict(P=P,sn=np.clip(F[(t,f,':CSNOW:surface:')],0,1),ra=np.clip(F[(t,f,':CRAIN:surface:')],0,1),fz=np.clip(F[(t,f,':CFRZR:surface:')],0,1),T=F[(t,f,':TMP:2 m above ground:')]-273.15)
hgt=F[(R0,'f000',':HGT:surface:')]
def assess(series,h):
    """series: list of (e, P, snowfrac, rainfrac, frzfrac, T) arrays; returns ice (0-1), rain during the day (mm)"""
    shp=np.shape(series[0][1]); wet=np.zeros(shp,bool); refz=np.zeros(shp,bool); since=np.zeros(shp); liq=np.zeros(shp); frz=np.zeros(shp); thaw=np.zeros(shp,bool); day=np.zeros(shp)
    for e,P,sn,ra,fz,T in series:
        if h-72<e<=h:
            l=P*np.clip(ra+fz,0,1); w=(l>=1)|(T>1.5)
            wet|=w; refz=np.where(w,False,refz|(wet&(T<-2))); since=np.where(w,0,since+P*sn)
            liq+=l; frz+=P*fz; thaw|=T>1.5
        if h-6<e<=h+6: day+=P*np.clip(ra+fz,0,1)
    wetness=np.clip(liq/5+0.6*thaw,0,1)
    ice=np.maximum(refz*wetness,np.clip(frz/2,0,1))*(1-np.clip(since/10,0,1))
    return ice,day
lon=(np.arange(1440)*0.25)%360; lon=np.where(lon>180,lon-360,lon); noon=(12-lon/15)%24
D0=(R0+dt.timedelta(hours=12)).replace(hour=0); slots=[None]+[D0+dt.timedelta(days=k) for k in range(7)]
def fh_cols(day):
    if day is None: return np.zeros(1440,int)
    t=np.array([(day-R0).total_seconds()/3600]*1440)+noon
    return np.clip(np.round(t/6).astype(int)*6,0,168)
gser=[(e,B[e]['P'],B[e]['sn'],B[e]['ra'],B[e]['fz'],B[e]['T']) for e in E]
for k,day in enumerate(slots):
    fc=fh_cols(day); ic=np.zeros((721,1440)); rn=np.zeros((721,1440))
    for fh in np.unique(fc):
        a,b=assess(gser,fh); cols=fc==fh; ic[:,cols]=a[:,cols]; rn[:,cols]=b[:,cols]
    for name,arr in [('ic',ic*100),('rn',rn*10)]:
        q=np.clip(np.round(arr),0,254).astype(np.uint8)
        Image.fromarray(np.roll(q,720,axis=1),'L').save(f'{O}g_{name}{k}.png',optimize=True)
# resorts
def bil(g,lat,lo):
    y=(90-lat)/0.25; x=(lo%360)/0.25; y0=int(y); x0=int(x); fy=y-y0; fx=x-x0; y1=min(y0+1,720); x1=(x0+1)%1440
    return float(g[y0,x0]*(1-fx)*(1-fy)+g[y0,x1]*fx*(1-fy)+g[y1,x0]*(1-fx)*fy+g[y1,x1]*fx*fy)
bk=os.environ['WORK']+'/resorts_pre_ice.json'
if not os.path.exists(bk): shutil.copy(O+'resorts.json',bk)
Rs=json.load(open(O+'resorts.json')); pre={r['id']:r['gs'] for r in json.load(open(bk))}
def factor(ice,rain): return (1-0.6*ice)*(1-min(0.6,rain/8))
for r in Rs:
    la,lo=r['la'],r['lo']; mid=((r['tp'] or 0)+(r['bs'] or 0))/2; dz=mid-bil(hgt,la,lo)
    ser=[]
    for e in E:
        b=B[e]; T=bil(b['T'],la,lo)-0.0065*dz; P=bil(b['P'],la,lo)
        ra=bil(b['ra'],la,lo); fz=bil(b['fz'],la,lo); sn=bil(b['sn'],la,lo)
        if T<0.5: sn,ra,fz=1.0,0.0,fz*0.5   # cold enough at mid-mountain: falls as snow (freezing rain still possible aloft)
        ser.append((e,np.array(P),np.array(sn),np.array(ra),np.array(fz),np.array(T)))
    ic=[];rn=[];gs=[]
    lonc=(12-lo/15)%24
    for k,day in enumerate(slots):
        h=0 if day is None else int(np.clip(round(((day-R0).total_seconds()/3600+lonc)/6)*6,0,168))
        a,b=assess(ser,h); a=float(a); b=float(b)
        ic.append(round(a*100)); rn.append(round(b,1)); gs.append(round(pre[r['id']][k]*factor(a,b)))
    r.update(ic=ic,rn=rn,gs=gs,gi=gs[0])
open(O+'resorts.json','w').write('[\n'+',\n'.join(json.dumps(x,ensure_ascii=False,separators=(',',':')) for x in Rs)+'\n]\n')
print('icy days',sum(1 for r in Rs for v in r['ic'] if v>=40),'rain days',sum(1 for r in Rs for v in r['rn'] if v>=2))
for r in Rs:
    if r['n'].startswith('Mont Tremblant Resort') or r['n'].startswith('Whistler') or r['n'].startswith('Stowe'): print(r['n'],r['ic'],r['rn'],r['gs'])
