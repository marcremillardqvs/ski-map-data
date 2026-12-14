import os
import sys, os, json, math, urllib.request, datetime as dt
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pygrib, rasterio
from PIL import Image
run=sys.argv[1]; d,h=run.split('/')
R0=dt.datetime.strptime(d+h,'%Y%m%d%H')
W=os.environ['WORK']+'/grib/r'+d+h; os.makedirs(W,exist_ok=True)
O=os.environ['OUT']+'/'
def base(t): return f'https://noaa-gfs-bdp-pds.s3.amazonaws.com/gfs.{t:%Y%m%d}/{t:%H}/atmos/gfs.t{t:%H}z.pgrb2.0p25.'
idxc={}
def field(t,f,pat,nth=0):
    fn=f'{W}/{t:%d%H}_{f}_{pat.replace(" ","_").replace(":","")}_{nth}.grb2'
    if not os.path.exists(fn):
        u=base(t)+f
        if u not in idxc: idxc[u]=urllib.request.urlopen(u+'.idx',timeout=60).read().decode().splitlines()
        idx=idxc[u]; rows=[i for i,l in enumerate(idx) if pat in l]; i=rows[nth]
        s=int(idx[i].split(':')[1]); e=int(idx[i+1].split(':')[1])-1
        data=urllib.request.urlopen(urllib.request.Request(u,headers={'Range':f'bytes={s}-{e}'}),timeout=120).read()
        open(fn,'wb').write(data)
    g=pygrib.open(fn).read(1)[0]
    return np.nan_to_num(np.ma.filled(g.values,0.0)).astype(np.float32)
jobs=[]
for fh in range(0,169,6):
    f='f%03d'%fh
    jobs+= [(R0,f,':TMP:2 m above ground:',0),(R0,f,':UGRD:10 m above ground:',0),(R0,f,':VGRD:10 m above ground:',0)]
    if fh%24==0: jobs.append((R0,f,':SNOD:surface:',0))
    if fh>0: jobs+=[(R0,f,':APCP:surface:',0),(R0,f,':CSNOW:surface:',1)]
for i in range(12):  # past 72 h from earlier runs' first 6 h
    t=R0-dt.timedelta(hours=6*(i+1)); jobs+=[(t,'f006',':APCP:surface:',0),(t,'f006',':CSNOW:surface:',1)]
jobs.append((R0,'f000',':HGT:surface:',0))
with ThreadPoolExecutor(12) as ex: res=list(ex.map(lambda j:field(*j),jobs))
F={(j[0],j[1],j[2]):r for j,r in zip(jobs,res)}
P=lambda t,f,p:F[(t,f,p)]
# snowfall buckets keyed by end hour relative to run
snowb={}
for fh in range(6,169,6): f='f%03d'%fh; snowb[fh]=P(R0,f,':APCP:surface:')*np.clip(P(R0,f,':CSNOW:surface:'),0,1)
for i in range(12):
    t=R0-dt.timedelta(hours=6*(i+1)); snowb[-6*i]=P(t,'f006',':APCP:surface:')*np.clip(P(t,'f006',':CSNOW:surface:'),0,1)
lon=(np.arange(1440)*0.25)%360; lon=np.where(lon>180,lon-360,lon)
noon=(12-lon/15)%24  # UTC hour of local noon per column
def wchill(T,V):
    Vk=V*3.6; w=13.12+0.6215*T-11.37*Vk**0.16+0.3965*T*Vk**0.16
    return np.where((T<=10)&(Vk>4.8),w,T)
hgt=P(R0,'f000',':HGT:surface:')
out={'dp':[],'fr':[],'wc':[],'tt':[],'vv':[],'st':[]}
D0=(R0+dt.timedelta(hours=12)).replace(hour=0)   # first full calendar day (UTC date) after the run
slots=[None]+[D0+dt.timedelta(days=k) for k in range(7)]   # slot 0 = now
Z=lambda: np.zeros((721,1440),np.float32)
def fh_cols(day):
    if day is None: return np.zeros(1440,int)
    t=np.array([(day-R0).total_seconds()/3600]*1440)+noon   # hours from run to local noon, per column
    return np.clip(np.round(t/6).astype(int)*6,0,168)
for day in slots:
    fc=fh_cols(day); dp=Z(); fr=Z(); st=Z(); T=Z(); V=Z()
    for fh in np.unique(fc):
        cols=fc==fh; f='f%03d'%fh
        sn=P(R0,'f%03d'%(fh//24*24),':SNOD:surface:') if fh%24 else P(R0,f,':SNOD:surface:')
        if fh%24:  # interpolate depth between the daily snapshots
            a0=fh//24*24; a1=min(168,a0+24); w=(fh-a0)/24
            sn=(1-w)*P(R0,'f%03d'%a0,':SNOD:surface:')+w*P(R0,'f%03d'%a1,':SNOD:surface:')
        dp[:,cols]=(sn*100)[:,cols]
        m=-6 if day is not None else 0   # powder = snow that fell before the morning
        frc=sum((snowb[e]*(1.0 if e>fh+m-24 else 0.7 if e>fh+m-48 else 0.4) for e in snowb if fh+m-72<e<=fh+m),Z())
        stc=sum((snowb[e] for e in snowb if fh+m<e<=fh+6),Z()) if day is not None else Z()
        fr[:,cols]=frc[:,cols]; st[:,cols]=stc[:,cols]
        T[:,cols]=(P(R0,f,':TMP:2 m above ground:')-273.15)[:,cols]
        V[:,cols]=np.hypot(P(R0,f,':UGRD:10 m above ground:'),P(R0,f,':VGRD:10 m above ground:'))[:,cols]
    for k2,v in [('dp',dp),('fr',fr),('st',st),('tt',T),('vv',V)]: out[k2].append(v)
    out['wc'].append(wchill(T,V))
for k in range(8):
    for name,arr,step,off in [('dp',out['dp'][k],2,0),('fr',out['fr'][k],1,0),('wc',out['wc'][k],1,60),('st',out['st'][k],1,0)]:
        q=np.clip(np.round(arr/step+off),0,254).astype(np.uint8)
        Image.fromarray(np.roll(q,720,axis=1),'L').save(f'{O}g_{name}{k}.png',optimize=True)
# resorts
with rasterio.open(os.environ['WORK']+'/grib/hrrr_ll.tif') as s: H=s.read(1); ht=s.transform
def bil(g,lat,lo):
    y=(90-lat)/0.25; x=(lo%360)/0.25; y0=int(y); x0=int(x); fy=y-y0; fx=x-x0; y1=min(y0+1,720); x1=(x0+1)%1440
    return float(g[y0,x0]*(1-fx)*(1-fy)+g[y0,x1]*fx*(1-fy)+g[y1,x0]*(1-fx)*fy+g[y1,x1]*fx*fy)
def hr(lat,lo):
    c=(lo-ht.c)/ht.a-.5; r=(lat-ht.f)/ht.e-.5
    if not (0<=r<H.shape[0]-1 and 0<=c<H.shape[1]-1): return None
    v=H[int(round(r)),int(round(c))]; return None if v<0 else float(v*100)
HW=np.load(os.environ['WORK']+'/grib/hrrr_w.npy')
def hwat(lat,lo):
    c=(lo-ht.c)/ht.a-.5; r=(lat-ht.f)/ht.e-.5
    if not (0<=r<H.shape[0]-1 and 0<=c<H.shape[1]-1): return 0.0
    return float(HW[int(round(r)),int(round(c))])
def comfort(wc): return max(0.15,min(1.0,(wc+30)/20))
def score(dp,fr,wc,st):
    c=comfort(wc); st=max(st,0)
    fresh=fr+0.5*st*c                      # snow falling on a comfortable day adds powder
    storm=1-min(0.5,st/50)*(1-c)           # heavy snow only hurts when it is also cold or windy
    base=min(1.0,max(dp,0)/20)          # no snow on the ground = 0; full credit from 20 cm
    return round(100*(0.5*math.sqrt(min(1,max(dp,0)/150))+0.5*math.sqrt(min(1,max(fresh,0)/50)))*c*storm*base)
Rs=json.load(open(O+'resorts.json'))
for r in Rs:
    la,lo=r['la'],r['lo']; mid=((r['tp'] or 0)+(r['bs'] or 0))/2
    h0=hr(la,lo); hw=hwat(la,lo); r['hr']=1 if (h0 is not None and hw>0.5) else 0
    dp=[];fr=[];wc=[];gi=[];st=[]
    zs=bil(hgt,la,lo)
    for k in range(8):
        d_=bil(out['dp'][k],la,lo)
        if h0 is not None: d_=max(0.0,d_+hw*(h0-bil(out['dp'][0],la,lo)))  # carry the sharper US analysis forward, faded at its edge
        T=bil(out['tt'][k],la,lo)-0.0065*(mid-zs); V=bil(out['vv'][k],la,lo)
        w=float(wchill(np.array(T),np.array(V)))
        f_=bil(out['fr'][k],la,lo); s_=bil(out['st'][k],la,lo)
        dp.append(round(d_)); fr.append(round(f_)); wc.append(round(w)); st.append(round(s_)); gi.append(score(d_,f_,w,s_))
    for x in ['s0','s3','s7','n3','n7']: r.pop(x,None)
    r.update(dp=dp,fr=fr,wc=wc,sd=st,gs=gi,s0=dp[0],gi=gi[0])
open(O+'resorts.json','w').write('[\n'+',\n'.join(json.dumps(x,ensure_ascii=False,separators=(',',':')) for x in Rs)+'\n]\n')
m=json.load(open(O+'meta.json')); m['snow_run']=str(R0); m['days']=['now']+[str(x.date()) for x in slots[1:]]
json.dump(m,open(O+'meta.json','w'))
top=sorted(Rs,key=lambda r:-r['gi'])[:5]
print([(r['n'],r['dp'][0],r['fr'][0],r['wc'][0],r['gi']) for r in top])
