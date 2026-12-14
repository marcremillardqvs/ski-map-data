import os
import json, math, csv, collections, datetime as _dt
CUT=(_dt.datetime.utcnow()-_dt.timedelta(days=4)).strftime('%Y%m%d')
import numpy as np
st={}
for l in open(os.environ['WORK']+'/ghcn/stations.txt'):
    st[l[0:11]]=(float(l[12:20]),float(l[21:30]),float(l[31:37]),l[41:71].strip())
last={}
for r in csv.reader(open(os.environ['WORK']+'/ghcn/snwd_dec.csv')):
    sid,d,_,v,mf,qf=r[:6]
    if qf.strip(): continue
    if sid not in last or d>last[sid][0]: last[sid]=(d,int(v)/10.0)  # mm -> cm
obs=[(sid,)+st[sid]+last[sid] for sid in last if sid in st and last[sid][0]>=CUT]
print('stations with obs since Dec 8:',len(obs), collections.Counter(o[0][:2] for o in obs).most_common(12))
R=json.load(open(os.environ['OUT']+'/resorts.json'))
near=0; cc=collections.Counter()
lat=np.array([o[1] for o in obs]); lon=np.array([o[2] for o in obs])
for r in R:
    d=np.hypot((lat-r['la'])*111,(lon-r['lo'])*111*math.cos(math.radians(r['la'])))
    if d.min()<25: near+=1; cc[r['cc']]+=1
print('resorts with a station within 25 km:',near,'of',len(R), cc.most_common(15))
json.dump(obs,open(os.environ['WORK']+'/ghcn/obs.json','w'))
