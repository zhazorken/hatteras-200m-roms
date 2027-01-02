#!/usr/bin/env python3
"""Observed salinity in Pamlico, Albemarle and their rivers.   python get_salinity.py OUT.csv [--from 2018-04-25 --to 2018-06-10]
Sources: Water Quality Portal (NC Department of Environmental Quality and others) and the ModMon stations of UNC on the SECOORA server.
Writes source,station,lon,lat,depth,date,salinity. Values outside 0 to 40 and points without a position are left out."""
import sys,csv,io,re,ssl,json,argparse,urllib.request,urllib.parse,datetime as dt
p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument('out'); p.add_argument('--from',dest='a',default='2018-04-25'); p.add_argument('--to',dest='b',default='2018-06-10'); BOX=(-77.2,34.6,-75.4,36.4)
def get(u):
    with urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'hatteras-200m-roms'}),timeout=180) as r: return r.read().decode('utf-8','replace')
def col(h,*w): return next((i for i,x in enumerate(h) if all(q.lower() in x.lower() for q in w)),None)
def wqp(res,sta):
    S=list(csv.reader(io.StringIO(sta))); h=S[0]; i,x,y=col(h,'MonitoringLocationIdentifier'),col(h,'LongitudeMeasure'),col(h,'LatitudeMeasure'); P={r[i]:(float(r[x]),float(r[y])) for r in S[1:] if len(r)>y and r[x] and r[y]}
    R=list(csv.reader(io.StringIO(res))); h=R[0]; i,d,v,n=col(h,'MonitoringLocationIdentifier'),col(h,'ActivityStartDate'),col(h,'ResultMeasureValue'),col(h,'CharacteristicName'); z=col(h,'ActivityDepthHeightMeasure','MeasureValue'); z=z if z is not None else col(h,'DepthHeight','MeasureValue'); o=[]
    for r in R[1:]:
        try: s=float(r[v])
        except (ValueError,IndexError): continue
        if r[i] in P and r[n].lower().startswith('salinity'):
            try: q=float(r[z])
            except (ValueError,TypeError,IndexError): q=''
            o.append(('WQP',r[i],*P[r[i]],q,r[d],s))
    return o
def erd(name,t):
    o=[]
    for r in list(csv.reader(io.StringIO(t)))[2:]:
        try: o.append(('SECOORA',name,float(r[2]),float(r[1]),abs(float(r[3])) if r[3] not in('','NaN') else '',r[0][:10],float(r[4])))
        except (ValueError,IndexError): pass
    return [q for q in o if q[6]==q[6]]
def secoora(var,A,B):
    out=[]
    E='https://erddap.secoora.org/erddap/tabledap/'
    try:
        L=[r for r in list(csv.reader(io.StringIO(get(E+'allDatasets.csv?'+urllib.parse.quote('datasetID,title,minLongitude,minLatitude&title=~"(?i).*(modmon|ferrymon|pamlico|neuse|albemarle).*"',safe='&=,')))))[2:] if r and r[0]!='allDatasets']
    except Exception as e: L=[['pamlico-sound-at-ps2-modmon','PS2','','']]; print('SECOORA list failed, one known station is tried:',type(e).__name__,str(e)[:150])
    n=k=0
    for r in L:
        try:
            if r[2] and not(BOX[0]<float(r[2])<BOX[2] and BOX[1]<float(r[3])<BOX[3]): continue
            x=erd(r[0],get(E+r[0]+'.csv?'+urllib.parse.quote(f'time,latitude,longitude,z,{var}&time>={A}T00:00:00Z&time<={B}T00:00:00Z',safe='&=,')))
        except Exception: continue                            # no salinity, or none in these dates
        out+=x; n+=len(x); k+=bool(x)
    return out,n,k,len(L)
def main():
    o=p.parse_args(); A,B=[dt.date.fromisoformat(x) for x in(o.a,o.b)]; out=[]; us=lambda d:d.strftime('%m-%d-%Y'); q=f'bBox={",".join(map(str,BOX))}&characteristicName=Salinity&startDateLo={us(A)}&startDateHi={us(B)}&mimeType=csv&zip=no'
    try: w=wqp(get('https://www.waterqualitydata.us/data/Result/search?'+q),get('https://www.waterqualitydata.us/data/Station/search?'+q)); out+=w; print(f'Water Quality Portal: {len(w)} values, {len({x[1] for x in w})} stations')
    except Exception as e: print('Water Quality Portal failed:',type(e).__name__,str(e)[:150])
    x,n,k,L=secoora('sea_water_practical_salinity',A,B); out+=x
    print(f'SECOORA: {n} values, {k} of {L} stations'); out=[q for q in out if 0<=q[6]<40]
    if not out: raise SystemExit('STOP: nothing was downloaded')
    with open(o.out,'w',newline='') as f: w=csv.writer(f); w.writerow('source,station,lon,lat,depth,date,salinity'.split(',')); w.writerows(out)
    print(f'wrote {o.out}: {len(out)} values')
if __name__=='__main__': main()
