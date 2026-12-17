import csv,sys,re
comp={'electron':({},-1),'N2p':({'N':2},1),'O2p':({'O':2},1),'N4p':({'N':4},1),'O4p':({'O':4},1),'O2pN2':({'O':2,'N':2},1),
'Om':({'O':1},-1),'O2m':({'O':2},-1),'O3m':({'O':3},-1),'O4m':({'O':4},-1),'N2':({'N':2},0),'O2':({'O':2},0),'O':({'O':1},0),'O1D':({'O':1},0),
'O2a':({'O':2},0),'O2b':({'O':2},0),'N2A':({'N':2},0),'N2B':({'N':2},0),'N2ap':({'N':2},0),'N2C':({'N':2},0),'N':({'N':1},0),'N2D':({'N':1},0),
'NO':({'N':1,'O':1},0),'NO2':({'N':1,'O':2},0),'NO3':({'N':1,'O':3},0),'N2O':({'N':2,'O':1},0),'N2O5':({'N':2,'O':5},0),'O3':({'O':3},0),'M':({},0)}
def tally(side):
    el={};q=0
    for s in side.split(' + '):
        s=s.strip(); d,c=comp[s]; q+=c
        for k,v in d.items(): el[k]=el.get(k,0)+v
    return el,q
bad=0; used=set()
for r in csv.DictReader(open(sys.argv[1])):
    l,rr=r['reaction'].split(' -> ')
    for s in (l+' + '+rr).split(' + '): used.add(s.strip())
    a,b=tally(l),tally(rr)
    if a!=b: bad+=1; print('UNBALANCED',r['id'],r['reaction'],a,b)
print('bad',bad); print(sorted(used-{'M'}), len(used-{'M'}))
