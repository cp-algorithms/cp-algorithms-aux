import sys,collections,statistics as st
t=collections.defaultdict(dict); h=collections.defaultdict(set)
for l in open(sys.argv[1]):
    w=l.split()
    if len(w)==9 and w[3]=='wall': t[(w[0],int(w[1]))][w[2]]=(float(w[4])*1000,float(w[6])*1000,float(w[8])*1000)
    elif len(w)==4: h[w[0]].add(w[3])
    if 'FAIL' in l: print('FAIL',l)
for c in sorted({k[0] for k in t}):
    rs=[v for k,v in t.items() if k[0]==c and len(v)==2]
    d=[v['stream'][0]-v['base'][0] for v in rs]; u=[v['stream'][1]-v['base'][1] for v in rs]; s=[v['stream'][2]-v['base'][2] for v in rs]
    print(c,'n',len(rs),'hashes',len(h[c]),'base wall med %.0f'%st.median(v['base'][0] for v in rs),'d wall med %+.1f'%st.median(d),'faster %d/%d'%(sum(x<0 for x in d),len(d)),'d user %+.1f d sys %+.1f'%(st.median(u),st.median(s)))
