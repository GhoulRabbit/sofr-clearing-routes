"""Check witness files without importing the solver or its rank routines.

Usage: python -I audit.py --out results --books witnesses
Run verify.py with the same options first. All inputs are local.
"""
import argparse
import csv
import json
from fractions import Fraction as R
from pathlib import Path

UNIT = 1_000_000
PCT = (1,25,50,75,99)
HALF = R(1,2)


def require(test):
    if not test:
        raise ValueError('certificate failed')


def mass(arr):
    return [R(x)/UNIT for x in arr]


def leaves(grid, *arrays):
    require(grid == sorted(set(grid)))
    require(all(len(v) == len(grid) and min(v) >= 0 for v in arrays))


def cum(grid, weights, tick):
    return sum(x for r,x in zip(grid, weights) if r <= tick)


def at(grid, book, p, target, weak=False):
    before = cum(grid, book, p-1)
    require(before <= target if weak else before < target)
    require(cum(grid, book, p) >= target)


def envelope(grid, book, meta, weak, adjust=0):
    total = meta[0]+adjust
    require(sum(book) == total)
    for pct, tick in zip(PCT, meta[1:]):
        at(grid, book, tick, total*R(pct,100), weak)


def match(obs, grid, t, b, s, weak=False, db=0, ds=0):
    leaves(grid, t, b, s)
    require(all(a <= u <= v for a,u,v in zip(t,b,s)))
    envelope(grid, t, obs[0], weak)
    envelope(grid, b, obs[1], weak, db)
    envelope(grid, s, obs[2], weak, ds)


def fresh_gc(B, D):
    """Cumulative volume by rate after the proportional DVP haircut."""
    cdf = []
    gc = dvp = 0
    cut = sum(D)/5
    for x,y in zip(B,D):
        gc += x
        dvp += y
        cdf.append(gc+max(0, dvp-cut))
    return [z-x for x,z in zip([0]+cdf, cdf)]


def route(obs, arr, m):
    low, high, g, *vals = arr
    t, b, D, z, y = map(mass, vals)
    leaves(g, t, b, D, z, y)
    s = fresh_gc(b,D)
    match(obs,g,t,b,s)
    require(sum(z) == sum(y) == m)
    require(all(a <= v for a,v in zip(z,D)) and all(a <= v for a,v in zip(y,b)))
    lower = fresh_gc([v+a for v,a in zip(b,z)], [v-a for v,a in zip(D,z)])
    upper = fresh_gc([v-a for v,a in zip(b,y)], [v+a for v,a in zip(D,y)])
    at(g, lower, low, sum(lower)/2)
    at(g, upper, high, sum(upper)/2)
    return low, high


def inside(obs, low, high):
    t, b, _ = obs
    a = max([0]+[p for p,r in zip(PCT,t[1:]) if r < high])
    z = min([100]+[p for p,r in zip(PCT,b[1:]) if r > low])
    return ((t[0]-HALF)*a-(b[0]+HALF)*z)/100


def split(record):
    return (record[0], *map(mass, record[1:]))


def modern(obs, doc, line, starts):
    q,L,G,H,J,Hj,Ja,Ha = map(int,line[1:9])
    s, b = obs[2], obs[1]
    V = s[0]
    require(q == s[3] and s[2] <= L <= J <= q < H == s[4])
    require((G,Ja,Hj,Ha) == (L,J,H,H))
    require(min(V-b[0]-1,b[0]-HALF) >= 750 and (V-HALF)/2-(b[0]+HALF) > 75)
    require((V-HALF)/4 > 75)
    vals = tuple(map(int,line[11:18]))
    require((vals[0], vals[2], vals[3], vals[4], vals[6]) == (L,H,J,H,H))
    for m in (500,750):
        examples = doc['m'+str(m)]
        for name, a in examples.items():
            x,y = route(obs,a,m)
            if name in ('joint','min','unchanged'):
                _, _, g, t, B, D, z, _ = a
                B,D,z = map(mass,(B,D,z))
                S = fresh_gc(B,D)
                require(all(d <= s0-b0 for d,s0,b0 in zip(z,S,B)))
            if name == 'joint':
                require((x,y) == (J,H))
            if name == 'min':
                require(x == L)
            if name == 'unchanged':
                require(x == y == q)
        require({'min','joint','unchanged'} <= examples.keys())
    lim = doc['limits']
    for tag, ticks in [('min0',[L]),('joint0',[J,H]),('flat0',[q])]:
        grid,tg,bg,so = split(lim[tag])
        match(obs,grid,tg,bg,so,True)
        for tick in ticks:
            at(grid,so,tick,V*HALF,True)
    require(len(starts) == J-s[2])
    for ell, row in zip(range(s[2],J), starts):
        p = min(k for k,r in zip(PCT,b[1:]) if r > ell)
        target = q if ell < L else ell+H-J+1
        floor = inside(obs,ell,target)
        require(floor > (75 if ell < L else 150))
        require([R(x) for x in row[1:5]] == [ell,p,target,floor])
        for tag, width, edge in [('printed',R(0),R(row[5])),('cell',HALF,R(row[6])),
                                 ('edge750',R(0),R(750))]:
            if tag == 'edge750':
                if R(row[6]) >= 750:
                    continue
            else:
                require(9*edge == 5*(V-width)-R(p,10)*(b[0]+width) and edge > 500)
                if edge >= 750:
                    continue
            weak = tag != 'edge750'
            grid,tg,bg,so = split(lim[tag+'_'+str(ell)])
            match(obs,grid,tg,bg,so,weak,width,-width)
            require(so[0] == 0 and grid[0] < ell)
            M = (V-width)/2
            require(cum(grid,bg,ell) >= M-9*edge/10)
            require(cum(grid,so,ell) >= M+edge/10-(V-width-b[0]-width)/4)
            at(grid,so,H,M+edge/10,weak)
    for i in (5,6):
        first = min([J]+[int(r[1]) for r in starts if R(r[i]) < 750])
        require((vals[1],vals[5]) == (min(L,first),first))
    for name in ('thin0','thin','thick'):
        grid,tg,bg,so = split(doc['entry'][name])
        weak = name == 'thin0'
        match(obs,grid,tg,bg,so,weak)
        require(cum(grid,so,q-1) <= V*HALF-50)
        if not weak:
            require(cum(grid,so,q-1) < V*HALF-50)
        if name == 'thick':
            require(cum(grid,so,q) >= V*HALF+375)
        elif weak:
            require(cum(grid,so,q+1) == V*HALF)
        else:
            require(cum(grid,so,q+1) <= V*HALF+R(1,UNIT))
    for name, low, high, e in [('single',L,None,R(3,100)), ('both',J,H,R(3,100)),
                               ('neutral',q,q,R(75))]:
        grid,tg,bg,so = split(doc['lots'][name])
        match(obs,grid,tg,bg,so)
        require(all((100*v).denominator == 1 for pool in [tg,bg,so] for v in pool))
        at(grid,so,low,V*HALF-e)
        if high is not None:
            at(grid,so,high,V*HALF+e)
    return int(J>L)


def historical(obs, vp, qp, doc, line):
    b, s = obs[1:3]
    V, B, q = s[0], b[0], s[3]
    floor = int(line[-1])
    require(B+HALF < min((V-HALF)/2,(vp-HALF)/2,V-HALF-(vp+HALF)/2))
    require(5*(vp-HALF)-4*(V+HALF)-(B+HALF) > 0)
    require(qp <= q or vp < V)
    def endpoints(v,u,w):
        return (max(R(0),(v-u)*HALF) if qp<q else R(0),
                R(4,3)*(v-w)-R(5,4)*(u-w))
    l,h = endpoints(V,vp,B)
    a,_ = endpoints(V-HALF,vp+HALF,B)
    _,z = endpoints(V+HALF,vp-HALF,B-HALF)
    ok = qp >= q or vp > V
    cell = qp >= q or vp >= V
    require([R(x) for x in line[1:-1]] == [q,qp,vp-V,l,h,a,z,int(ok),int(cell)])
    require(('zero' in doc) == cell)
    cases = [('strict',V,vp,B),('base0',V,vp,B),
             ('lower0',V-HALF,vp+HALF,B),('upper0',V+HALF,vp-HALF,B-HALF)]
    if cell:
        cases.append(('zero',V,vp if ok else vp+R(1,4),B))
    for tag,v,u,w in cases:
        grid,tg,bg,D,E = split(doc[tag])
        weak = tag.endswith('0')
        leaves(grid,tg,bg,D,E)
        require(all(x <= y for x,y in zip(E,D)))
        pre = min(p for p,x in zip(grid[1:],D[1:]) if x)
        if tag != 'zero':
            require(pre == floor <= qp)
        R0 = [x if r >= pre else 0 for r,x in zip(grid,D)]
        at(grid,D,pre,sum(D)/4,weak)
        S = [x+y for x,y in zip(bg,R0)]
        match(obs,grid,tg,bg,S,weak,w-B,v-V)
        post = fresh_gc(bg,[x-y for x,y in zip(D,E)])
        require(sum(post) == u)
        at(grid,post,qp,u*HALF,weak)
        amin,amax = endpoints(v,u,w)
        require(sum(E) == (amin if weak else l+1 if tag == 'strict' else 0))
        require(amax > max(l+1,amin))
        if tag == 'zero':
            continue
        require(grid[0] < pre and D[0] >= sum(E))
        require(cum(grid,S,qp) >= v-u*HALF-sum(E))
        require(cum(grid,S,qp-1) <= v-u*HALF)
        if not weak:
            require(cum(grid,S,qp-1) < v-u*HALF and bg[grid.index(qp)] > 0)
    return int(a > 0)


def read(path):
    with path.open(encoding='ascii', newline='') as f:
        return list(csv.reader(f))[1:]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--books', type=Path, required=True)
    args = ap.parse_args()
    public = read(Path(__file__).resolve().parent/'rates.csv')
    daily = {r[0]: r for r in read(args.out/'daily.csv')}
    history = {r[0]: r for r in read(args.out/'historical.csv')}
    events = {}
    for rec in read(args.out/'thresholds.csv'):
        events.setdefault(rec[0], []).append(rec)
    active, past = [], []
    for rec in public:
        day = rec[0]
        if day >= '2024-11-22':
            name = 'current'
        elif rec[-1] and not '2023-01-09' <= day <= '2023-02-09':
            name = 'historical'
        else:
            continue
        obs = [list(map(int,rec[i:i+6])) for i in (1,7,13)]
        path = args.books/(name+'-'+day+'.json')
        doc = json.loads(path.read_text(encoding='utf-8'))
        try:
            if name == 'current':
                active.append(modern(obs,doc,daily[day],events.get(day,[])))
            else:
                past.append(historical(obs,int(rec[-2]),int(rec[-1]),doc,history[day]))
        except Exception:
            print('Failed on', day)
            raise
    print('Current dates, incompatible marginal endpoints:',len(active),sum(active))
    print('Historical dates, positive rounded infima:',len(past),sum(past))
    require((len(active),sum(active),len(past),sum(past)) == (502,151,1193,27))
    print('All witness and exclusion checks passed, independent of solver.')


if __name__ == '__main__':
    main()
