"""Reproduce every exhibit from the included rate extract. Python 3.10+.

No external packages or Internet connection. Optional --out DIR writes
auditable per-date files and --books DIR also emits constructive books.
None of the reconstructed trades are observed trades. See NOTICE.txt.
"""
from pathlib import Path
from datetime import date
from decimal import Decimal, localcontext
from hashlib import sha256
from itertools import product
from statistics import median
from collections import Counter
from math import prod
from fractions import Fraction as F
import argparse
import csv
import io
import json
import sys

BASE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(BASE))
from bounds import (Profile, U, Series, KP, add, check, knots, quantile, observed,
                    stress, take, trim)


def releases():
    buf = (BASE / 'rates.csv').read_bytes().replace(b'\r\n', b'\n')
    src = json.loads((BASE / 'sources.json').read_text(encoding='utf-8'))
    check(sha256(buf).hexdigest() == src['rates_sha256'], 'extract hash')
    rows = list(csv.reader(io.StringIO(buf.decode('ascii'))))[1:]
    check(len(rows) == 1725 and [r[0] for r in rows] == sorted({r[0] for r in rows}))
    old, new = {}, {}
    for r in rows:
        day = r[0]
        if day == '2021-08-05':
            check(not r[-1] and r[2] == '')
            continue
        t, b, s = (Series(U*int(r[i]), tuple(map(int, r[i+1:i+6])))
                   for i in (1, 7, 13))
        check(t.total <= b.total <= s.total)
        check(all(tuple(sorted(z.ticks)) == z.ticks for z in (t, b, s)))
        if day >= '2024-11-22':
            new[day] = t, b, s
            check(not r[-1])
        elif r[-1]:
            old[day] = t, b, s, U*int(r[-2]), int(r[-1])
    check(len(new) == 502 and len(old) == 1216)
    return old, new


def clean(old):
    return {d: obs for d, obs in old.items() if not '2023-01-09' <= d <= '2023-02-09'}


def ranks_of_book(grid, B, S, m, raw=False):
    # Reconstruct untrimmed DVP, including a bottom atom, then re-trim
    # after each transfer. This routine works on transaction masses,
    # independently of all the graph formulae for ranks and extrema.
    R = add(S, B, -1)
    D = list(R)
    check(sum(R) % 4 == 0)
    D[0] += sum(R)//4
    check(trim(D) == R)
    to_b = take(D if raw else R, m, high=not raw)
    to_d = take(B, m)
    lower = add(add(B, to_b), trim(add(D, to_b, -1)))
    upper = add(add(B, to_d, -1), trim(add(D, to_d)))
    check(sum(lower) == sum(S)+F(m,5) and sum(upper) == sum(S)-F(m,5))
    check(add(add(B, to_b), add(D, to_b, -1)) == add(B, D))
    check(add(add(B, to_d, -1), add(D, to_d)) == add(B, D))
    return quantile(grid, lower), quantile(grid, upper), D, to_b, to_d


def strict_example(t, b, s, m, low=None, high=None, raw=False):
    grid = knots(t, b, s, range(s.ticks[1], s.ticks[3]+1))
    base, e, d = s.total//2, m//10, (s.total-b.total)//4
    req = [(low, base-e)] if low is not None else []
    if high is not None:
        req += [(high, base+e)]
    if not raw:
        model = Profile(t, b, s, grid, eps=1, ranks=req)
    else:
        i = grid.index(low)
        model = Profile(t, b, s, grid, eps=1,
                        low_B=((i,base-9*e),), low_S=((i,base+e-d),),
                        ranks=req[1:])
    check(model.live, ('no strict witness', low, high, raw, m, t, b, s))
    T, B, S = model.book()
    l, h, D, to_b, to_d = ranks_of_book(grid, B, S, m, raw)
    check((low is None or low == l) and (high is None or high == h),
          ('direct rank mismatch', low, high, l, h, raw, m, t, b, s))
    return [l, h, grid, T, B, D, to_b, to_d]

def solve_day(t, b, s, dollars):
    m = dollars*U
    core, mandatory = stress(t, b, s, m)
    outer, robust = stress(t, b, s, m, width=U//2)
    check(core == outer, ('volume relaxation binds', core, outer))
    L, G, H, l, h, g, k = core
    check(h == k == H)
    q = s.med
    witness = {
        'min': strict_example(t, b, s, m, L),
        'joint': strict_example(t, b, s, m, l, h),
        'unchanged': strict_example(t, b, s, m, q, q),
    }
    if g != l:
        witness['joint_all'] = strict_example(t, b, s, m, g, k, raw=True)
    if G < L and G != g:
        witness['min_all'] = strict_example(t, b, s, m, G, raw=True)
    return (q, *core, mandatory, robust), witness

def extremes(t, b, s, v2, q2):
    R, K = s.total-b.total, 5*(v2-b.total)//4
    lo = max(0, (s.total-v2)//2) if q2 < s.med else 0
    return lo, F(4*R, 3)-K


def hist_profile(t, b, s, v2, q2, a, eps, start=None):
    V, B = s.total, b.total
    R, K = V-B, 5*(v2-B)//4
    G, J = R-3*(K+a)//4, V-v2//2
    check(B < min(V//2, v2//2, J) and K >= R, 'separation condition')
    check((v2-B) % 4 == (K+a) % 4 == 0 and G > 0)
    grid = knots(t, b, s, (q2,))
    grid = (grid[0]-1, *grid)
    i = grid.index(q2)
    # Demand a tiny atom of B at q2 in the strict witness for interpolation.
    for f in ((start,) if start is not None else range(1, i+1)):
        model = Profile(t, b, s, grid, eps=eps, first=(f, G),
                        low_S=((i, J-a),), high_S=((i-1, J),),
                        force_B=((i, eps),))
        if model.live:
            return model
    return None


def old_book(t, b, s, v2, q2, a, model):
    """Construct old raw D and removed subset E at an interior point."""
    grid, i = model.grid, model.grid.index(q2)
    T, B, S = model.book()
    D = add(S, B, -1)
    K = 5*(v2-b.total)//4
    D[0] = K+a-sum(D)
    v = max(0, s.total-v2//2-sum(S[:i+1]))
    check(0 <= v <= a)
    E = take(D, v, high=True)
    check(sum(E[:i+1]) == 0)
    E[0] += a-v
    return grid, T, B, D, E


def old_quantiles(inputs, book):
    t, b, s, v2, q2 = inputs
    grid, T, B, D, E = book
    floor = quantile(grid, D, 25)
    R = [v if r >= floor else 0 for r, v in zip(grid, D)]
    check(tuple(observed(grid, z) for z in (T, B, add(B, R))) == (t, b, s))
    rep = add(B, trim(add(D, E, -1)))
    check(sum(rep) == v2 and quantile(grid, rep) == q2,
          ('wrong post-filter fixing', q2, quantile(grid, rep)))
    return floor


def corners(obs):
    t, b, s, vp, qp = obs
    w = U//2
    return (obs, (t, b, s.shift(-w), vp+w, qp),
            (t, b.shift(-w), s.shift(w), vp-w, qp))

def entry_books(t, b, s):
    """Two-point DVP entry at q and q+2. Size parameters are gross."""
    q = s.med
    grid = knots(t, b, s, (q+1, q+2))
    i = grid.index(q)
    H = s.total//2
    out = {}
    for case in ('thin0', 'thin', 'thick'):
        eps = 0 if case == 'thin0' else 1
        upper = [(i-1, H-50*U)]
        lower = []
        if case == 'thick':
            lower = [(i, H+375*U)]
        else:
            upper += [(i+1, H+2*eps)]
        m = Profile(t, b, s, grid, eps=eps, low_S=lower, high_S=upper)
        check(m.live)
        T, B, S = m.book()
        check(sum(S[:i]) <= H-50*U-eps)
        if case == 'thick':
            check(sum(S[:i+1]) >= H+375*U)
        else:
            check(H <= sum(S[:i+2]) <= H+eps)
        out[case] = (grid, T, B, S)
        if eps == 0:
            continue
        R = add(S, B, -1)
        D = list(R)
        D[0] += sum(R)//4
        for route, gross in ((0, 625), (500, 625), (500, 500), (500, 0)):
            z = take(R, route*U, high=True)
            F0 = (route+4*gross)*U//10
            high_cases = {0, gross*U}
            if F0 < gross*U:
                high_cases.update((F0, F0+5))
            for w in high_cases:
                raw = add(D, z, -1)
                raw[i] += gross*U-w
                raw[i+2] += w
                value = quantile(grid, add(add(B, z), trim(raw)))
                check(value == q+2*(case == 'thin' and w > F0),
                      ('entry arithmetic', case, route, gross, w))
    return out


def solve_history(obs):
    """Certify nominal and rounded sharp intervals at one common first bin."""
    t, b, s, vp, qp = obs
    lo, hi = extremes(*obs)
    a = lo+U
    lower_corner, upper_corner = corners(obs)[1:]
    robust_lo = extremes(*lower_corner)[0]
    robust_hi = extremes(*upper_corner)[1]
    check(robust_lo <= lo < a < hi <= robust_hi)
    check(vp < s.total or qp <= s.med)
    xl = s.total - vp
    # Bounds on the full volume cell, including the signs of all coefficients.
    w = U//2
    check(b.total+w < min((s.total-w)//2, (vp-w)//2, s.total-w-(vp+w)//2))
    check(5*(vp-w) - 4*(s.total+w) - (b.total+w) > 0)
    trial = hist_profile(*obs, a, 1)
    check(trial is not None)
    for f in range(trial.first[0], trial.grid.index(qp)+1):
        pi = hist_profile(*obs, a, 1, f)
        if pi is None:
            continue
        ends = [hist_profile(*z, extremes(*z)[0], 0, f) for z in corners(obs)]
        if all(ends):
            break
    else:
        raise AssertionError(('no common first bin', obs))
    out = {'strict': old_book(*obs, a, pi)}
    floor = old_quantiles(obs, out['strict'])
    check(pi.grid[f] == floor)
    for name, z, end in zip(('base0', 'lower0', 'upper0'), corners(obs), ends):
        point, last = extremes(*z)
        check(point+U < last and point < a)
        out[name] = old_book(*z, point, end)
        # Verify one actual book half way to each closed boundary,
        # at fixed f. Restore strictness before assigning the deletions.
        ot, ob, os, ov, oq = z
        combo = (t, b.shift((ob.total-b.total)//2), s.shift((os.total-s.total)//2),
                 (vp+ov)//2, oq)
        T, B, S = [[F(i+j, 2) for i,j in zip(x,y)]
                   for x,y in zip(pi.book(), end.book())]
        D = add(S, B, -1)
        remove = (a+point)//2
        cp = combo[2].total
        D[0] = 5*(combo[3]-combo[1].total)//4+remove-sum(D)
        over = max(0, cp-combo[3]//2-sum(S[:pi.grid.index(qp)+1]))
        E = take(D, over, high=True)
        E[0] += remove-over
        old_quantiles(combo, (pi.grid, T, B, D, E))
    # The only possible rounded case where zero newly becomes attainable
    # has equal printed volumes and a declining indicative rate.
    zero = (qp >= s.med or vp > s.total)
    zero_round = (qp >= s.med or vp >= s.total)
    if zero_round:
        trial_obs = obs if zero else (t, b, s, vp+U//4, qp)
        p = hist_profile(*trial_obs, 0, 1)
        check(p is not None)
        out['zero'] = old_book(*trial_obs, 0, p)
        old_quantiles(trial_obs, out['zero'])
    return (s.med, qp, -xl//U, F(lo,U), F(hi,U), F(robust_lo,U),
            F(robust_hi,U), int(zero), int(zero_round), floor), out

def cmp_gap(t, b, low, high, width=U//2):
    """Volume that must lie strictly between low and high, in common units."""
    p = max((a for a, r in zip(KP, t.ticks) if r < high), default=0)
    k = min((a for a, r in zip(KP, b.ticks) if r > low), default=100)
    return p*((t.total-width)//100)-k*((b.total+width)//100)


def threshold(b, s, low, width=0):
    k = min((k for k, r in zip(KP, b.ticks) if r > low), default=100)
    cap = (b.total+width)//100*k
    return F(10*((s.total-width)//2-cap), 9), k


def frontier(t, b, s):
    H, q, low = s.ticks[3], s.med, s.ticks[1]
    L = next(l for l in range(low, q+1) if cmp_gap(t, b, l, q) <= 0)
    J = next(l for l in range(L, q+1) if cmp_gap(t, b, l, H) <= 0)
    return L, J, H


def sharp_route(obs, low, high, width, amount=None):
    """Certificate at a critical size (closure), or strict at the upper size."""
    t, b, s = obs
    grid = knots(t, b, s, range(s.ticks[1], s.ticks[3]+1))
    i = grid.index(low)
    radius, _ = threshold(b, s, low, width)
    eps = int(amount is not None)
    m = radius if not eps else F(amount)
    b, s = b.shift(width), s.shift(-width)
    base, depth = s.total//2, (s.total-b.total)//4
    model = Profile(t, b, s, grid, eps=eps, low_B=[(i,base-9*m/10)],
                    low_S=[(i,base+m/10-depth)], ranks=[(high,base+m/10)])
    check(model.live)
    result = (grid, *model.book())
    if eps:
        lo, hi, *_ = ranks_of_book(grid, result[2], result[3], m, raw=True)
        check(lo <= low and hi == high)
    return result



def lot_books(obs):
    """Each pool, including gross D, has $10 million increments."""
    t,b,s = obs
    grid = knots(t,b,s,range(s.ticks[1],s.ticks[3]+1))
    L,J,H = frontier(t,b,s)
    lot = U//100
    M = s.total//2
    results = {}
    for name, count, low, high in (('single',3,L,None), ('both',3,J,H),
                                    ('neutral',7500,s.med,s.med), ('two',2,J,H)):
        ranks = [(low,M-count*lot)]
        if high is not None:
            ranks += [(high,M+count*lot)]
        model = Profile(t,b,s,grid,eps=lot,ranks=ranks)
        if not model.live:
            check(name == 'two')
            continue
        T,B,S = model.book()
        check(all(w % lot == 0 for z in (T,B,S) for w in z))
        for size in (count,7500):
            x,y,D,z,take_b = ranks_of_book(grid,B,S,size*lot*10)
            check(x == low and (high is None or y == high))
            check(all(w % lot == 0 for a in (D,z,take_b) for w in a))
        results[name] = (grid,T,B,S)
    return results

def switches(obs, intervals):
    t, b, s = obs
    L, J, H = frontier(t, b, s)
    q = s.med
    check(b.total-U//2 >= 750*U and s.total-b.total-U >= 750*U)
    check((s.total-U//2)//2-b.total-U//2 > 75*U and (s.total-U//2)//4 > 75*U)
    certs, levels = {}, []
    grid = knots(t, b, s, range(s.ticks[1], s.ticks[3]+1))
    # Closed limits at size zero. Strict books at m = 750 are checked
    # independently by solve_day. Mix the books before reconstructing DVP.
    for name, rates in (('min0', (L,)), ('joint0', (J, H)), ('flat0', (q, q))):
        closed = Profile(t, b, s, grid, ranks=[(p, s.total//2) for p in rates])
        check(closed.live)
        certs[name] = [grid, *closed.book()]
    for ell in range(s.ticks[1], J):
        r = q if ell < L else ell+H-J+1
        required = cmp_gap(t, b, ell, r)
        check(required > (75 if ell < L else 150)*U)
        critical, k = threshold(b, s, ell)
        optimistic, _ = threshold(b, s, ell, U//2)
        check(k < 100 and optimistic > 500*U)
        levels.append((ell, k, r, F(required,U), critical/U, optimistic/U))
        if optimistic < 750*U:
            end = sharp_route(obs, ell, H, 0, 750*U)
            certs['edge750_'+str(ell)] = end
            for tag, width in (('printed', 0), ('cell', U//2)):
                event, _ = threshold(b, s, ell, width)
                if event < 750*U:
                    corner = sharp_route(obs, ell, H, width)
                    certs[tag+'_'+str(ell)] = corner
                    # Rebuild the raw book at the midpoint and evaluate both routes.
                    amt = (event+750*U)/2
                    _, T, B, S = (grid, *[[F(i+j,2) for i,j in zip(x,y)]
                                          for x,y in zip(corner[1:],end[1:])])
                    check(observed(grid, T) == t)
                    check(observed(grid, B) == b.shift(width//2))
                    check(observed(grid, S) == s.shift(-width//2))
                    lo, hi, *_ = ranks_of_book(grid, B, S, amt, raw=True)
                    check(lo <= ell and hi == H)
    for amount, answer in intervals.items():
        qs, lo, raw, hi, sl, sh, al, ah = answer[:8]
        check((qs, lo, hi, sl, sh, ah) == (q, L, H, J, H, H))
        for col in (4, 5):
            best = min([J]+[v[0] for v in levels if v[col] < amount])
            check(al == best and raw == min(L, best))
    return levels, certs


def frontier_at(L, J, levels, amount, cell):
    i = 5 if cell else 4
    common = min([J]+[v[0] for v in levels if v[i] < amount])
    return min(L, common), common

def tiny_checks():
    """Independent enumeration at three ticks and a granularity of one lot."""
    grid = (0, 1, 2, 3)
    probs = (25, 50, 75)
    lot = 100
    def pools():
        for i in range(5):
            for j in range(5-i):
                yield [0, i*lot, j*lot, (4-i-j)*lot]
    groups = {}
    count = 0
    for T, J, R in product(pools(), repeat=3):
        B = add(T, J)
        S = add(B, R)
        key = tuple(observed(grid, x, probs) for x in (T, B, S))
        groups.setdefault(key, []).append(tuple(sum(S[:i+1]) for i in range(4)))
        count += 1
    pairs = 0
    for key, rows in groups.items():
        m = Profile(*key, grid, eps=lot, probs=probs)
        check(m.live)
        lo, hi = m.limits()
        check(lo == list(map(min, zip(*rows))) and hi == list(map(max, zip(*rows))))
        for i in (1, 2):
            for side, ref in (('low', lo), ('high', hi)):
                _, _, S = m.book(side, i)
                check(sum(S[:i+1]) == ref[i])
        if key[2].ticks == (1,2,3):
            base = Profile(*key, grid, probs=probs)
            lower, upper = base.limits()
            for x, y in product((0, 100, 200, 300), repeat=2):
                fast = upper[1] >= 600-x and lower[2] <= 600+y and -base.d[2][1] <= x+y
                direct = Profile(*key, grid, probs=probs, low_S=[(1,600-x)],
                                 high_S=[(2,600+y)]).live
                check(fast == direct)
                pairs += 1
    return count, len(groups), pairs

def num(x, places=3):
    z = F(x)
    with localcontext() as ctx:
        ctx.prec = 55
        return f'{Decimal(z.numerator)/Decimal(z.denominator):.{places}f}'


def summary(name, data):
    x = sorted(map(F, data))
    print(name, 'n', len(x), 'min/median/max/mean',
          *[num(a) for a in (x[0], median(x), x[-1], sum(x)/len(x))])


def deposit(folder, name, header, rows):
    out = io.StringIO()
    wr = csv.writer(out, lineterminator='\n')
    wr.writerow(header.split())
    wr.writerows(rows)
    content = out.getvalue().encode('utf-8')
    print(name, sha256(content).hexdigest())
    if folder:
        folder.mkdir(parents=True, exist_ok=True)
        dest = folder/name
        check(not dest.exists() or dest.read_bytes() == content, 'output already exists')
        dest.write_bytes(content)


def books(folder, day, section, data):
    if not folder:
        return
    folder.mkdir(parents=True, exist_ok=True)
    dest = folder/(section+'-'+day+'.json')
    # Rational masses may be stored as 'a/b', in multiples of $1,000.
    content = json.dumps(data, default=str, sort_keys=True, indent=1)+'\n'
    check(not dest.exists() or dest.read_text(encoding='utf-8') == content)
    dest.write_text(content, encoding='utf-8', newline='\n')


def coupon(tables):
    days = [d for d in tables if '2025-01-02' <= d <= '2026-01-02']
    check(days[0] == '2025-01-02' and days[-1] == '2026-01-02')
    intervals = [(d, (date.fromisoformat(next_d)-date.fromisoformat(d)).days)
                 for d, next_d in zip(days, days[1:])]
    check(len(intervals) == 249 and sum(v for d,v in intervals) == 365)
    def factor(i):
        return prod(1+F(tables[d][i]*gap, 3_600_000) for d,gap in intervals)
    q, L, H, J = (factor(i) for i in (0,1,3,4))
    print('2025 window. Dates with incompatible extremes',
          sum(tables[d][1] != tables[d][4] for d,gap in intervals))
    print('Coupons in bp, baseline/low/high/joint low',
          *[num(10_000*(a-1),6) for a in (q, L, H, J)])
    print('USD for $10bn, independent/common/excess',
          *[num(10**10*a,2) for a in (H-L, H-J, J-L)])



def plot(events, results, out):
    """Draw the count just after each nominal cutoff."""
    times = sorted({v[4] for seq in events.values() for v in seq if v[4] < 750})
    points = ['(500,151)']
    last = 151
    for x, y in zip(times, times[1:]+[F(750)]):
        m = (x+y)/2
        tally = sum(lo < j for d,w in results.items()
                    for lo, j in [frontier_at(w[1],w[4],events[d],m,False)])
        if tally != last:
            points.append(f'({num(x,5)},{last}) ({num(x,5)},{tally})')
            last = tally
    check(last == 5)
    content = (r'\draw[line width=.94pt] plot coordinates {'+'\n'+'\n'.join(points)
               +'\n'+r'(750,5)};'+'\n')
    expected = BASE/'frontier.tex'
    if expected.exists():
        check(expected.read_text(encoding='ascii') == content)
    if out:
        (out/'frontier.tex').write_text(content,encoding='ascii',newline='\n')


def modern(new, out, bookdir):
    main, large, events, rows = {}, {}, {}, []
    granular = 0
    for day, obs in new.items():
        A, W = solve_day(*obs, 500)
        B, X = solve_day(*obs, 750)
        levels, Y = switches(obs, {500:A, 750:B})
        types = entry_books(*obs)
        lots = lot_books(obs)
        granular += int("two" in lots)
        books(bookdir, day, 'current',
              dict(m500=W, m750=X, limits=Y, entry=types, lots=lots))
        main[day], large[day], events[day] = A, B, levels
        rows.append((day, *A[:8], F(A[8],U), F(A[9],U), *B[1:8]))
    print('Current methodology', len(new), min(new), max(new))
    print('Lot check. Joint optimum at 0.2 and 0.3 billion:',granular,len(new))
    print('Minimum V, B, V-B, V/2-B, USD bn',
          *(min(F(x,U) for x in v) for v in zip(*[
              (s.total,b.total,s.total-b.total,s.total//2-b.total)
              for t,b,s in new.values()])))
    print('B/V range', *[num(op(F(b.total,s.total) for t,b,s in new.values()),5)
                         for op in (min, max)])
    for title, i, j in (('Down',0,1), ('Up',3,0), ('Independent',3,1), ('Common',5,4)):
        summary(title, [v[i]-v[j] for v in main.values()])
    print('Flat lower endpoint', sum(v[0] == v[1] for v in main.values()))
    print('Marginal improvements on quartiles',
          sum(main[d][1] > s.ticks[1] for d,(t,b,s) in new.items()),
          sum(main[d][3] < s.ticks[3] for d,(t,b,s) in new.items()))
    print('Spread reduction (retained)', sorted(Counter(v[4]-v[1] for v in main.values()).items()))
    print('Spread reduction (all, 750)', sorted(Counter(v[6]-v[2] for v in large.values()).items()))
    for year in ('2024','2025','2026'):
        z = [v for d,v in main.items() if d.startswith(year)]
        print('Year', year, 'n', len(z), 'incompatible', sum(v[4] > v[1] for v in z))
    missing = [v for v in main.values() if v[4] > v[1]]
    summary('Min BGCR inside, printed', [F(v[8], U) for v in missing])
    summary('Min BGCR inside, relaxed', [F(v[9], U) for v in missing])
    for tag, cond in (('marginal',True),('joint',False)):
        summary('Cross interval, '+tag, [v[3] for d,seq in events.items() for v in seq
                                       if (v[0] < main[d][1]) == cond])
    print('First allowed switch thresholds, USD bn')
    for i in (4,5):
        print(*min((v[i],d,v[0]) for d,seq in events.items() for v in seq))
    print('All-source experiment. USD bn, printed then cells.')
    for amt in (500, 550, 600, 650, 700, 750):
        line = []
        for cell in (False, True):
            gains = tighter = loss = 0
            for d,v in main.items():
                L, J = v[1], v[4]
                a, b = frontier_at(L, J, events[d], amt, cell)
                gains += J > b
                tighter += L > a
                loss += b > a
            line += [gains, tighter, loss]
        print(amt, *line)
    print('Dec 26 example, $500bn then $750bn', main['2024-12-26'], large['2024-12-26'][:8])
    print('All current certificates, two-point entry and neutral witnesses passed.')
    coupon(main)
    deposit(out, 'daily.csv',
            'date q L G500 H J Hjoint Jall500 Hall500 mandatory_bn relaxed_bn '
            'L750 G750 H750 J750 Hjoint750 Jall750 Hall750', rows)
    plot(events, main, out)
    deposit(out, 'thresholds.csv',
            'date low_bp percentile upper_test_bp forced_bn threshold_nominal_bn threshold_cell_bn',
            [(day,*row) for day,seq in events.items() for row in seq])


def historical(old, out, bookdir):
    subset = clean(old)
    check(len(subset) == 1193)
    tab = {}
    for d,z in subset.items():
        tab[d], data = solve_history(z)
        books(bookdir, d, 'historical', data)
    print('Historical overlap/usable', len(old), len(tab), min(tab), max(tab))
    print('Rows by volume change, columns: down, same, up')
    for delta in (-2,-1,0,1,2):
        row = Counter((q>p)-(q<p) for p,q,d,*rest in tab.values()
                      if max(-2,min(2,d)) == delta)
        print(delta, row[-1], row[0], row[1])
    for title, check_date in (('All', lambda d: True),
                              ('Early', lambda d: d < '2022-01-24'),
                              ('Later', lambda d: d >= '2022-01-24')):
        pop = [x for d,x in tab.items() if check_date(d)]
        print(title, 'n', len(pop), 'direction',
              *(sum(((z[1]>z[0])-(z[1]<z[0])) == k for z in pop) for k in (-1,0,1)))
        for lo, flag in ((3,7),(5,8)):
            print('Positive inf / zero excluded / sum / max (USD bn)',
                  sum(z[lo]>0 for z in pop), sum(not z[flag] for z in pop),
                  sum(z[lo] for z in pop), max(z[lo] for z in pop))
    print('Largest robust infimum', [d for d,x in tab.items() if x[5] == max(z[5] for z in tab.values())])
    print('Smallest volume drop for a rate rise', min(-z[2] for z in tab.values() if z[0] < z[1]))
    print('Min K-R (printed)', min(F(5*(vp-b.total)-4*(s.total-b.total),4*U)
                                      for t,b,s,vp,qp in subset.values()))
    print('Min distance to upper endpoint, all tested corners',
          min((hi-lo)/U for obs in subset.values() for z in corners(obs)
              for lo,hi in [extremes(*z)]))
    summary('Upper endpoint (printed)', [z[4] for z in tab.values()])
    summary('Upper endpoint (cell)', [z[6] for z in tab.values()])
    print('Strict interior, boundary, interpolation and zero tests passed.')
    deposit(out, 'historical.csv',
            'date q_bp qprime_bp volume_change_bn inf_bn sup_bn inf_cell_bn '
            'sup_cell_bn zero_feasible zero_cell_feasible synthetic_first_bp',
            [(d,*v) for d,v in tab.items()])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out', type=Path, help='directory for the three CSV outputs')
    ap.add_argument('--books', type=Path, help='directory for synthetic witness files')
    opts = ap.parse_args()
    print('New York Fed data, modified. See NOTICE.txt for terms and credits.')
    print('Integer lots: triples/release types/weak pair tests', *tiny_checks())
    old, new = releases()
    modern(new, opts.out, opts.books)
    historical(old, opts.out, opts.books)
    print('All checks passed.')


if __name__ == '__main__':
    main()
