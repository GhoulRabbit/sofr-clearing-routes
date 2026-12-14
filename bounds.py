"""Rank bounds and constructive books. No floating-point solver is used.

Volumes are integer units of $1,000 (or any common finer unit). For the
old-method exercise choose a common multiple of 4, 5, 100 before scaling.
All rates in the public extract are integer basis points.  The data notice
and permissions are in NOTICE.txt. All reconstructed books are synthetic.
"""
from dataclasses import dataclass
from fractions import Fraction as F


U = 1_000_000  # units in $1 billion
KP = (1, 25, 50, 75, 99)
INF = 10**24


def check(ok, what='invariant failed'):
    if not ok:
        raise AssertionError(what)


@dataclass(frozen=True)
class Series:
    total: int
    ticks: tuple

    def shift(self, correction):
        return Series(self.total + correction, self.ticks)

    @property
    def med(self):
        return self.ticks[2]


def bounds(series, grid, epsilon=0, width=0, probs=KP):
    # The outer calculation relaxes volume totals in both directions.
    # For outer calculations only, endpoint totals are intervals.
    if series is None:
        return [0]*len(grid), [0]+[INF]*(len(grid)-1)
    a = series.total-width
    b = series.total+width
    check(a % 100 == b % 100 == 0)
    cut = tuple(zip(probs, series.ticks))
    lo = [max((k*(a//100) for k, p in cut if p <= r), default=0) for r in grid]
    hi = [min((k*(b//100)-epsilon for k, p in cut if p > r), default=b) for r in grid]
    lo[-1] = a
    hi[0] = 0
    return lo, hi


def knots(t, b, s, extra=()):
    vals = sorted(set(tuple(extra)+tuple(p for r in (t, b, s)
                                        if r is not None for p in r.ticks)))
    return (vals[0]-1, *vals, vals[-1]+1)


def changes(a):
    return [x-y for x, y in zip(a, [0]+list(a[:-1]))]


def add(x, y, sign=1):
    check(len(x) == len(y))
    out = [a + sign*b for a, b in zip(x, y)]
    check(min(out) >= 0, 'negative volume')
    return out


def quantile(grid, weights, k=50):
    check(min(weights) >= 0 and sum(weights) > 0)
    target = k*sum(weights)
    acc = 0
    for r, v in zip(grid, weights):
        acc += 100*v
        if acc >= target:
            return r
    raise AssertionError('rank exceeds book')


def observed(grid, weights, probs=KP):
    return Series(sum(weights), tuple(quantile(grid, weights, k) for k in probs))


def trim(unfiltered, share=20):
    # Remove the lowest share percent, splitting the cutoff atom.
    v = sum(unfiltered)*share
    return add(unfiltered, take(unfiltered, v//100 if v % 100 == 0 else F(v, 100)), -1)


def take(source, amount, high=False):
    check(0 <= amount <= sum(source))
    result = [0]*len(source)
    for i in (reversed(range(len(source))) if high else range(len(source))):
        result[i] = min(amount, source[i])
        amount -= result[i]
    return result


class Profile:
    """Difference constraints on the middle cumulative book.

    Node 0 is the empty cut. The final node is the cut after all records.
    Rank statements are (basis point cutoff, required absolute position).
    A 'first' constraint is (first positive retained bin index, minimum atom).
    """
    def __init__(self, t, b, s, grid, eps=0, width=0, ranks=(),
                 low_B=(), low_S=(), high_S=(), first=None, force_B=(), probs=KP):
        self.grid = grid
        self.series = (t, b, s)
        self.probs = probs
        self.first = first
        self.eps = eps
        self.width = width
        self.live = False
        self.tl, self.tu = tl, tu = bounds(t, grid, eps, width, probs)
        self.bl, self.bu = bl, bu = bounds(b, grid, eps, width, probs)
        self.sl, self.su = sl, su = bounds(s, grid, eps, width, probs)
        n = len(grid)
        for value, pos in ranks:
            check(value in grid)
            for i, r in enumerate(grid):
                if r < value:
                    su[i] = min(su[i], pos-eps)
                else:
                    sl[i] = max(sl[i], pos)
        for k, val in low_B:
            bl[k] = max(bl[k], val)
        for k, val in low_S:
            sl[k] = max(sl[k], val)
        for k, val in high_S:
            su[k] = min(su[k], val-eps)
        if first is not None:
            f, h = first
            check(0 < f < n and h >= 0)
            for i in range(f):
                bl[i] = max(bl[i], sl[i])
            for j in range(f, n):
                bu[j] = min(bu[j], su[j]-h)
        if any(l > h for l, h in zip(sl+bl+tl, su+bu+tu)):
            return
        d = [[INF]*n for i in range(n)]
        for i in range(n):
            d[i][i] = 0
            d[0][i] = bu[i]
            d[i][0] = -bl[i]
        for i in range(n):
            for j in range(i+1, n):
                d[i][j] = min(d[i][j], su[j]-sl[i])
                d[j][i] = min(d[j][i], 0, tu[i]-tl[j])
        for i, value in force_B:
            d[i][i-1] = min(d[i][i-1], -value)
        # All-pairs shortest paths, with early rejection of negative cycles.
        for k, row in enumerate(d):
            if row[k] < 0:
                return
            for i, dest in enumerate(d):
                ik = dest[k]
                for j, v in enumerate(row):
                    if dest[j] > ik+v:
                        dest[j] = ik+v
        if any(d[i][i] < 0 for i in range(n)):
            return
        self.live = True
        self.d = d

    def limits(self):
        check(self.live and self.first is None)
        n, d = len(self.grid), self.d
        lo = [max(self.sl[j]-d[i][j] for j in range(i+1)) for i in range(n)]
        hi = [min(self.su[j]+d[j][i] for j in range(i, n)) for i in range(n)]
        return lo, hi

    def book(self, side='low', index=0):
        """Return increments of T, B, S, not three disjoint books."""
        check(self.live and self.width == 0 and all(self.series))
        n, d = len(self.grid), self.d
        if side == 'low':
            B = [x-d[index][0] for x in d[index]]
        else:
            B = [d[0][index]-row[index] for row in d]
        T = [B[i]+max(self.tl[j]-B[j] for j in range(i, n))
             for i in range(n)]
        if side == 'low':
            S = [B[i]+max(self.sl[j]-B[j] for j in range(i+1))
                 for i in range(n)]
            if self.first is not None:
                f, h = self.first
                S = [max(v, B[i]+h) if i >= f else v for i, v in enumerate(S)]
        else:
            check(self.first is None)
            S = [B[i]+min(self.su[j]-B[j] for j in range(i, n))
                 for i in range(n)]
        for v, lo, hi in ((T, self.tl, self.tu), (B, self.bl, self.bu),
                          (S, self.sl, self.su)):
            check(all(l <= value <= r for value, l, r in zip(v, lo, hi)), 'caps')
        out = tuple(changes(c) for c in (T, B, S))
        check(all(0 <= a <= b <= c for a, b, c in zip(*out)), 'nesting')
        if self.eps:
            check(tuple(observed(self.grid, w, self.probs) for w in out)
                  == self.series, 'reported tick mismatch')
        return out


def stress(t, b, s, amount, width=0, uniform=False):
    """Sharp joint tests with the GCF cap and with the retained-only route.

    For a volume cell (width>0) return necessary tests, to be matched with
    strict inner witnesses at the displayed totals. Only the interval from
    the 25th to the 75th percentile can be at issue for the public sample.
    """
    check(amount <= min(b.total-width, s.total-b.total-2*width))
    v, q = s.total, s.med
    base = v//2
    e = amount//10
    check(amount % 10 == 0 and width % 2 == 0)
    check(base-width//2-e > b.total+width, 'hidden tail may matter')
    check(e < (v-width)//4)
    grid = knots(t, b, s, range(s.ticks[1], s.ticks[3]+1))
    family = Profile(t, b, s, grid, width=width)
    check(family.live)
    lo, hi = family.limits()
    tlo = base-width//2
    thi = base+width//2
    pool_low = tlo-e
    # Lower bound on W/2+m/10-(W-B)/4 = (W+B)/4 + m/10.
    raw_low = (v+b.total-2*width)//4+(0 if uniform else e)
    gc_low = tlo-9*e
    high = thi+e
    left = next(i for i, r in enumerate(grid) if hi[i] >= pool_low)
    left_raw = next(i for i, r in enumerate(grid)
                    if hi[i] >= pool_low or
                    (hi[i] >= raw_low and family.d[0][i] >= gc_low))
    right = next(i for i, r in enumerate(grid) if lo[i] >= high)
    check(s.ticks[1] <= grid[left_raw] <= grid[left] <= q <= grid[right] <= s.ticks[3])
    # If both ranks can move to endpoints, that pair is optimal. Otherwise
    # search cuts in descending spread order, breaking ties at the higher rate.
    best = best_all = None
    threshold = 0
    for diff in range(grid[right]-grid[left_raw], -1, -1):
        for r in range(grid[right], q-1, -1):
            l = r-diff
            if l < grid[left_raw] or l > q:
                continue
            i = grid.index(l)
            j = grid.index(r)-1
            if l < q < r:
                mandatory = -family.d[j][i]
                if r == grid[right] and l == grid[left_raw]:
                    threshold = mandatory
                pure = hi[i] >= pool_low and lo[j] < high and mandatory < 2*e
            else:
                pure = hi[i] >= pool_low
            if pure:
                if best is None:
                    best = l, r
                if best_all is None:
                    best_all = l, r
            if best_all is None and gc_low <= family.d[0][i] and hi[i] >= raw_low:
                full = Profile(t, b, s, grid, width=width,
                               low_B=((i, gc_low),), low_S=((i, raw_low),),
                               high_S=((j, high),) if r > q else ())
                if full.live:
                    best_all = l, r
            if best is not None and best_all is not None:
                break
        if best is not None and best_all is not None:
            break
    check(best is not None and best_all is not None)
    return (grid[left], grid[left_raw], grid[right], *best, *best_all), threshold
