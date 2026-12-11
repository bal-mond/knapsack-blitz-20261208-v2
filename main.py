"""0/1 Knapsack Blitz: fastest exact solver, v2.

Reads a batch of cases from /input/<id>.in, writes one answer line per case
to /output/<id>.out. Python 3.13, standard library only, no network.

Per case the cheapest exact method is picked:
  * every usable item fits            -> their total value (a plain sum)
  * n * W small                       -> DP over capacities
  * n * total value small             -> DP over values
  * n <= 30                           -> meet in the middle
  * otherwise (never per the rules)   -> Pareto-frontier DP fallback

Speed ideas, all measured against v1 on the same inputs:
  * Whole-file byte read + one split; per case the weights and values are
    taken as strided slices of the flat number list, so the all-fit test
    (two C-level sums) answers the big all-fit batches without any
    per-item Python loop at all.
  * DP over capacities / values updates one row per item as a list
    comprehension (C-speed zip + slice assignment) once the table is
    large, and as a tight backward loop while it is small; both are
    capped at the cumulative weight/value so far, and the tail past the
    cap is filled with one C-level slice assignment. Items are sorted
    ascending first, which keeps the cumulative cap small for longer.
  * When there are far more items than the capacity allows (n >> W),
    items of equal weight are pruned to the best floor(W/w) of them:
    a solution can never take more of one weight, and among equal
    weights only the highest values can be in an optimal solution.
    This turns the N=20,000 / W=60 shape from ~1.2M cell updates
    into a few hundred items.
  * Meet in the middle Pareto-prunes the subset list after every item,
    which keeps the random n=26..30 shapes near-instant; the correlated
    shape (almost every subset Pareto-optimal) falls back to the plain
    enumeration cost, still well inside its cap.
"""

import os
import sys
from bisect import bisect_right
from operator import itemgetter

INF = 1 << 62
_get0 = itemgetter(0)
_get1 = itemgetter(1)


def _pareto(subs):
    """Keep the Pareto-optimal (weight, value) pairs: sort by weight and
    drop every pair some lighter-or-equal pair beats on value."""
    subs.sort()
    out = []
    best = -1
    for w, v in subs:
        if v > best:
            best = v
            out.append((w, v))
    return out


def _dp_cap(items, W):
    """DP over capacities; dp[c] = best value with capacity at most c.

    `items` must be sorted by weight ascending. The running cap `hi` is
    the total weight of the items seen so far (clamped to W): capacities
    above it all hold the same best value, filled in one slice assignment.
    """
    dp = [0] * (W + 1)
    if W <= 120:
        hi = 0
        for w, v in items:
            hn = hi + w
            if hn > W:
                hn = W
            tail = dp[hi] + v
            for c in range(hn, w - 1, -1):
                nv = dp[c - w] + v
                if nv > dp[c]:
                    dp[c] = nv
            if hn < W:
                dp[hn + 1:] = [tail] * (W - hn)
            hi = hn
        return dp[W]
    hi = 0
    for w, v in items:
        hn = hi + w
        if hn > W:
            hn = W
        tail = dp[hi] + v
        # Both slices are snapshots of the old row, so the in-place
        # assignment cannot count the item twice.
        dp[w:hn + 1] = [x if x >= (t := y + v) else t
                        for x, y in zip(dp[w:hn + 1], dp[:hn + 1 - w])]
        if hn < W:
            dp[hn + 1:] = [tail] * (W - hn)
        hi = hn
    return dp[W]


def _dp_val(items, W, sumV):
    """DP over values; dp[v] = least weight achieving value v.

    `items` must be sorted by value ascending, for the same cumulative-cap
    reason as _dp_cap. Values above the cumulative sum are unreachable
    and stay INF, so no tail fill is needed.
    """
    dp = [INF] * (sumV + 1)
    dp[0] = 0
    if sumV <= 200:
        hi = 0
        for w, v in items:
            hn = hi + v
            for c in range(hn, v - 1, -1):
                nv = dp[c - v] + w
                if nv < dp[c]:
                    dp[c] = nv
            hi = hn
    else:
        hi = 0
        for w, v in items:
            hn = hi + v
            dp[v:hn + 1] = [x if x <= (t := y + w) else t
                            for x, y in zip(dp[v:hn + 1], dp[:hn + 1 - v])]
            hi = hn
    for ans in range(sumV, -1, -1):
        if dp[ans] <= W:
            return ans
    return 0


def _prune_weights(items, W):
    """Keep, per distinct weight w, only the floor(W/w) highest values.

    Exact: a feasible set holds at most floor(W/w) items of weight w,
    and if it holds a lower-valued one while a higher-valued one of the
    same weight is left out, swapping improves it.
    """
    groups = {}
    for w, v in items:
        g = groups.get(w)
        if g is None:
            groups[w] = [v]
        else:
            g.append(v)
    kept = []
    add = kept.extend
    for w, vs in groups.items():
        k = W // w
        if len(vs) > k:
            vs.sort(reverse=True)
            vs = vs[:k]
        add((w, v) for v in vs)
    kept.sort()
    return kept


def _mitm_plain(items, W):
    """Meet in the middle, plain enumeration: enumerate each half with
    subset pruning at W, sort the second half once and Pareto-prune it,
    then bisect every first-half subset against it. Used for small n,
    where the halves are tiny and one sort beats pruning after every
    item."""
    h = len(items) // 2
    second = [(0, 0)]
    for w, v in items[h:]:
        second += [(sw + w, sv + v) for sw, sv in second if sw + w <= W]
    second = _pareto(second)
    bw = [w for w, v in second]
    bv = [v for w, v in second]
    first = [(0, 0)]
    for w, v in items[:h]:
        first += [(sw + w, sv + v) for sw, sv in first if sw + w <= W]
    ans = 0
    for w, v in first:
        j = bisect_right(bw, W - w) - 1
        if j >= 0:
            t = v + bv[j]
            if t > ans:
                ans = t
    return ans


def _mitm(items, W):
    """Meet in the middle. For small n the plain enumeration above is
    fastest; for larger n each half is Pareto-pruned after every item
    (a dominated subset can never belong to an optimal completion
    from the other half), which keeps the random n=26..30 shapes
    near-instant."""
    if len(items) <= 20:
        return _mitm_plain(items, W)
    h = len(items) // 2

    def enum(half):
        subs = [(0, 0)]
        for w, v in half:
            subs += [(sw + w, sv + v) for sw, sv in subs if sw + w <= W]
            subs = _pareto(subs)
        return subs

    second = enum(items[h:])
    bw = [w for w, v in second]
    bv = [v for w, v in second]
    ans = 0
    for w, v in enum(items[:h]):
        j = bisect_right(bw, W - w) - 1
        if j >= 0:
            t = v + bv[j]
            if t > ans:
                ans = t
    return ans


def _frontier(items, W):
    """Pareto-frontier DP. Always exact; last resort if no bound applies
    (the rules say this never happens)."""
    front = [(0, 0)]
    for w, v in items:
        add = [(pw + w, pv + v) for pw, pv in front if pw + w <= W]
        if add:
            front = _pareto(front + add)
    return front[-1][1] if front else 0


def _solve(items, W):
    """Pick the cheapest exact method for one case. `items` holds the
    usable items only (weight <= W, value > 0). Every case meets at
    least one of the four bounds.

    The value total is computed lazily: it is only needed to choose
    between the two DP tables (and only when W is small enough for
    the values table to plausibly win) and in the large-W branches;
    small cases that take the capacities DP never pay for it.
    """
    n = len(items)
    if n == 0:
        return 0
    cw = n * W
    if cw <= 2000000:
        best = 0
        best_cost = cw
        if n <= 20:
            # Plain meet in the middle is cheap for tiny halves; only
            # consider it where its subset count is small.
            m = (1 << (n // 2 + 1)) * 2
            if m < best_cost:
                best = 2
                best_cost = m
        sum_v = None
        if best != 2 and W <= 2000:
            # DP over values can be far cheaper when the values are
            # small (sum_v < W); one C-level pass to find out.
            sum_v = sum(map(_get1, items))
            if n * sum_v < best_cost:
                best = 1
                best_cost = n * sum_v
        if best == 0:
            if n > 3 * W and W <= 5000:
                items = _prune_weights(items, W)
            else:
                items.sort()
            return _dp_cap(items, W)
        if best == 1:
            items.sort(key=_get1)
            return _dp_val(items, W, sum_v)
        return _mitm(items, W)
    sum_w = sum(map(_get0, items))
    sum_v = sum(map(_get1, items))
    if sum_w <= W:
        return sum_v
    best = -1
    best_cost = None
    if n * sum_v <= 2000000:
        best = 1
        best_cost = n * sum_v
    if n <= 30:
        # ~2**(n/2) subset enumerations per half, usually far fewer
        # after Pareto pruning; kept as a rough cost for the pick.
        m = 1 << (n // 2 + 1)
        if best_cost is None or m < best_cost:
            best = 2
            best_cost = m
    if best == 1:
        items.sort(key=_get1)
        return _dp_val(items, W, sum_v)
    if best == 2:
        return _mitm(items, W)
    return _frontier(items, W)


def main():
    argv = sys.argv
    if len(argv) >= 3:
        inpath, outpath = argv[1], argv[2]
    else:
        names = sorted(n for n in os.listdir('/input') if n.endswith('.in'))
        name = names[0]
        inpath = '/input/' + name
        outpath = '/output/' + name[:-3] + '.out'
        os.makedirs('/output', exist_ok=True)

    nums = list(map(int, open(inpath, 'rb').read().split()))
    if not nums:
        open(outpath, 'wb').close()
        return
    t = nums[0]
    i = 1
    out = []
    append_out = out.append
    for _ in range(t):
        n_in = nums[i]
        W = nums[i + 1]
        i += 2
        # Weights / values as strided slices: C-level, no per-item loop.
        ws = nums[i:i + 2 * n_in:2]
        vs = nums[i + 1:i + 2 * n_in:2]
        i += 2 * n_in
        if n_in >= 32 and sum(ws) <= W:
            # Every item fits (each weight <= the total <= W).
            append_out(str(sum(vs)))
            continue
        items = [(w, v) for w, v in zip(ws, vs) if w <= W and v]
        append_out(str(_solve(items, W)))

    with open(outpath, 'wb') as f:
        f.write(('\n'.join(out) + '\n').encode())


if __name__ == '__main__':
    main()
