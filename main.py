# Exact 0/1 knapsack solver, tuned for least CPU time.
# Reads the single batch file in /input/<id>.in, writes /output/<id>.out.
# Per case: an all-fit shortcut; item compression (best floor(W/w) per
# weight, binary splitting of duplicates); reduced-cost fixing against the
# fractional-knapsack bound, which fixes most items in or out and leaves a
# small core; then branch-and-bound on the core with a node budget, and a
# guaranteed fallback (capacity DP, value DP, or meet-in-the-middle)
# chosen by estimated cost if the budget runs out.
# Python 3.13, standard library only. Deterministic: no clock, no randomness.
import os
from bisect import bisect_right
from itertools import accumulate


def dp_cap(pairs, W):
    # pairs: (weight, value) sorted by weight ascending. dp[c] = best value
    # with total weight exactly c (very negative sentinel = unreachable).
    # Updates run as list comprehensions over slices, only up to the total
    # weight reachable so far.
    NEG = -(1 << 62)
    dp = [NEG] * (W + 1)
    dp[0] = 0
    cur = 0
    for w, v in pairs:
        if cur >= W:
            dp[w:] = [a if a >= (t := x + v) else t
                      for a, x in zip(dp[w:], dp[:-w])]
        else:
            hi = cur + w
            if hi > W:
                hi = W
            dp[w:hi + 1] = [a if a >= (t := x + v) else t
                            for a, x in zip(dp[w:hi + 1], dp[:hi - w + 1])]
            cur = hi
    return max(dp)


def dp_val(pairs, W, total_v):
    # pairs: (value, weight) sorted by value ascending. dp[x] = least weight
    # achieving value exactly x (W + 1 = unreachable / too heavy).
    INF = W + 1
    dp = [INF] * (total_v + 1)
    dp[0] = 0
    cur = 0
    for v, w in pairs:
        if cur >= total_v:
            dp[v:] = [a if a <= (t := x + w) else t
                      for a, x in zip(dp[v:], dp[:-v])]
        else:
            hi = cur + v
            if hi > total_v:
                hi = total_v
            dp[v:hi + 1] = [a if a <= (t := x + w) else t
                            for a, x in zip(dp[v:hi + 1], dp[:hi - v + 1])]
            cur = hi
    # Largest x with dp[x] <= W: suffix minima are nondecreasing, so bisect.
    suf = list(accumulate(dp[::-1], min))[::-1]
    return bisect_right(suf, W) - 1


def mitm(pairs, W):
    # Meet in the middle. Subsets are packed into single ints (weight in the
    # high bits, value in the low 42) so enumeration is one add per subset.
    # The smaller half is enumerated, sorted and Pareto-pruned; every subset
    # of the other half then binary-searches its best partner.
    n = len(pairs)
    half = n // 2
    SHIFT = sum(v for w, v in pairs).bit_length() or 1
    MASK = (1 << SHIFT) - 1
    subs = [0]
    for w, v in pairs[:half]:
        delta = (w << SHIFT) | v
        lim = (W - w + 1) << SHIFT
        subs += [s + delta for s in subs if s < lim]
    subs.sort()
    ws = []
    vs = []
    best = -1
    wa = ws.append
    va = vs.append
    for s in subs:
        v = s & MASK
        if v > best:
            wa(s >> SHIFT)
            va(v)
            best = v
    subs = [0]
    for w, v in pairs[half:]:
        delta = (w << SHIFT) | v
        lim = (W - w + 1) << SHIFT
        subs += [s + delta for s in subs if s < lim]
    ans = 0
    br = bisect_right
    top = vs[-1]
    for s in subs:
        v = s & MASK
        if v + top <= ans:
            continue
        tot = v + vs[br(ws, W - (s >> SHIFT)) - 1]
        if tot > ans:
            ans = tot
    return ans


def frontier(pairs, W):
    # Sparse Pareto DP: fw/fv hold the nondominated (weight, value) pairs,
    # weights ascending, values strictly increasing. Last-resort exact
    # method for cases outside the stated bounds.
    fw = [0]
    fv = [0]
    for w, v in pairs:
        nf_w = []
        nf_v = []
        wa = nf_w.append
        va = nf_v.append
        i = 0
        j = 0
        F = len(fw)
        best = -1
        while True:
            have_a = i < F
            have_b = j < F and fw[j] + w <= W
            if have_b and (not have_a or fw[j] + w < fw[i]):
                cw = fw[j] + w
                cv = fv[j] + v
                j += 1
            elif have_a and (not have_b or fw[i] < fw[j] + w):
                cw = fw[i]
                cv = fv[i]
                i += 1
            elif have_a and have_b:  # equal weights: keep the larger value
                cw = fw[i]
                a_v = fv[i]
                b_v = fv[j] + v
                cv = a_v if a_v >= b_v else b_v
                i += 1
                j += 1
            else:
                break
            if cv > best:
                wa(cw)
                va(cv)
                best = cv
        fw = nf_w
        fv = nf_v
    return fv[-1]


def density_sorted(pairs):
    # Exact density-descending order as parallel (weights, values) tuples.
    # A float-key sort does almost all of it; adjacent inversions left by
    # float rounding are fixed with exact cross-multiplication, with an
    # exact comparison sort as the fallback if a few passes do not settle.
    items = sorted(pairs, key=lambda p: p[1] / p[0], reverse=True)
    n = len(items)
    for _ in range(6):
        swapped = False
        for i in range(n - 1):
            a = items[i]
            b = items[i + 1]
            if a[1] * b[0] < b[1] * a[0]:
                items[i] = b
                items[i + 1] = a
                swapped = True
        if not swapped:
            break
    else:
        from functools import cmp_to_key

        def cmp(a, b):
            d = b[1] * a[0] - a[1] * b[0]
            return -1 if d < 0 else (1 if d > 0 else 0)

        items.sort(key=cmp_to_key(cmp))
    return zip(*items)


def incumbent(iw, iv, pw, pv, W):
    # A strong feasible value: density greedy, the best single item, and
    # the LP prefix plus the best single later item that fits the remainder.
    n = len(iw)
    cap = W
    best = 0
    max_v = 0
    for i in range(n):
        w = iw[i]
        v = iv[i]
        if w <= W and v > max_v:
            max_v = v
        if w <= cap:
            cap -= w
            best += v
    if max_v > best:
        best = max_v
    k = bisect_right(pw, W, 0, n + 1) - 1
    if k < n:
        rem = W - pw[k]
        extra = 0
        for i in range(k + 1, n):
            if iw[i] <= rem and iv[i] > extra:
                extra = iv[i]
        cand = pv[k] + extra
        if cand > best:
            best = cand
    return best, k


def core_reduce(iw, iv, W):
    # Reduced-cost fixing: with U the fractional-knapsack bound, L the
    # incumbent, and lambda the break item's density, an item whose LP
    # penalty for being forced the other way exceeds U - L is on the same
    # side in every optimal solution. Returns (fixed value, remaining
    # capacity, core weights, core values) with the core still in density
    # order. All comparisons are exact integer arithmetic.
    n = len(iw)
    pw = [0] + list(accumulate(iw))
    pv = [0] + list(accumulate(iv))
    L, k = incumbent(iw, iv, pw, pv, W)
    if k >= n:
        return pv[n], 0, (), ()
    wb = iw[k]
    vb = iv[k]
    gap = (pv[k] - L) * wb + (W - pw[k]) * vb  # (U - L) * wb, >= 0
    fixed_v = 0
    fixed_w = 0
    cw = []
    cv = []
    cwa = cw.append
    cva = cv.append
    for i in range(k):
        if iv[i] * wb - iw[i] * vb > gap:
            fixed_v += iv[i]
            fixed_w += iw[i]
        else:
            cwa(iw[i])
            cva(iv[i])
    cwa(wb)
    cva(vb)
    for i in range(k + 1, n):
        if iw[i] * vb - iv[i] * wb <= gap:
            cwa(iw[i])
            cva(iv[i])
    return fixed_v, W - fixed_w, cw, cv


def bnb(iw, iv, W, budget):
    # Branch and bound over density-sorted items with the fractional bound
    # (floored, so still a valid upper bound for integer optima). Returns
    # the optimum, or -1 if the node budget runs out.
    n = len(iw)
    pw = [0] + list(accumulate(iw))
    pv = [0] + list(accumulate(iv))
    best, k = incumbent(iw, iv, pw, pv, W)
    if k >= n:
        return best
    bound = pv[k] + (W - pw[k]) * iv[k] // iw[k]
    if bound <= best:
        return best
    br = bisect_right
    si = [0]
    sc = [W]
    sv = [0]
    nodes = 0
    while si:
        i = si.pop()
        cap = sc.pop()
        val = sv.pop()
        nodes += 1
        if nodes > budget:
            return -1
        if val > best:
            best = val
        if i >= n:
            continue
        pwi = pw[i]
        k = br(pw, pwi + cap, i, n + 1) - 1
        bound = val + pv[k] - pv[i]
        if k < n:
            bound += (cap - (pw[k] - pwi)) * iv[k] // iw[k]
        if bound <= best:
            continue
        w = iw[i]
        si.append(i + 1)
        sc.append(cap)
        sv.append(val)
        if w <= cap:
            si.append(i + 1)
            sc.append(cap - w)
            sv.append(val + iv[i])
    return best


def compress(ws, vs, W):
    # Keep, per weight, only the best floor(W / w) values (more of that
    # weight can never fit), then binary-split runs of identical items.
    # Returns (pairs sorted by weight, total value, total weight).
    pairs = list(zip(ws, vs))
    pairs.sort()
    out = []
    oa = out.append
    i = 0
    n = len(pairs)
    total_v = 0
    total_w = 0
    while i < n:
        w = pairs[i][0]
        j = i + 1
        while j < n and pairs[j][0] == w:
            j += 1
        keep = W // w
        start = j - keep
        if start < i:
            start = i
        k = start
        while k < j:
            v = pairs[k][1]
            m = k + 1
            while m < j and pairs[m][1] == v:
                m += 1
            c = m - k
            t = 1
            while c:
                take = t if t < c else c
                oa((take * w, take * v))
                total_w += take * w
                total_v += take * v
                c -= take
                t <<= 1
            k = m
        i = j
    out.sort()
    return out, total_v, total_w


def solve(ws, vs, W, sum_v):
    n = len(ws)
    if n == 1:
        return vs[0]
    if n > 34:
        pairs, total_v, total_w = compress(ws, vs, W)
        if total_w <= W:
            return total_v
    else:
        pairs = list(zip(ws, vs))
    iw, iv = density_sorted(pairs)
    fixed_v, W2, cw, cv = core_reduce(iw, iv, W)
    if cw:
        kept = [(w, v) for w, v in zip(cw, cv) if w <= W2]
        if not kept:
            return fixed_v
        cw, cv = zip(*kept)
    if not cw:
        return fixed_v
    core_w = sum(cw)
    core_v = sum(cv)
    if core_w <= W2:
        return fixed_v + core_v
    n = len(cw)
    est_cap = n * W2
    est_val = n * core_v
    est_mitm = (1 << (n // 2)) * 36 if n <= 34 else None
    est_fb = est_cap if est_cap < est_val else est_val
    if est_mitm is not None and est_mitm < est_fb:
        est_fb = est_mitm
    budget = est_fb // 60
    if budget < 3000:
        budget = 3000
    elif budget > 60000:
        budget = 60000
    ans = bnb(cw, cv, W2, budget)
    if ans >= 0:
        return fixed_v + ans
    core_pairs = list(zip(cw, cv))
    cap_ok = W2 <= 4000000
    val_ok = core_v <= 4000000
    if n <= 34 and (not cap_ok and not val_ok
                    or est_mitm <= est_cap and est_mitm <= est_val):
        return fixed_v + mitm(core_pairs, W2)
    if cap_ok and (not val_ok or est_cap <= est_val):
        core_pairs.sort()
        return fixed_v + dp_cap(core_pairs, W2)
    if val_ok:
        vpairs = [(v, w) for w, v in core_pairs]
        vpairs.sort()
        return fixed_v + dp_val(vpairs, W2, core_v)
    if n <= 34:
        return fixed_v + mitm(core_pairs, W2)
    return fixed_v + frontier(core_pairs, W2)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    out = []
    oa = out.append
    idx = 1
    for _ in range(nums[0]):
        N = nums[idx]
        W = nums[idx + 1]
        idx += 2
        if N == 0 or W == 0:
            idx += 2 * N
            oa(0)
            continue
        ws = []
        vs = []
        wa = ws.append
        va = vs.append
        sum_w = 0
        sum_v = 0
        end = idx + 2 * N
        while idx < end:
            w = nums[idx]
            v = nums[idx + 1]
            idx += 2
            if v and w <= W:
                wa(w)
                va(v)
                sum_w += w
                sum_v += v
        if not ws:
            oa(0)
        elif sum_w <= W:
            oa(sum_v)
        else:
            oa(solve(ws, vs, W, sum_v))
    stem = name[:-3] if name.endswith(".in") else name
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, stem + ".out"), "w") as fh:
        fh.write("\n".join(map(str, out)) + "\n")


main()
