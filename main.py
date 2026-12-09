import os

def cap_dp(pairs, W, sv):
    L = sv.bit_length() + 1
    ONES = ((1 << ((W + 1) * L)) - 1) // ((1 << L) - 1)
    H = ONES << (L - 1)
    LM = (1 << L) - 1
    MASK = (1 << ((W + 1) * L)) - 1
    dp = 0
    km = {}
    vm = {}
    for w, v in pairs:
        sh = w * L
        k = km.get(w)
        if k is None:
            k = km[w] = MASK ^ ((1 << sh) - 1)
        vo = vm.get(v)
        if vo is None:
            vo = vm[v] = v * ONES
        cand = ((dp << sh) + vo) & k
        m = ((((dp | H) - cand) & H) >> (L - 1)) * LM
        dp = cand ^ ((dp ^ cand) & m)
    return (dp >> (W * L)) & LM

def val_dp(pairs, W, sv, sw, mw):
    BIG = sw + 1
    L = (BIG + mw).bit_length() + 1
    ONES = ((1 << ((sv + 1) * L)) - 1) // ((1 << L) - 1)
    H = ONES << (L - 1)
    LM = (1 << L) - 1
    MASK = (1 << ((sv + 1) * L)) - 1
    BIGONES = BIG * ONES
    dp = BIGONES - BIG
    wm = {}
    for v, w in pairs:
        sh = v * L
        low = (1 << sh) - 1
        wo = wm.get(w)
        if wo is None:
            wo = wm[w] = w * ONES
        cand = (((dp << sh) + wo) & (MASK ^ low)) | (BIGONES & low)
        m = ((((cand | H) - dp) & H) >> (L - 1)) * LM
        dp = cand ^ ((dp ^ cand) & m)
    ge = (((W * ONES | H) - dp) & H)
    return (ge.bit_length() - L) // L

def mitm(pairs, W):
    pairs.sort(reverse=True)
    n = len(pairs)
    h = n // 2
    S = sum(v for _, v in pairs).bit_length() or 1
    M = (1 << S) - 1
    subs = [0]
    for w, v in pairs[:h]:
        d = (w << S) | v
        lim = (W - w + 1) << S
        subs += [s + d for s in subs if s < lim]
    subs.sort()
    ws = []
    vs = []
    best = -1
    wa = ws.append
    va = vs.append
    for s in subs:
        v = s & M
        if v > best:
            wa(s >> S)
            va(v)
            best = v
    subs = [0]
    for w, v in pairs[h:]:
        d = (w << S) | v
        lim = (W - w + 1) << S
        subs += [s + d for s in subs if s < lim]
    subs.sort()
    ans = 0
    top = vs[-1]
    j = len(ws) - 1
    for s in subs:
        wgt = s >> S
        while ws[j] > W - wgt:
            j -= 1
        v = s & M
        if v + top > ans:
            t = v + vs[j]
            if t > ans:
                ans = t
    return ans

def compress(pairs, W):
    if W <= 100000:
        buckets = {}
        used = []
        for w, v in pairs:
            b = buckets.get(w)
            if b is None:
                buckets[w] = [v]
                used.append(w)
            else:
                b.append(v)
        out = []
        oa = out.append
        tv = 0
        tw = 0
        for w in used:
            vs = buckets[w]
            vs.sort(reverse=True)
            keep = W // w
            if len(vs) > keep:
                vs = vs[:keep]
            k = 0
            m = len(vs)
            while k < m:
                v = vs[k]
                j = k + 1
                while j < m and vs[j] == v:
                    j += 1
                c = j - k
                t = 1
                while c:
                    take = t if t < c else c
                    oa((take * w, take * v))
                    tw += take * w
                    tv += take * v
                    c -= take
                    t <<= 1
                k = j
        return out, tv, tw
    pairs.sort()
    out = []
    oa = out.append
    i = 0
    n = len(pairs)
    tv = 0
    tw = 0
    while i < n:
        w = pairs[i][0]
        j = i + 1
        while j < n and pairs[j][0] == w:
            j += 1
        keep = W // w
        k = j - keep
        if k < i:
            k = i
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
                tw += take * w
                tv += take * v
                c -= take
                t <<= 1
            k = m
        i = j
    return out, tv, tw

def frontier(pairs, W):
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
            elif have_a and have_b:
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

def _direct(pairs, W, sv, sw, tc, tv, tm):
    if W > 4000000 and sv > 4000000 and len(pairs) > 40:
        return frontier(pairs, W)
    if tm <= tc and tm <= tv:
        return mitm(pairs, W)
    if tc <= tv:
        return cap_dp(pairs, W, sv)
    vp = [(v, w) for w, v in pairs]
    return val_dp(vp, W, sv, sw, max(w for w, _ in pairs))

def _ests(n, W, sv, sw):
    tc = n * (2.5 + W * (sv.bit_length() + 1) * 0.0002)
    tv = n * (2.5 + sv * (sw.bit_length() + 2) * 0.0002)
    tm = float(1 << (n // 2)) if n <= 40 else tc + tv + 1.0
    return tc, tv, tm

def solve(pairs, W):
    n = len(pairs)
    if n == 1:
        return pairs[0][1]
    if n > 34:
        pairs, sv, sw = compress(pairs, W)
        if sw <= W:
            return sv
        n = len(pairs)
        if n == 1:
            return pairs[0][1]
    else:
        sv = sum(v for _, v in pairs)
        sw = sum(w for w, _ in pairs)
    tc, tv, tm = _ests(n, W, sv, sw)
    best = tc if tc < tv else tv
    if tm < best:
        best = tm
    if best < 150.0:
        return _direct(pairs, W, sv, sw, tc, tv, tm)
    return _core_solve(pairs, W)

_BNB_SRC = """
from bisect import bisect_right as _br
from itertools import accumulate as _acc

def _incumbent(iw, iv, pw, pv, W):
    n = len(iw)
    cap = W
    best = 0
    max_v = 0
    for i in range(n):
        w = iw[i]
        v = iv[i]
        if v > max_v:
            max_v = v
        if w <= cap:
            cap -= w
            best += v
    if max_v > best:
        best = max_v
    k = _br(pw, W, 0, n + 1) - 1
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

def _core(iw, iv, W):
    n = len(iw)
    pw = [0] + list(_acc(iw))
    pv = [0] + list(_acc(iv))
    L, k = _incumbent(iw, iv, pw, pv, W)
    if k >= n:
        return pv[n], 0, (), (), 0
    wb = iw[k]
    vb = iv[k]
    gap = (pv[k] - L) * wb + (W - pw[k]) * vb
    fv = 0
    fw = 0
    cw = []
    cv = []
    cwa = cw.append
    cva = cv.append
    for i in range(k):
        if iv[i] * wb - iw[i] * vb > gap:
            fv += iv[i]
            fw += iw[i]
        else:
            cwa(iw[i])
            cva(iv[i])
    cwa(wb)
    cva(vb)
    for i in range(k + 1, n):
        if iw[i] * vb - iv[i] * wb <= gap:
            cwa(iw[i])
            cva(iv[i])
    return fv, W - fw, cw, cv, L - fv

def _bnb(iw, iv, W, budget, seed):
    n = len(iw)
    pw = [0] + list(_acc(iw))
    pv = [0] + list(_acc(iv))
    best, k = _incumbent(iw, iv, pw, pv, W)
    if seed > best:
        best = seed
    if k >= n:
        return pv[n]
    if pv[k] + (W - pw[k]) * iv[k] // iw[k] <= best:
        return best
    br = _br
    si = [0]
    sc = [W]
    svv = [0]
    sip = si.pop
    scp = sc.pop
    svp = svv.pop
    sia = si.append
    sca = sc.append
    sva = svv.append
    nodes = 0
    while si:
        i = sip()
        cap = scp()
        val = svp()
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
        sia(i + 1)
        sca(cap)
        sva(val)
        if w <= cap:
            sia(i + 1)
            sca(cap - w)
            sva(val + iv[i])
    return best

def _density(pairs):
    items = sorted(pairs, key=lambda p: p[1] / p[0], reverse=True)
    n = len(items)
    bad = [i for i in range(n - 1) if items[i][1] * items[i + 1][0] < items[i + 1][1] * items[i][0]]
    if bad:
        for _ in range(8):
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
            items.sort(key=cmp_to_key(lambda a, b: (b[1] * a[0] > a[1] * b[0]) - (b[1] * a[0] < a[1] * b[0])))
    return zip(*items)

def _core_solve(pairs, W):
    iw, iv = _density(pairs)
    fv, W2, cw, cv, seed = _core(iw, iv, W)
    if not cw:
        return fv
    kept = []
    cw2 = []
    cv2 = []
    csw = 0
    csv = 0
    for w, v in zip(cw, cv):
        if w <= W2:
            kept.append((w, v))
            cw2.append(w)
            cv2.append(v)
            csw += w
            csv += v
    if not kept:
        return fv
    cw, cv = cw2, cv2
    if csw <= W2:
        return fv + csv
    n = len(cw)
    tc, tv, tm = _ests(n, W2, csv, csw)
    best = tc if tc < tv else tv
    if tm < best:
        best = tm
    r = _bnb(cw, cv, W2, min(60000, max(3000, int(best * (1.5 if tm <= tc and tm <= tv else 0.5)))), seed if seed > 0 else 0)
    if r >= 0:
        return fv + r
    return fv + _direct(list(kept), W2, csv, csw, tc, tv, tm)
"""

def _core_solve(pairs, W):
    exec(_BNB_SRC, globals())
    return _core_solve(pairs, W)

def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for e in os.listdir(in_dir):
        if e.endswith(".in"):
            name = e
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
        end = idx + 2 * N
        if N == 0 or W == 0:
            idx = end
            oa(0)
            continue
        ws = nums[idx:end:2]
        vs = nums[idx + 1:end:2]
        idx = end
        pairs = [(w, v) for w, v in zip(ws, vs) if v and w <= W]
        if not pairs:
            oa(0)
            continue
        if len(pairs) == N:
            sw = sum(ws)
            sv = sum(vs)
        else:
            sw = sum(w for w, _ in pairs)
            sv = sum(v for _, v in pairs)
        oa(sv if sw <= W else solve(pairs, W))
    stem = name[:-3] if name.endswith(".in") else name
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, stem + ".out"), "w") as fh:
        fh.write("\n".join(map(str, out)) + "\n")

main()
