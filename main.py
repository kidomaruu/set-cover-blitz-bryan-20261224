import os

# Exact minimum set cover.
#  - elements remapped rarest-first, so the lowest set bit of the remaining
#    mask is always a rarest uncovered element (branching / beam expansion)
#  - dominated sets dropped; elements that are always covered together with
#    a rarer element dropped; singleton-frequency elements forced
#  - incumbent from a width-32 beam search scored by remaining count plus
#    rare-element residue
#  - optimality proved by decision DFS at ub-1 with gain-prefix, static
#    packing and dynamic packing lower bounds plus failure memoisation


def solve_one(U, raw, freq):
    if 0 in freq:
        return -1
    order = sorted(range(U), key=freq.__getitem__)
    pos = [0] * U
    for i, e in enumerate(order):
        pos[e] = i
    P = [1 << pos[e] for e in range(U)]
    sets = []
    seen = set()
    for s in raw:
        t = 0
        m = s
        while m:
            b = m & -m
            t |= P[b.bit_length() - 1]
            m ^= b
        if t and t not in seen:
            seen.add(t)
            sets.append(t)
    sets.sort(key=int.bit_count, reverse=True)
    # drop dominated sets (subset of a kept set; a dominator must contain
    # the candidate's rarest element)
    kept = []
    by_rarest = [[] for _ in range(U)]
    for s in sets:
        r = (s & -s).bit_length() - 1
        dominated = False
        for k in by_rarest[r]:
            if s | k == k:
                dominated = True
                break
        if not dominated:
            kept.append(s)
            m = s
            while m:
                b = m & -m
                by_rarest[b.bit_length() - 1].append(s)
                m ^= b
    sets = kept
    cover = [[] for _ in range(U)]
    conflict = [0] * U
    for s in sets:
        m = s
        while m:
            b = m & -m
            e = b.bit_length() - 1
            cover[e].append(s)
            conflict[e] |= s
            m ^= b
    rem = (1 << U) - 1
    # element dominance: e2 is redundant if every set covering some e1 also
    # covers e2, i.e. e2 lies in the intersection of e1's sets.  Equal-cover
    # pairs keep the lower index so a representative always survives.
    inter = []
    for e in range(U):
        acc = rem
        for s in cover[e]:
            acc &= s
        inter.append(acc)
    for e1 in range(U):
        m = inter[e1] & ~(1 << e1)
        while m:
            b = m & -m
            e2 = b.bit_length() - 1
            m ^= b
            if e2 < e1 and (inter[e2] >> e1) & 1:
                continue
            rem &= ~b
    # forced sets from singleton-frequency elements
    forced = 0
    for e in range(U):
        if len(cover[e]) == 1 and (rem >> e) & 1:
            rem &= ~cover[e][0]
            forced += 1
    if not rem:
        return forced
    # gain-prefix bound data
    pref = [0]
    for s in sets:
        pref.append(pref[-1] + s.bit_count())
    pref += [10 ** 9] * (U + 2)
    # static packing bounds: greedy independent sets in the conflict graph
    deg = [c.bit_count() for c in conflict]
    packs = []
    for bo in (list(range(U)), sorted(range(U), key=deg.__getitem__)):
        for rot in range(0, U, max(1, U // 6)):
            seq = bo[rot:] + bo[:rot]
            avail = rem
            pack = 0
            for e in seq:
                if (avail >> e) & 1:
                    pack |= 1 << e
                    avail &= ~conflict[e]
                    if not avail:
                        break
            if pack not in packs:
                packs.append(pack)
    packs.sort(key=int.bit_count, reverse=True)
    packs = packs[:10]
    pc = rem.bit_count()
    lb = 0
    while pref[lb] < pc:
        lb += 1
    if packs and packs[0].bit_count() > lb:
        lb = packs[0].bit_count()

    # beam incumbent
    full = (1 << U) - 1
    states = [rem]
    ub = 0
    while states:
        ub += 1
        seen = set()
        children = []
        for mask in states:
            e = (mask & -mask).bit_length() - 1
            for s in cover[e]:
                child = mask & ~s
                if not child:
                    states = []
                    break
                if child not in seen:
                    seen.add(child)
                    score = child.bit_count() * 8 + (child & 65535).bit_count()
                    children.append((score << U) | child)
            else:
                continue
            break
        else:
            if len(children) > 32:
                children = sorted(children)[:32]
            states = [x & full for x in children]
    if ub <= lb:
        return forced + ub

    # decision DFS: is there a cover of rem with k sets?
    def prove(k):
        packs_by_r = [tuple(p for p in packs if p.bit_count() > r)
                      for r in range(k + 1)]
        failed = {}

        def dfs(rem, r, pc):
            if pc > pref[r]:
                return False
            for p in packs_by_r[r]:
                if (p & rem).bit_count() > r:
                    return False
            # dynamic packing bound, rarest-first greedy
            avail = rem
            cnt = 0
            while avail:
                e = (avail & -avail).bit_length() - 1
                cnt += 1
                if cnt > r:
                    break
                avail &= ~conflict[e]
            if cnt > r:
                failed[rem] = r
                return False
            prev = failed.get(rem)
            if prev is not None and prev >= r:
                return False
            e = (rem & -rem).bit_length() - 1
            if r == 1:
                for s in cover[e]:
                    if s & rem == rem:
                        return True
                failed[rem] = 1
                return False
            if r == 2:
                lim = pref[1]
                for s in cover[e]:
                    need = rem & ~s
                    if not need:
                        return True
                    if need.bit_count() > lim:
                        continue
                    e2 = (need & -need).bit_length() - 1
                    for t in cover[e2]:
                        if t & need == need:
                            return True
                failed[rem] = 2
                return False
            lim = pref[r - 1]
            for s in cover[e]:
                g = s & rem
                gc = g.bit_count()
                if gc == pc:
                    return True
                if pc - gc > lim:
                    continue
                if dfs(rem & ~g, r - 1, pc - gc):
                    return True
            prev = failed.get(rem)
            if prev is None or r > prev:
                failed[rem] = r
            return False

        return dfs(rem, k, pc)

    while ub > lb:
        if prove(ub - 1):
            ub -= 1
        else:
            break
    return forced + ub


def main():
    inp = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    outp = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(inp)[0]
    with open(os.path.join(inp, name), "rb") as f:
        data = list(map(int, f.read().split()))
    if not data:
        return
    t = data[0]
    idx = 1
    n = len(data)
    out = []
    cache = {}
    for _ in range(t):
        if idx >= n:
            break
        U = data[idx]
        M = data[idx + 1]
        idx += 2
        raw = []
        freq = [0] * U
        for _ in range(M):
            k = data[idx]
            idx += 1
            mask = 0
            for j in range(idx, idx + k):
                e = data[j]
                mask |= 1 << e
                freq[e] += 1
            idx += k
            raw.append(mask)
        key = (U, tuple(raw))
        ans = cache.get(key)
        if ans is None:
            ans = solve_one(U, raw, freq)
            cache[key] = ans
        out.append(str(ans))
    os.makedirs(outp, exist_ok=True)
    stem = name.rsplit(".", 1)[0] if "." in name else name
    with open(os.path.join(outp, stem + ".out"), "w") as f:
        f.write("\n".join(out) + ("\n" if out else ""))


if __name__ == "__main__":
    main()
