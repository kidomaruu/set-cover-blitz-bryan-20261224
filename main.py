"""Exact minimum set cover solver.

Per instance: dedupe and dominance-filter subsets, remap elements so the
rarest element is the lowest bit, get an upper bound from greedy plus a
rarity-weighted beam search, a lower bound from a packing bound and a
subset-size prefix bound, then prove optimality with an IDA* decision
search ("cover in <= K subsets?") branching on the rarest uncovered
element with gain filtering, candidate dominance filtering, a packing
bound at every node, and a transposition memo.
"""

import os
import sys

sys.setrecursionlimit(10000)


def _solve_one(universe_size, subsets):
    full0 = (1 << universe_size) - 1
    union = 0
    for s in subsets:
        union |= s
    if union != full0:
        return -1
    if full0 == 0:
        return 0

    # Dedupe, drop empties, remove subsets dominated by another subset.
    subs = list({s for s in subsets if s})
    subs = sorted(subs, key=int.bit_count, reverse=True)
    kept = []
    for s in subs:
        for t in kept:
            if s & ~t == 0:
                break
        else:
            kept.append(s)
    subs = kept

    # Element frequencies and conflict masks (elements sharing a subset).
    freq = {}
    conf = {}
    for s in subs:
        m = s
        while m:
            b = m & -m
            freq[b] = freq.get(b, 0) + 1
            conf[b] = conf.get(b, 0) | s
            m ^= b

    # Remap elements: rarest first, so the rarest uncovered element of any
    # mask is its lowest set bit.
    elems = sorted(freq, key=lambda b: (freq[b], conf[b].bit_count()))
    n = len(elems)
    remap = {b: i for i, b in enumerate(elems)}
    nsubs = []
    for s in subs:
        ns = 0
        m = s
        while m:
            b = m & -m
            ns |= 1 << remap[b]
            m ^= b
        nsubs.append(ns)
    subs = nsubs

    esubs = [[] for _ in range(n)]  # subsets covering each element
    conf = [0] * n
    fr = [0] * n
    for s in subs:
        m = s
        while m:
            b = m & -m
            e = b.bit_length() - 1
            esubs[e].append(s)
            fr[e] += 1
            conf[e] |= s
            m ^= b
    for e in range(n):
        esubs[e] = sorted(esubs[e], key=int.bit_count, reverse=True)
    confd = {1 << e: conf[e] for e in range(n)}
    full = (1 << n) - 1

    # Prefix sums of subset sizes, largest first: r subsets cover at most
    # pref[r] elements.
    pref = [0]
    for x in sorted((s.bit_count() for s in subs), reverse=True):
        pref.append(pref[-1] + x)

    # Lower bound: greedy packing (elements no two in one subset) in
    # rarest-first order, and the size-prefix bound.
    rem = full
    lb = 0
    while rem:
        b = rem & -rem
        lb += 1
        rem &= ~confd[b]
    i = 0
    while pref[i] < n:
        i += 1
    if i > lb:
        lb = i

    # Rarity weights: an uncovered rare element is expensive to leave for
    # later, so beam states are scored by weighted uncovered mass. Gains
    # are small masks, so a bit loop beats building lookup tables.
    wts = [100 // fr[e] for e in range(n)]

    def wsum(mask):
        total = 0
        while mask:
            b = mask & -mask
            total += wts[b.bit_length() - 1]
            mask ^= b
        return total

    # Upper bound: greedy by gain, rarity weight as tie-break.
    unc = full
    ub = 0
    while unc:
        best = 0
        bg = -1
        bw = -1
        for s in subs:
            g = s & unc
            gc = g.bit_count()
            if gc > bg or (gc == bg and gc > 0):
                gw = wsum(g)
                if gc > bg or gw > bw:
                    bg = gc
                    bw = gw
                    best = s
        unc &= ~best
        ub += 1
    if ub == lb:
        return ub

    # Beam search for a better upper bound, branching on the rarest
    # uncovered element, states scored by rarity-weighted uncovered mass.
    # Only an improvement over greedy matters, and a gap of one is settled
    # directly by the decision search below.
    if ub - lb >= 2:
        width = 16
        states = [(wsum(full), full)]
        depth = 0
        while depth < ub - 1:
            cand = {}
            for sc, unc in states:
                e = (unc & -unc).bit_length() - 1
                gains = [s & unc for s in esubs[e]]
                gains = sorted(gains, key=int.bit_count, reverse=True)
                keptg = []
                for g in gains:
                    for k in keptg:
                        if g & ~k == 0:
                            break
                    else:
                        keptg.append(g)
                        nu = unc & ~g
                        if nu not in cand:
                            cand[nu] = sc - wsum(g)
            depth += 1
            if 0 in cand:
                ub = depth
                break
            items = [(sc, unc) for unc, sc in cand.items()]
            items = sorted(items)
            states = items[:width]
        if ub == lb:
            return ub

    memo = {}

    def dfs(unc, r):
        if unc == 0:
            return True
        if r == 0:
            return False
        pc = unc.bit_count()
        if pc > pref[r]:
            return False
        if r == 1:
            e = (unc & -unc).bit_length() - 1
            for s in esubs[e]:
                if s & unc == unc:
                    return True
            return False
        # Packing bound: rarest-first maximal packing of uncovered elements.
        rem = unc
        cnt = 0
        while rem:
            b = rem & -rem
            cnt += 1
            if cnt > r:
                return False
            rem &= ~confd[b]
        seen = memo.get(unc)
        if seen is not None and seen >= r:
            return False
        # Branch on the rarest uncovered element. A candidate must gain at
        # least `need` new elements (the other r-1 subsets cover at most
        # pref[r-1]), and dominated gains are dropped.
        need = pc - pref[r - 1]
        e = (unc & -unc).bit_length() - 1
        gains = [s & unc for s in esubs[e]]
        gains = sorted(gains, key=int.bit_count, reverse=True)
        keptg = []
        for g in gains:
            if g.bit_count() < need:
                break
            for k in keptg:
                if g & ~k == 0:
                    break
            else:
                keptg.append(g)
        for g in keptg:
            if dfs(unc & ~g, r - 1):
                return True
        if memo.get(unc, -1) < r:
            memo[unc] = r
        return False

    for k in range(lb, ub):
        memo.clear()
        if dfs(full, k):
            return k
    return ub


def solve_bytes(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    t = nums[0]
    pos = 1
    out = []
    for _ in range(t):
        u = nums[pos]
        m = nums[pos + 1]
        pos += 2
        subsets = []
        for _ in range(m):
            k = nums[pos]
            pos += 1
            mask = 0
            for _ in range(k):
                mask |= 1 << nums[pos]
                pos += 1
            subsets.append(mask)
        out.append(str(_solve_one(u, subsets)))
    return ("\n".join(out) + "\n").encode()


def main():
    names = [name for name in os.listdir("/input")
             if os.path.isfile(os.path.join("/input", name))]
    name = names[0]
    with open(os.path.join("/input", name), "rb") as fh:
        data = fh.read()
    result = solve_bytes(data)
    stem = name.rsplit(".", 1)[0] if "." in name else name
    os.makedirs("/output", exist_ok=True)
    with open(os.path.join("/output", stem + ".out"), "wb") as fh:
        fh.write(result)


if __name__ == "__main__":
    main()
