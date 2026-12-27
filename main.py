#!/usr/bin/env python3
"""Exact minimum set cover.

Angle: shrink the instance before searching.  An element is redundant
when every subset covering some other element also covers it, so it can
be deleted; subsets contained in another subset can be deleted too.
Iterating both deletions often cuts the universe a lot.  The surviving
elements are renumbered rarest-first, which makes the lowest set bit of
any residual mask simultaneously the best branching element and the
greedy packing order.  Optimality is then proved by a budgeted
decision search ("coverable in K subsets?") pruned by a dual-ascent
weight bound, a packing bound, and a memo of failed residuals.
"""
import sys
from random import Random

sys.setrecursionlimit(10000)
try:
    popcnt = int.bit_count
except AttributeError:  # very old Python
    def popcnt(x):
        return bin(x).count("1")


def reduce_instance(U, masks):
    """Iterate redundant-element and dominated-subset deletion."""
    while True:
        # dedupe, drop empty, drop dominated subsets
        masks = sorted(set(m for m in masks if m), key=lambda m: -popcnt(m))
        kept = []
        for m in masks:
            for k in kept:
                if m | k == k:
                    break
            else:
                kept.append(m)
        masks = kept
        if not masks:
            return U, masks
        # covermask[e] = bitmask of subsets containing e
        covermask = [0] * U
        for i, m in enumerate(masks):
            mm = m
            while mm:
                b = mm & -mm
                covermask[b.bit_length() - 1] |= 1 << i
                mm ^= b
        # e is redundant if some f is covered only by subsets that also
        # cover e (strictly, or f is the first of an equal class)
        redundant = 0
        for e in range(U):
            ce = covermask[e]
            for f in range(U):
                if f == e:
                    continue
                cf = covermask[f]
                if cf & ~ce == 0 and (cf != ce or f < e):
                    redundant |= 1 << e
                    break
        if not redundant:
            return U, masks
        # delete redundant elements and renumber the survivors
        remap = {}
        new_u = 0
        for e in range(U):
            if not (redundant >> e) & 1:
                remap[e] = new_u
                new_u += 1
        new_masks = []
        for m in masks:
            nm = 0
            mm = m
            while mm:
                b = mm & -mm
                e = b.bit_length() - 1
                if e in remap:
                    nm |= 1 << remap[e]
                mm ^= b
            new_masks.append(nm)
        U, masks = new_u, new_masks


def greedy_ub(U, masks, weights):
    """Best incumbent from plain, weighted and seeded randomised greedy."""
    full = (1 << U) - 1
    best = U + 1

    def run(score):
        unc = full
        chosen = 0
        while unc:
            pick, pick_key = 0, -1.0
            for m in masks:
                g = m & unc
                if g:
                    key = score(g)
                    if key > pick_key:
                        pick, pick_key = m, key
            unc &= ~pick
            chosen += 1
            if chosen >= best:
                return best
        return chosen

    best = min(best, run(lambda g: popcnt(g)))
    if weights is not None:
        def wscore(g):
            s = 0.0
            while g:
                b = g & -g
                s += weights[b.bit_length() - 1]
                g ^= b
            return s
        best = min(best, run(wscore))
    # randomised greedy: sample among near-best gains, keep the best
    rng = Random(1234567 + U * 131 + len(masks))
    for _ in range(10):
        if best <= 1:
            break
        unc = full
        chosen = 0
        while unc and chosen < best:
            gains = []
            top = 0
            for m in masks:
                g = popcnt(m & unc)
                if g:
                    gains.append((g, m))
                    if g > top:
                        top = g
            near = [m for g, m in gains if g >= top - 1]
            unc &= ~near[rng.randrange(len(near))]
            chosen += 1
        if not unc and chosen < best:
            best = chosen
    return best


def dual_weights(U, masks, cover, order=None):
    """Dual ascent: weights w[e] >= 0 with sum of w over any subset <= 1,
    maximised greedily in the given element order.  Sum of w over a
    residual lower-bounds the subsets still needed."""
    cap = [1.0] * len(masks)
    w = [0.0] * U
    for e in (order if order is not None else range(U)):
        delta = min(cap[i] for i in cover[e])
        if delta > 0:
            w[e] = delta
            for i in cover[e]:
                cap[i] -= delta
    return w


def solve_masks(U, masks):
    U, masks = reduce_instance(U, masks)
    if U == 0:
        return 0
    full = (1 << U) - 1
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    # renumber elements rarest-first so lsb = rarest uncovered element
    freq = [0] * U
    for m in masks:
        mm = m
        while mm:
            b = mm & -mm
            freq[b.bit_length() - 1] += 1
            mm ^= b
    order = sorted(range(U), key=lambda e: freq[e])
    if order != list(range(U)):
        remap = [0] * U
        for new, old in enumerate(order):
            remap[old] = new
        renumbered = []
        for m in masks:
            nm = 0
            mm = m
            while mm:
                b = mm & -mm
                nm |= 1 << remap[b.bit_length() - 1]
                mm ^= b
            renumbered.append(nm)
        masks = renumbered
    cover = [[] for _ in range(U)]      # element -> subset indices
    inc = [0] * U                       # element -> elements co-coverable
    for i, m in enumerate(masks):
        mm = m
        while mm:
            b = mm & -mm
            e = b.bit_length() - 1
            cover[e].append(i)
            inc[e] |= m
            mm ^= b
    # split into connected components and solve each on its own
    seen = 0
    components = []
    rest = full
    while rest:
        b = rest & -rest
        comp = 0
        stack = [b.bit_length() - 1]
        seen |= b
        while stack:
            e = stack.pop()
            comp |= 1 << e
            nxt = inc[e] & ~seen
            while nxt:
                bb = nxt & -nxt
                seen |= bb
                stack.append(bb.bit_length() - 1)
                nxt ^= bb
        components.append(comp)
        rest &= ~comp
    if len(components) > 1:
        total = 0
        for comp in components:
            elems = []
            mm = comp
            while mm:
                b = mm & -mm
                elems.append(b.bit_length() - 1)
                mm ^= b
            pos = {e: i for i, e in enumerate(elems)}
            sub = []
            for m in masks:
                if m & comp:
                    nm = 0
                    mm = m & comp
                    while mm:
                        b = mm & -mm
                        nm |= 1 << pos[b.bit_length() - 1]
                        mm ^= b
                    sub.append(nm)
            total += solve_masks(len(elems), sub)
        return total

    # two dual-ascent weight vectors from different element orders;
    # each gives a valid bound and together they prune more
    rng = Random(987654321 + U * 17 + len(masks))
    orders = [list(range(U))]
    for _ in range(5):
        o = list(range(U))
        rng.shuffle(o)
        orders.append(o)
    vecs = sorted((dual_weights(U, masks, cover, o) for o in orders),
                  key=sum, reverse=True)
    weights, weights2 = vecs[0], vecs[1]
    total_w, total_w2 = sum(weights), sum(weights2)
    max_size = max(popcnt(m) for m in masks)
    # packing lower bound at the root (rarest-first = lowest bit first)
    avail, packing = full, 0
    while avail:
        e = (avail & -avail).bit_length() - 1
        packing += 1
        avail &= ~inc[e]
    lower = max(packing, -(-U // max_size), int(max(total_w, total_w2) + 1 - 1e-9)
                if max(total_w, total_w2) > int(max(total_w, total_w2))
                else int(max(total_w, total_w2)))
    upper = greedy_ub(U, masks, weights)
    if upper <= lower:
        return upper

    cover_masks = [[masks[i] for i in cover[e]] for e in range(U)]
    failed = {}

    def dfs(unc, budget, wsum, wsum2):
        if not unc:
            return True
        if budget == 0:
            return False
        if wsum > budget + 1e-9 or wsum2 > budget + 1e-9:
            return False
        prev = failed.get(unc)
        if prev is not None and prev >= budget:
            return False
        if popcnt(unc) > budget * max_size:
            return False
        # packing bound, early exit
        avail = unc
        cnt = 0
        while avail:
            e = (avail & -avail).bit_length() - 1
            cnt += 1
            if cnt > budget:
                return False
            avail &= ~inc[e]
        e = (unc & -unc).bit_length() - 1  # rarest uncovered element
        cands = []
        for m in cover_masks[e]:
            g = m & unc
            cands.append((-popcnt(g), g, m))
        cands.sort()
        tried = []
        for _, g, m in cands:
            # skip a candidate whose new elements are contained in one
            # already tried at this node
            dominated = False
            for tg in tried:
                if g | tg == tg:
                    dominated = True
                    break
            if dominated:
                continue
            tried.append(g)
            gw = gw2 = 0.0
            gg = g
            while gg:
                b = gg & -gg
                ei = b.bit_length() - 1
                gw += weights[ei]
                gw2 += weights2[ei]
                gg ^= b
            if dfs(unc & ~m, budget - 1, wsum - gw, wsum2 - gw2):
                return True
        if prev is None or budget > prev:
            failed[unc] = budget
        return False

    for k in range(lower, upper):
        if dfs(full, k, total_w, total_w2):
            return k
    return upper


def main():
    data = list(map(int, sys.stdin.buffer.read().split()))
    if not data:
        return
    pos = 1
    t = data[0]
    out = []
    for _ in range(t):
        U, M = data[pos], data[pos + 1]
        pos += 2
        masks = []
        for _ in range(M):
            k = data[pos]
            pos += 1
            m = 0
            for _ in range(k):
                m |= 1 << data[pos]
                pos += 1
            masks.append(m)
        out.append(str(solve_masks(U, masks)))
    sys.stdout.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
