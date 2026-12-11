"""Exact 0/1 knapsack solver, optimized for the four guaranteed bounds.

Reads the sole /input/<id>.in file: first integer T, then per case
``N W`` followed by N ``weight value`` pairs.  Writes one line per case
to /output/<id>.out: the maximum total value within capacity W.
Weights are >= 1 (a defensive zero-weight path is included anyway),
values >= 0, N <= 20000, W <= 10**18.  Every case meets at least one
of: n*W <= 2e6, n*total_value <= 2e6, n <= 30, or everything fits
(n = usable items, weight <= W).

Method, chosen per case by estimated cost (all exact):
- Everything fits: answer is the total value (C-level sums).
- Pareto frontier of nondominated (weight, value) states, packed into
  single ints ``weight << vbits | value`` so the merge of the old
  frontier with the shifted frontier is one C-level sort.  This is
  by far the fastest path when the frontier stays small, which covers
  most random DP-bound and meet-in-the-middle-bound cases.
- If the frontier grows past the point where finishing it would cost
  more than restarting with another method, abort and restart with
  the cheapest alternative:
  * SWAR DP over capacities or over values: the whole DP array is
    packed into one big integer with a guard bit per field, so one
    item update is a shift, an add and a branchless elementwise
    max/min, all in C.  Field width adapts to the value/weight bits.
  * Grouped DP over capacities when many items share a weight
    (e.g. N=20000, W=60): per weight keep the best values, prefix
    sums give the value of taking k of them, one bounded transition.
  * Meet in the middle (n <= 32) for the correlated cases where the
    Pareto frontier explodes: enumerate both halves by repeated
    doubling with map(int.__add__), prune each to its frontier,
    combine with bisect.
- Tiny cases use a plain list-comprehension DP over capacities.

Parsing is bytes.split() + map(int, ...) with stride slices per case.
Standard library only, no network.
"""

import os
from bisect import bisect_right


def _dp_capacity(items, cap):
    """Plain DP over capacities; best for tiny cases."""
    dp = [0] * (cap + 1)
    for w, v in items:
        dp[w:] = [a if a >= b + v else b + v
                  for a, b in zip(dp[w:], dp)]
    return dp[-1]


def _grouped_capacity(items, cap, groups):
    """Bounded DP over capacities, one transition per distinct weight.

    groups maps weight -> list of values.  Taking k items of one weight
    is best done with the k largest values, so prefix sums of the
    descending values give every k's value exactly.
    """
    dp = [0] * (cap + 1)
    for w, values in groups.items():
        values.sort(reverse=True)
        kmax = cap // w
        if len(values) > kmax:
            del values[kmax:]
        old = dp
        dp = old[:]
        pref = 0
        for k, v in enumerate(values, 1):
            pref += v
            shift = k * w
            dp[shift:] = [a if a >= b + pref else b + pref
                          for a, b in zip(dp[shift:], old)]
    return dp[-1]


def _swar_capacity(items, cap, total_value):
    """DP over capacities packed into one big integer (SWAR).

    Field width F (multiple of 8) leaves a guard bit above every
    value: values stay below 2**(F-1), so adding v to every field at
    once never carries into the next field, and the guard bit of
    (dp | H) - shifted tells per field whether dp >= shifted.
    """
    bits = total_value.bit_length()
    width = (bits + 8) // 8 * 8
    fields = cap + 1
    repunit = ((1 << (width * fields)) - 1) // ((1 << width) - 1)
    high = repunit << (width - 1)
    full = (1 << (width * fields)) - 1
    dp = 0
    for w, v in items:
        shifted = (dp + v * repunit) << (width * w)
        ge = ((dp | high) - shifted) & high
        mask = ge - (ge >> (width - 1))
        dp = (shifted ^ ((dp ^ shifted) & mask)) & full
    return dp >> (width * cap)


def _swar_value(items, cap, total_value, max_weight):
    """DP over values packed into one big integer (SWAR).

    dp[x] = minimum weight achieving value x, capped at cap + 1.
    Field width covers cap + 1 + max_weight so the per-item add
    never carries into the next field.
    """
    bits = (cap + 1 + max_weight).bit_length()
    width = (bits + 8) // 8 * 8
    fields = total_value + 1
    repunit = ((1 << (width * fields)) - 1) // ((1 << width) - 1)
    high = repunit << (width - 1)
    full = (1 << (width * fields)) - 1
    inf = cap + 1
    dp = inf * repunit - inf  # field 0 is 0, the rest are inf
    low_inf = {}
    for w, v in items:
        # Fields below v have no predecessor: fill them with inf so
        # the elementwise min keeps the old dp there.
        fill = low_inf.get(v)
        if fill is None:
            fill = inf * (((1 << (width * v)) - 1) // ((1 << width) - 1))
            low_inf[v] = fill
        shifted = ((dp + w * repunit) << (width * v)) | fill
        ge = ((shifted | high) - dp) & high  # shifted >= dp per field
        mask = ge - (ge >> (width - 1))
        dp = (shifted ^ ((dp ^ shifted) & mask)) & full
    raw = dp.to_bytes(width // 8 * fields, "little")
    step = width // 8
    for x in range(total_value, 0, -1):
        if int.from_bytes(raw[x * step:(x + 1) * step], "little") <= cap:
            return x
    return 0


def _frontier(half, cap, vbits):
    """Pareto frontier of one half's subsets, as parallel weight/value
    lists sorted by weight with strictly increasing values."""
    ws = [0]
    vs = [0]
    for w, v in half:
        ws = ws + list(map(w.__add__, ws))
        vs = vs + list(map(v.__add__, vs))
    mask = (1 << vbits) - 1
    packed = sorted((w << vbits) | v for w, v in zip(ws, vs) if w <= cap)
    pw = []
    pv = []
    best = -1
    for p in packed:
        v = p & mask
        if v > best:
            best = v
            pw.append(p >> vbits)
            pv.append(v)
    return pw, pv


def _meet_in_middle(items, cap, total_value):
    vbits = total_value.bit_length()
    half = len(items) // 2
    pw, pv = _frontier(items[half:], cap, vbits)
    qw, qv = _frontier(items[:half], cap, vbits)
    best = 0
    for w, v in zip(qw, qv):
        cand = v + pv[bisect_right(pw, cap - w) - 1]
        if cand > best:
            best = cand
    return best


def _solve_case(items, cap, total_weight, total_value):
    """items: usable (weight, value) pairs, weight <= cap, value > 0,
    total_weight > cap (the all-fit case is handled by the caller)."""
    n = len(items)
    if n == 1:
        return items[0][1]

    # Cost estimates in rough nanoseconds, calibrated locally:
    # Pareto ~300ns per state-item, SWAR ~7ns per packed byte-item,
    # meet-in-the-middle ~2600ns per enumerated subset.
    cap_width = (total_value.bit_length() + 8) // 8 * 8
    max_weight = max(w for w, _ in items)
    val_width = ((cap + 1 + max_weight).bit_length() + 8) // 8 * 8
    swar_cap_cost = n * (cap + 1) * cap_width // 8 * 7
    swar_val_cost = n * (total_value + 1) * val_width // 8 * 7
    if swar_cap_cost <= swar_val_cost:
        alt_cost, alt = swar_cap_cost, "cap"
    else:
        alt_cost, alt = swar_val_cost, "val"
    if n <= 32:
        mitm_cost = (1 << ((n + 1) // 2)) * 2600
        if mitm_cost < alt_cost:
            alt_cost, alt = mitm_cost, "mitm"

    # Grouped capacity DP wins when weights repeat a lot (N=20000,
    # W=60): estimate its comprehension cells before building groups.
    groups = None
    if n > 4 * (cap + 1) and cap <= 100000:
        groups = {}
        for w, v in items:
            groups.setdefault(w, []).append(v)
        cells = cap * sum(min(len(vs), cap // w) for w, vs in groups.items())
        if cells * 120 < alt_cost and cells * 120 < n * 15000:
            return _grouped_capacity(items, cap, groups)
        groups = None

    if n * cap <= 3000:
        return _dp_capacity(items, cap)
    if alt_cost < n * 15000:
        # Alternative is so cheap the frontier cannot beat it.
        if alt == "cap":
            return _swar_capacity(items, cap, total_value)
        if alt == "val":
            return _swar_value(items, cap, total_value,
                               max_weight)
        return _meet_in_middle(items, cap, total_value)

    # Pareto frontier, aborting to the alternative if it explodes.
    vbits = total_value.bit_length()
    mask = (1 << vbits) - 1
    states = [0]
    for i, (w, v) in enumerate(items):
        limit = (cap - w + 1) << vbits
        delta = (w << vbits) | v
        merged = states + [p + delta for p in states if p < limit]
        merged.sort()
        out = []
        append = out.append
        best = -1
        for p in merged:
            pv = p & mask
            if pv > best:
                best = pv
                append(p)
        states = out
        remaining = n - i - 1
        if remaining and len(states) * remaining * 300 > alt_cost:
            if alt == "cap":
                return _swar_capacity(items, cap, total_value)
            if alt == "val":
                return _swar_value(items, cap, total_value,
                                   max_weight)
            return _meet_in_middle(items, cap, total_value)
    return states[-1] & mask


def solve_bytes(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    answers = []
    idx = 1
    for _ in range(nums[0]):
        n, cap = nums[idx], nums[idx + 1]
        idx += 2
        if n == 0:
            answers.append("0")
            continue
        ws = nums[idx:idx + 2 * n:2]
        vs = nums[idx + 1:idx + 2 * n:2]
        idx += 2 * n
        if sum(ws) <= cap:
            answers.append(str(sum(vs)))
            continue
        base = 0
        if 0 in ws:  # defensive: kit guarantees weight >= 1
            kept = []
            for w, v in zip(ws, vs):
                if w == 0:
                    base += v
                elif w <= cap and v:
                    kept.append((w, v))
            items = kept
        else:
            items = [(w, v) for w, v in zip(ws, vs) if w <= cap and v]
        if not items:
            answers.append(str(base))
            continue
        _ws, _vs = zip(*items)
        total_weight = sum(_ws)
        total_value = sum(_vs)
        if total_weight <= cap:
            answers.append(str(base + total_value))
        else:
            answers.append(str(base + _solve_case(
                items, cap, total_weight, total_value)))
    return "\n".join(answers) + "\n"


def main():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as f:
        data = f.read()
    out_id = name[:-3] if name.endswith(".in") else name
    with open("/output/" + out_id + ".out", "w") as f:
        f.write(solve_bytes(data))


if __name__ == "__main__":
    main()
