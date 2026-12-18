"""独立复核：列出 f_b 的所有循环（在给定素数范围内），并逐步用完整分解验证每条边。"""
import sys
from collections import Counter

from c233.core import LargestPrimeFactor, check_b, factorize, fixed_points, is_prime, step


def lpf_independent(n, rng_seed=777):
    import random
    if n < 2:
        raise ValueError
    fs = factorize(n, random.Random(rng_seed))
    prod = 1
    for f in fs:
        assert is_prime(f)
        prod *= f
    assert prod == n, (n, fs)
    return fs[-1], fs


def cycles_of(b, primes, lpf):
    seen = set()
    cycles = []
    for s in primes:
        if s in seen:
            continue
        path, pos, p = [], {}, s
        while p not in pos and p not in seen:
            pos[p] = len(path)
            path.append(p)
            p = lpf(step(b, p))
        if p in pos:
            cycles.append(path[pos[p]:])
        seen.update(path)
    return cycles


if __name__ == "__main__":
    b = int(sys.argv[1])
    limit = int(sys.argv[2]) if len(sys.argv) > 2 else 10**6
    lpf = LargestPrimeFactor(limit)
    primes = [p for p in range(2, limit + 1) if lpf.is_small_prime(p)]
    cys = cycles_of(b, primes, lpf)
    print(f"b={b}, 素数 p<={limit}，循环个数 = {len(cys)}")
    for i, c in enumerate(cys):
        print(f"循环 #{i}: 长度 {len(c)}, min {min(c)}, max {max(c)}")
        print("  ", c[:12], "...")
        # 逐步独立复核
        for q in c:
            nxt = step(b, q)
            lp, fs = lpf_independent(nxt)
            assert lp == lpf(nxt) == c[(c.index(q) + 1) % len(c)], (q, nxt)
    print("每条边已用独立完整分解复核：OK")
    print("不动点:", fixed_points(b, lpf))
