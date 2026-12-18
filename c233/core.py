"""核心算法：筛法、素性判定、分解，以及素数上映射 f_b 的循环结构检查。"""

from __future__ import annotations

import random
from array import array
from math import gcd, isqrt

SMALL_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
# n < 2^64 时的确定性 Miller-Rabin 基
BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
# n >= 2^64 时：前 12 个素数 + 上组（启发式，非已证确定性）
BASES_BIG = SMALL_PRIMES + BASES_64

DEFAULT_SIEVE_LIMIT = 1_000_000
DEFAULT_TRIAL_LIMIT = 2000
DEFAULT_MAX_ITER = 10_000
DEFAULT_MAX_VALUE = 10**40
DEFAULT_STEP_CAPS = (2_000_000, 20_000_000, 200_000_000)
DEFAULT_ATTEMPTS = 30


class FactorFail(Exception):
    """Pollard-Rho 在给定尝试上限内未能分解。"""


# ---------------------------------------------------------------- 素数工具

def sieve(limit: int) -> bytearray:
    is_p = bytearray(b"\x01") * (limit + 1)
    is_p[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if is_p[i]:
            start = i * i
            count = (limit - start) // i + 1
            is_p[start:limit + 1:i] = b"\x00" * count
    return is_p


def largest_prime_factor_table(limit: int) -> array:
    lpf = array("I", [0]) * (limit + 1)
    is_p = sieve(limit)
    for p in range(2, limit + 1):
        if is_p[p]:
            for m in range(p, limit + 1, p):
                lpf[m] = p
    return lpf


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for p in SMALL_PRIMES:
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        s += 1
        d //= 2
    bases = BASES_64 if n < (1 << 64) else BASES_BIG
    for a in bases:
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


# ---------------------------------------------------------------- 分解

def pollard_rho_brent(n: int, rng: random.Random, attempts: int, step_cap: int) -> int:
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    if n % 5 == 0:
        return 5
    if n % 7 == 0:
        return 7

    for _ in range(attempts):
        y = rng.randrange(1, n - 1)
        c = rng.randrange(1, n - 1)
        m = 128
        g = 1
        r = 1
        q = 1
        steps = 0
        x = y
        ys = y

        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = (q * abs(x - y)) % n
                g = gcd(q, n)
                k += m
                steps += m
                if steps > step_cap:
                    break
            if steps > step_cap:
                break
            r <<= 1

        if g == n:
            while True:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
                if g > 1:
                    break
        if 1 < g < n:
            return g
    raise FactorFail(n)


def factorize(n: int, rng: random.Random, step_caps=DEFAULT_STEP_CAPS,
              attempts: int = DEFAULT_ATTEMPTS) -> list[int]:
    """完整分解，返回升序素因数列表；逐级放大步数上限后仍失败则抛 FactorFail。"""
    out: list[int] = []
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            out.append(m)
            continue
        d = None
        for cap in step_caps:
            try:
                d = pollard_rho_brent(m, rng, attempts, cap)
                break
            except FactorFail:
                continue
        if d is None:
            raise FactorFail(m)
        stack.append(d)
        stack.append(m // d)
    return sorted(out)


class LargestPrimeFactor:
    """lpf(n)：n <= limit 查表；否则小素数试除 + Miller-Rabin + Pollard-Rho，带缓存。"""

    def __init__(self, limit: int = DEFAULT_SIEVE_LIMIT,
                 trial_limit: int = DEFAULT_TRIAL_LIMIT, seed: int = 12345):
        self.limit = limit
        self.rng = random.Random(seed)
        self._lpf = largest_prime_factor_table(limit)
        self._small = [p for p in range(2, limit + 1)
                       if p <= trial_limit and self._lpf[p] == p]
        self._cache: dict[int, int] = {}

    def is_small_prime(self, n: int) -> bool:
        return 2 <= n <= self.limit and self._lpf[n] == n

    def __call__(self, n: int) -> int:
        if n <= self.limit:
            return self._lpf[n]
        if n in self._cache:
            return self._cache[n]

        x = n
        max_f = 1
        for p in self._small:
            if p * p > x:
                break
            if x % p == 0:
                max_f = max(max_f, p)
                while x % p == 0:
                    x //= p
        if x > 1:
            if x <= self.limit or is_prime(x):
                max_f = max(max_f, self._lpf[x] if x <= self.limit else x)
            else:
                max_f = max([max_f] + factorize(x, self.rng))

        self._cache[n] = max_f
        return max_f


# ---------------------------------------------------------------- 循环结构

def step(b: int, p: int) -> int:
    return b * p + (p % b)


def fixed_points(b: int, lpf: LargestPrimeFactor) -> list[int]:
    """素数 p 使 f_b(p) = p。p > b 时 0 < p mod b < b < p，不可能；p <= b 时
    f_b(p) = lpf((b+1)p) = max(p, lpf(b+1))。"""
    L = lpf(b + 1)
    return [p for p in range(max(2, L), b + 1) if lpf.is_small_prime(p)]


def check_b(b: int, primes: list[int], lpf: LargestPrimeFactor,
            max_iter: int = DEFAULT_MAX_ITER, max_value: int = DEFAULT_MAX_VALUE) -> dict:
    """从 primes 中每个素数出发迭代 f_b，判断是否全部汇入同一循环。

    返回 dict：status ∈ {ok, multiple_cycles, max_iter, max_value, factor_fail}。
    """
    memo: dict[int, int] = {}      # 素数 -> 循环编号
    cycles: list[list[int]] = []
    max_nxt = 0
    fail: dict = {}

    def finish(status: str, start_p: int, path: list[int], **extra) -> dict:
        return {"b": b, "status": status, "start": start_p, "tail": path[-10:],
                "max_transient": max_nxt, **extra}

    for start_p in primes:
        if start_p in memo:
            continue
        path: list[int] = []
        pos: dict[int, int] = {}
        p = start_p
        while True:
            if p in memo:
                cid = memo[p]
                break
            if p in pos:
                cid = len(cycles)
                cycles.append(path[pos[p]:])
                break
            if len(path) >= max_iter:
                return finish("max_iter", start_p, path)
            pos[p] = len(path)
            path.append(p)
            nxt = step(b, p)
            if nxt > max_nxt:
                max_nxt = nxt
            if nxt > max_value:
                return finish("max_value", start_p, path)
            try:
                p = lpf(nxt)
            except FactorFail as exc:
                fail.update(exc_value=str(exc.args[0]))
                return finish("factor_fail", start_p, path, **fail)
        for q in path:
            memo[q] = cid
        if len(cycles) > 1:
            return finish("multiple_cycles", start_p, path,
                          cycle_min=[min(c) for c in cycles])

    cycle = cycles[0]
    return {"b": b, "status": "ok", "cycle": cycle, "cycle_min": min(cycle),
            "cycle_max": max(cycle), "max_transient": max_nxt}


def apply_filters(b: int, lpf: LargestPrimeFactor) -> str | None:
    """返回跳过原因（None 表示不跳过）。两条筛选均已被定理覆盖（见 docs）。"""
    if lpf.is_small_prime(b):
        return "b_is_prime"
    if not is_prime(b + 1):
        return "b_plus_1_composite"
    return None
