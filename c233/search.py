"""命令行入口：扫描 b，搜索 f_b 只有一个循环的 b；或验证结构定理。"""

from __future__ import annotations

import argparse
import json
import sys
import time

from .core import (LargestPrimeFactor, apply_filters, check_b, fixed_points, is_prime,
                   DEFAULT_MAX_ITER, DEFAULT_MAX_VALUE, DEFAULT_SIEVE_LIMIT)


def theorem_report(max_b: int, lpf: LargestPrimeFactor) -> dict:
    """验证：b+1 合数 => 至少两个不动点（b=2 亦然）；b+1 素数 => 无不动点。"""
    bad = []
    for b in range(2, max_b + 1):
        fps = fixed_points(b, lpf)
        if is_prime(b + 1):
            if fps:
                bad.append((b, fps))
        else:
            if len(fps) < 2:
                bad.append((b, fps))
    return {"max_b": max_b, "violations": bad}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="233 猜想推广基数版：搜索单一循环的 b")
    ap.add_argument("--max-b", type=int, default=3000)
    ap.add_argument("--quick-limit", type=int, default=10_000)
    ap.add_argument("--full-limit", type=int, default=1_000_000)
    ap.add_argument("--sieve-limit", type=int, default=DEFAULT_SIEVE_LIMIT)
    ap.add_argument("--max-iter", type=int, default=DEFAULT_MAX_ITER)
    ap.add_argument("--max-value", type=int, default=DEFAULT_MAX_VALUE)
    ap.add_argument("--seed", type=int, default=12345)
    ap.add_argument("--b", type=int, nargs="*", help="只检查这些 b（直接全量，不做筛选）")
    ap.add_argument("--no-filter", action="store_true", help="不跳过 b 为素数或 b+1 合数的 b")
    ap.add_argument("--check-theorem", type=int, metavar="N", help="对 2..N 验证结构定理后退出")
    ap.add_argument("--json", help="把结果写到该 JSON 文件")
    args = ap.parse_args(argv)

    t0 = time.time()
    lpf = LargestPrimeFactor(args.sieve_limit, seed=args.seed)

    if args.check_theorem:
        rep = theorem_report(args.check_theorem, lpf)
        print(json.dumps(rep, ensure_ascii=False, indent=2))
        return 0 if not rep["violations"] else 1

    primes_all = [p for p in range(2, args.sieve_limit + 1) if lpf.is_small_prime(p)]
    quick = [p for p in primes_all if p <= args.quick_limit]
    full = [p for p in primes_all if p <= args.full_limit]
    full_limit = args.full_limit

    passed, undecided, rejected, skipped = [], [], [], []
    targets = sorted(args.b) if args.b else range(2, args.max_b + 1)
    if args.b:
        full_limit = args.full_limit

    print(f"开始扫描 b={targets[0]}..{targets[-1]} ...\n")
    for b in targets:
        if not args.b and not args.no_filter:
            reason = apply_filters(b, lpf)
            if reason:
                skipped.append((b, reason))
                continue

        res = check_b(b, full if args.b else quick, lpf, args.max_iter, args.max_value)
        if not args.b:
            if res["status"] == "multiple_cycles":
                rejected.append(res)
                continue
            if res["status"] != "ok":
                undecided.append(res)
                print(f"b={b:4d} 初筛未决: {res['status']}, max_nxt={res['max_transient']}")
                continue
            res = check_b(b, full, lpf, args.max_iter, args.max_value)

        if res["status"] == "ok":
            cyc = res["cycle"]
            rec = {"b": b, "len": len(cyc), "min_p": min(cyc), "max_p": max(cyc),
                   "max_val_in_cycle": max(b * q + q % b for q in cyc),
                   "max_transient": res["max_transient"], "cycle": cyc}
            passed.append(rec)
            print(f"b={b:4d} 通过 | 循环长={len(cyc):3d} | max_p={max(cyc)} | "
                  f"max_nxt={res['max_transient']}")
        elif res["status"] == "multiple_cycles":
            rejected.append(res)
            if args.b:
                print(f"b={b:4d} 排除 | 多个循环 | cycle_min={res['cycle_min']}")
        else:
            undecided.append(res)
            print(f"b={b:4d} 全量未决: {res['status']}, max_nxt={res['max_transient']}")

    print("\n================ 结果 ================")
    print("有限验证通过（p <= %d）： %s" % (full_limit, [x["b"] for x in passed]))
    print("未决：", [(x["b"], x["status"]) for x in undecided])
    print("排除数量：", len(rejected))
    print("筛选跳过数量：", len(skipped))
    if passed:
        print("\n通过详情：")
        for x in passed:
            print(f"b={x['b']:4d} | 环长={x['len']:3d} | min_p={x['min_p']} | "
                  f"max_p={x['max_p']} | max_val_in_cycle={x['max_val_in_cycle']} | "
                  f"max_transient={x['max_transient']}")
    print(f"\n耗时 {time.time() - t0:.1f}s")

    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump({"args": vars(args), "passed": passed,
                       "undecided": undecided, "rejected": rejected,
                       "skipped": skipped}, fh, ensure_ascii=False, indent=1)
        print("结果已写入", args.json)
    return 0


if __name__ == "__main__":
    sys.exit(main())
