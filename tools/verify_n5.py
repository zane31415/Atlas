"""Verify the N=5 archive or print a checked canonical representative."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data" / "n5.jsonl.gz"
SHA256 = "e7facd1a58abc905c594303f73a718c120ebb5506399291c0b70b0f0a831c898"
ROWS = [tuple((x >> j) & 1 for j in range(5)) for x in range(32)]


def check(t, gates, count, price):
    cost = count
    signals = []
    if len(gates) != count:
        raise ValueError(f"{t}: gate count")
    for i, gate in enumerate(gates):
        if len(gate) != 6+i or any(type(v) is not int for v in gate):
            raise ValueError(f"{t}: malformed gate {i}")
        cost += sum(v != 0 for v in gate[:-1])
        a, b, c, d, e, bias = gate[i:]
        scores = [a*u+b*v+c*w+d*y+e*z+bias for u,v,w,y,z in ROWS]
        for weight, signal in zip(gate[:i], signals):
            if weight:
                scores = [s + weight*h for s,h in zip(scores, signal)]
        signals.append([s >= 0 for s in scores])
    if cost != price or sum(h << x for x,h in enumerate(signals[-1])) != t:
        raise ValueError(f"{t}: cost or truth table mismatch")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--canon", type=lambda s: int(s, 0), help="decimal or hex ID")
    parser.add_argument("--floors", action="store_true", help="also recompute first-split bounds")
    args = parser.parse_args()
    if args.floors:
        from n5_floor import bound
    if hashlib.sha256(DATA.read_bytes()).hexdigest() != SHA256:
        raise ValueError("archive checksum mismatch")
    previous = -1
    savings = Counter()
    with gzip.open(DATA, "rb") as stream:
        for line in stream:
            row = json.loads(line)
            t = row["canon"]
            if not previous < t < 2**32:
                raise ValueError(f"{t}: invalid ID or order")
            previous = t
            if args.canon is not None and t != args.canon:
                if t > args.canon:
                    break
                continue
            p, q, floor = row["price3"], row["price"], row["floor4"]
            if q > p or ("four" in row) != (q < p) or q < min(p, floor):
                raise ValueError(f"{t}: inconsistent prices")
            if args.floors and floor != bound(t, 5, 4):
                raise ValueError(f"{t}: incorrect floor")
            check(t, row["three"], 3, p)
            if q < p:
                check(t, row["four"], 4, q)
            if args.canon is not None:
                print(json.dumps(row))
                return
            savings[p-q] += 1
    if args.canon is not None:
        parser.error("canonical ID absent from this cohort")
    if savings != {0: 572016, 1: 370, 2: 3}:
        raise ValueError(savings)
    print("N=5 checked 572,389 classes and 572,762 circuit witnesses. Savings:", savings)


if __name__ == "__main__":
    main()
