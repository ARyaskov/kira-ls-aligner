"""Shrink a pruning or fixed-band counterexample by replaying both searches."""
import argparse
import json
from pathlib import Path
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("oracle", type=Path)
    parser.add_argument("fixture", type=Path)
    args = parser.parse_args()
    fixture = json.loads(args.fixture.read_text(encoding="utf-8"))
    if "adaptive_drop" in fixture:
        exact = fixture["unpruned_request"]
        limited = {**exact, "adaptive_drop": fixture["adaptive_drop"]}
    else:
        exact, limited = fixture["unrestricted_request"], fixture["restricted_request"]
    with subprocess.Popen([str(args.oracle.resolve())], stdin=subprocess.PIPE,
                          stdout=subprocess.PIPE, text=True, encoding="utf-8") as child:
        def call(req):
            child.stdin.write(json.dumps(req) + "\n")
            child.stdin.flush()
            return json.loads(child.stdout.readline())["ok"]

        def differs(q, r):
            req = {"query": q, "reference": r}
            best, restricted = call(exact | req), call(limited | req)
            return best is not None and (restricted is None or best["score"] > restricted["score"])

        pair = [exact["query"], exact["reference"]]
        if not differs(*pair):
            raise SystemExit("fixture does not reproduce an objective difference")
        changed = True
        while changed:
            changed = False
            for axis in range(2):
                for width in range(len(pair[axis]), 0, -1):
                    for start in range(len(pair[axis]) - width + 1):
                        candidate = pair.copy()
                        candidate[axis] = pair[axis][:start] + pair[axis][start + width:]
                        if differs(*candidate):
                            pair = candidate
                            changed = True
                            break
                    if changed:
                        break
                if changed:
                    break
        child.stdin.close()
        print(json.dumps({"query": pair[0], "reference": pair[1]}))


if __name__ == "__main__":
    main()
