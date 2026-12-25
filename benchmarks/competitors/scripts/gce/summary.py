"""Print one line per tool, operation and outcome. Usage: python -m ...scripts.gce.summary OUT KEY [KEY ...]"""
import collections
import json
import statistics
import sys
from pathlib import Path


def lines(out, key):
    cells = collections.defaultdict(list)
    for path in sorted(Path(out, key, "run", "attempts").glob("*.json")):
        r = json.loads(path.read_text())
        if r["outcome"] == "not-comparable":
            continue
        m = r["measurement"]
        why = "" if r["outcome"] == "ok" else f'{r["reason"][:120]} | {r["termination"].get("trigger")} | {r["load"].get("reasons")}'
        cells[(r["tool"], r["operation"], r["outcome"], why)].append(
            (m.get("operation_elapsed_s"), m.get("rss_whole_process_peak_bytes")))
    for cell, values in sorted(cells.items()):
        t = [x for x, _ in values if x is not None]
        p = [y for _, y in values if y is not None]
        yield " ".join(map(str, ("BENCH SUMMARY", key, len(values), *cell, "median_s", round(statistics.median(t), 2) if t else None,
                                 "max_peak_GiB", round(max(p) / 2**30, 2) if p else None)))


if __name__ == "__main__":
    for name in sys.argv[2:]:
        for line in lines(sys.argv[1], name):
            print(line)
