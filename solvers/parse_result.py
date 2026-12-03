#!/usr/bin/env python3
"""Read the raw output of poll_result.sh. Write PREFIX.child.json (the JSON line of the main script)
and print the status, the error text and the child JSON."""
import json, sys
raw = open(sys.argv[1]).read().strip().splitlines()
d = None
for line in reversed(raw):
    try:
        d = json.loads(line)
        break
    except Exception:
        pass
if d is None:
    print("no JSON line in the result file. Tail:")
    print("\n".join(raw[-15:]))
    sys.exit(1)
res = d.get("result", d)
if "error" in d and "child_json" not in d:
    print("job error:", json.dumps({k: (v[:2500] if isinstance(v, str) else v) for k, v in d.items()}, indent=1))
    sys.exit(1)
print("finished:", d.get("finished"), "seconds:", d.get("seconds"), "stdout_lines:", d.get("stdout_lines"))
log = d.get("log", "")
child = d.get("child_json", "")
try:
    c = json.loads(child)
    json.dump(c, open(sys.argv[2] + ".child.json", "w"), indent=1)
    print("child JSON saved to", sys.argv[2] + ".child.json")
except Exception:
    print("child output is not JSON:", child[:500])
    print("log tail:\n", log[-3000:])
    sys.exit(1)
