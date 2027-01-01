#!/bin/sh
# Solve the two environments again and write the lock files that `rnaseq-pipeline --setup` installs from.
#   packaging/update_locks.sh /path/to/micromamba
# Downloads the package lists only, and needs python3 (3.10 or later). Afterwards: run the tests, a real --setup and packaging/acceptance.sh.
set -eu
mm=${1:?usage: packaging/update_locks.sh /path/to/micromamba}
root=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
envs=$root/src/rnaseq_pipeline/envs
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for kind in tools r; do
  "$mm" create --no-rc -r "$tmp/root" -n "$kind" --dry-run --json --platform linux-64 --strict-channel-priority \
    -f "$envs/rnaseq-$kind.yml" > "$tmp/$kind.json"
  python3 - "$tmp/$kind.json" "$envs/lock-linux-64-$kind.txt" <<'PY'
import json, sys
from pathlib import Path
new = Path(sys.argv[2])
packages = json.load(open(sys.argv[1]))["actions"]["LINK"]      # in the order in which they can be installed
channels = tuple(f"https://conda.anaconda.org/{c}/" for c in ("conda-forge", "bioconda"))
if not packages or not all(len(p.get("sha256") or "") == 64 and p["url"].startswith(channels) for p in packages):
    sys.exit("the solution is incomplete, or has packages without a checksum or from elsewhere; nothing was written")
head = "".join(x for x in new.read_text().splitlines(True) if x.startswith("#"))
new.write_text(head + "@EXPLICIT\n" + "".join(f"{p['url']}#sha256:{p['sha256']}\n" for p in packages), newline="\n")
print(new.name, len(packages), "packages")
PY
done
