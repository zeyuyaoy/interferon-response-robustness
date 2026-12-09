import csv
import datetime
import hashlib
import importlib.util
import os
import re
import sys
import time

sys.dont_write_bytecode = True
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
spec = importlib.util.spec_from_file_location("hcd_dl", os.path.join(ROOT, "analysis", "hcd", "download.py"))
dl = importlib.util.module_from_spec(spec)
spec.loader.exec_module(dl)


def get_range(start, end):
    req = dl.urllib.request.Request(dl.URL, headers={"Range": f"bytes={start}-{end}"})
    with dl.urllib.request.urlopen(req, timeout=60) as r:
        if r.status != 206:
            sys.exit(f"range request not honoured: {r.status}")
        return r.read()


dl.get_range = get_range
MANIFEST = os.path.join(ROOT, "analysis", "stimulated", "hcd_plate_downloads.tsv")
TYPES = ["CD14_Mono", "NK_CD56hi", "NK_CD56low"]
PAT = re.compile(r"^pseudobulks/pbulk_(" + "|".join(TYPES) + r")_(.+)\.h5ad$")


def main():
    total = dl.size()
    if total != dl.EXPECTED_SIZE:
        sys.exit(f"archive size changed: {total}")
    cd = dl.central_directory(total)
    want = sorted(w for w in cd if PAT.match(w))
    if len(want) != 3 * 88:
        sys.exit(f"expected 264 entries, found {len(want)}")
    done = {}
    if os.path.exists(MANIFEST):
        with open(MANIFEST) as f:
            done = {r["entry"]: r for r in csv.DictReader(f, delimiter="\t")}
    rows = []
    for w in want:
        dest = os.path.join(dl.OUT, w.replace("pseudobulks/", ""))
        e = cd[w]
        if os.path.exists(dest) and os.path.getsize(dest) == e["usize"]:
            with open(dest, "rb") as f:
                data = f.read()
            if (dl.zlib.crc32(data) & 0xFFFFFFFF) != e["crc"]:
                sys.exit(f"CRC mismatch in cached {dest}")
        else:
            for t in range(6):
                try:
                    data = dl.extract(e)
                    break
                except OSError:
                    if t == 5:
                        raise
                    time.sleep(5 * (t + 1) ** 2)
            with open(dest + ".part", "wb") as f:
                f.write(data)
            os.replace(dest + ".part", dest)
            print(w, e["usize"], flush=True)
        rows.append(done.get(w) or dict(entry=w, file=os.path.relpath(dest, ROOT), bytes=e["usize"], crc32=f"{e['crc']:08x}",
                                          md5=hashlib.md5(data).hexdigest(), source=dl.URL, archive_bytes=total,
                                          retrieved_utc=datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")))
    with open(MANIFEST, "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)


if __name__ == "__main__":
    main()
