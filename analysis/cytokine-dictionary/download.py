import csv
import datetime
import hashlib
import os
import struct
import sys
import urllib.request
import zlib

URL = "https://parse-wget.s3.us-west-2.amazonaws.com/10m/pseudobulks_20260203.zip"
EXPECTED_SIZE = 6219160912
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "cache", "hcd")
MANIFEST = os.path.join(ROOT, "analysis", "cytokine-dictionary", "downloads.tsv")
LINEAGES = ["CD14_Mono", "CD16_Mono", "Mono", "NK_CD56hi", "NK_CD56low"]
CYTOKINES = ["PBS", "IFN-beta", "IFN-alpha1", "IFN-omega", "IFN-epsilon", "IFN-gamma",
             "IFN-lambda1", "IFN-lambda2", "IFN-lambda3", "TNF-alpha", "IL-6", "IL-15"]
BY_WELL = ["CD14_Mono", "CD16_Mono", "Mono", "NK", "NK_CD56hi", "NK_CD56low"]


def get_range(start, end):
    req = urllib.request.Request(URL, headers={"Range": f"bytes={start}-{end}"})
    with urllib.request.urlopen(req, timeout=300) as r:
        if r.status != 206:
            sys.exit(f"range request not honoured: {r.status}")
        return r.read()


def size():
    req = urllib.request.Request(URL, method="HEAD")
    with urllib.request.urlopen(req, timeout=60) as r:
        return int(r.headers["Content-Length"])


def central_directory(total):
    tail = get_range(total - 200000, total - 1)
    rows = {}
    p = 0
    while True:
        k = tail.find(b"PK\x01\x02", p)
        if k < 0:
            break
        method = struct.unpack("<H", tail[k + 10:k + 12])[0]
        crc, csize, usize = struct.unpack("<III", tail[k + 16:k + 28])
        nl, el, cl = struct.unpack("<HHH", tail[k + 28:k + 34])
        off = struct.unpack("<I", tail[k + 42:k + 46])[0]
        name = tail[k + 46:k + 46 + nl].decode()
        ex = tail[k + 46 + nl:k + 46 + nl + el]
        vals, q = [], 0
        while q < len(ex):
            hid, sz = struct.unpack("<HH", ex[q:q + 4])
            if hid == 1:
                vals = list(struct.unpack("<" + "Q" * (sz // 8), ex[q + 4:q + 4 + sz]))
            q += 4 + sz
        it = iter(vals)
        if usize == 0xFFFFFFFF:
            usize = next(it)
        if csize == 0xFFFFFFFF:
            csize = next(it)
        if off == 0xFFFFFFFF:
            off = next(it)
        rows[name] = dict(method=method, crc=crc, csize=csize, usize=usize, off=off)
        p = k + 46
    return rows


def extract(entry):
    head = get_range(entry["off"], entry["off"] + 29)
    if head[:4] != b"PK\x03\x04":
        sys.exit("bad local header")
    nl, el = struct.unpack("<HH", head[26:30])
    start = entry["off"] + 30 + nl + el
    raw = get_range(start, start + entry["csize"] - 1)
    data = zlib.decompress(raw, -15) if entry["method"] == 8 else raw
    if len(data) != entry["usize"] or (zlib.crc32(data) & 0xFFFFFFFF) != entry["crc"]:
        sys.exit("size or CRC mismatch")
    return data


def main():
    os.makedirs(OUT, exist_ok=True)
    total = size()
    if total != EXPECTED_SIZE:
        sys.exit(f"archive size changed: {total}")
    cd = central_directory(total)
    want = [f"pseudobulks/pbulk_{l}_{c}.h5ad" for l in LINEAGES for c in CYTOKINES]
    want += [f"pseudobulks/PBS_by_well/pbulk_{l}_PBS_sum.h5ad" for l in BY_WELL]
    missing = [w for w in want if w not in cd]
    if missing:
        sys.exit(f"missing entries: {missing}")
    done = {}
    if os.path.exists(MANIFEST):
        with open(MANIFEST) as f:
            done = {r["entry"]: r for r in csv.DictReader(f, delimiter="\t")}
    rows = []
    for w in want:
        dest = os.path.join(OUT, w.replace("pseudobulks/", "").replace("/", "__"))
        e = cd[w]
        if w in done and os.path.exists(dest) and os.path.getsize(dest) == e["usize"]:
            rows.append(done[w])
            continue
        data = extract(e)
        with open(dest + ".part", "wb") as f:
            f.write(data)
        os.replace(dest + ".part", dest)
        rows.append(dict(entry=w, file=os.path.relpath(dest, ROOT), bytes=e["usize"],
                         crc32=f"{e['crc']:08x}", md5=hashlib.md5(data).hexdigest(),
                         source=URL, archive_bytes=total,
                         retrieved_utc=datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")))
        print(w, e["usize"], flush=True)
    with open(MANIFEST, "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)


if __name__ == "__main__":
    main()
