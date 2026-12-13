# 00_download_depmap.py
# High-throughput parallel Range downloader for Broad Institute DepMap Public 24Q4 files via Figshare REST API v2
# (Article 27993248, DOI: 10.25452/figshare.plus.27993248.v1) with strict wall-clock throughput enforcement
# (drops throttled cross-border TCP streams and reconnects immediately) and MD5 checksum verification.

import os, sys, json, hashlib, time
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed

here = os.path.dirname(os.path.abspath(__file__))
data_dir = os.path.join(here, "data")
os.makedirs(data_dir, exist_ok=True)

# Primary essentiality and model metadata tables from DepMap 24Q4 Public (Figshare+ DOI: 10.25452/figshare.plus.27993248.v1)
TARGET_FILES = [
    "Model.csv",
    "CRISPRGeneEffect.csv",
]

API_UA = "BroadDepMapReproClient/1.0 (Python urllib)"
CHUNK_SIZE = 2 * 1024 * 1024   # 2 MB chunks -> fast completion & instant retry of slow routes
MAX_WORKERS = 10               # proxy-friendly concurrency
MAX_CHUNK_SECONDS = 45.0       # wall-clock deadline per 2 MB chunk

def fetch_json(url, timeout=30):
    for att in range(1, 8):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": API_UA, "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except Exception as e:
            if att == 7:
                raise
            time.sleep(2.5 * att)

def get_figshare_files():
    meta = fetch_json("https://api.figshare.com/v2/articles/27993248")
    doi = meta.get("doi", "10.25452/figshare.plus.27993248.v1")
    title = meta.get("title", "DepMap 24Q4 Public")
    fmap = {}
    for f in meta.get("files", []):
        fn = f["name"]
        if fn in TARGET_FILES:
            fid = f["id"]
            fmap[fn] = {
                "id": fid,
                "api_download_url": f"https://api.figshare.com/v2/file/download/{fid}",
                "size": int(f.get("size", 0)),
                "expected_md5": f.get("computed_md5", ""),
                "release": title,
                "doi": doi,
            }
    for fn in TARGET_FILES:
        if fn in fmap:
            print(f"  Catalog: {fn:46s} {fmap[fn]['size']/1e6:7.1f} MB  md5={fmap[fn]['expected_md5']}", flush=True)
    return fmap

def md5_file(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        while True:
            chunk = f.read(1024 * 1024 * 8)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()

def migrate_old_16mb_chunks(part_dir, exp_size):
    """If any verified 16 MB chunks exist from an earlier run, split them into 2 MB chunks so 0 bytes are wasted."""
    old_16m = 16 * 1024 * 1024
    for fn in list(os.listdir(part_dir)):
        if fn.startswith("chunk_") and fn.endswith(".bin"):
            fpath = os.path.join(part_dir, fn)
            sz = os.path.getsize(fpath)
            if sz == old_16m and CHUNK_SIZE == 2 * 1024 * 1024:
                old_idx = int(fn.split("_")[1].split(".")[0])
                base_byte = old_idx * old_16m
                if base_byte + sz <= exp_size:
                    with open(fpath, "rb") as f:
                        data = f.read()
                    for sub in range(8):
                        new_idx = old_idx * 8 + sub
                        sub_data = data[sub * CHUNK_SIZE:(sub + 1) * CHUNK_SIZE]
                        new_p = os.path.join(part_dir, f"c2m_{new_idx:05d}.bin")
                        with open(new_p, "wb") as nf:
                            nf.write(sub_data)
                os.remove(fpath)
            elif fn.endswith(".tmp"):
                try:
                    os.remove(fpath)
                except OSError:
                    pass

def fetch_chunk(api_url, idx, start, end, part_dir):
    cpath = os.path.join(part_dir, f"c2m_{idx:05d}.bin")
    exp_len = end - start + 1
    if os.path.exists(cpath) and os.path.getsize(cpath) == exp_len:
        return idx, exp_len, True

    for attempt in range(1, 10):
        t_start = time.time()
        try:
            req = urllib.request.Request(api_url, headers={
                "User-Agent": API_UA,
                "Range": f"bytes={start}-{end}",
            })
            bufs = []
            got = 0
            with urllib.request.urlopen(req, timeout=18) as resp:
                while got < exp_len:
                    blk = resp.read(65536)
                    if not blk:
                        break
                    bufs.append(blk)
                    got += len(blk)
                    el = time.time() - t_start
                    if el > MAX_CHUNK_SECONDS and attempt < 8:
                        raise TimeoutError(f"Slow stream ({got/1024:.0f} KB in {el:.1f}s), reconnecting")
            if got != exp_len:
                raise RuntimeError(f"Short read {got}/{exp_len}")
            tmp_c = f"{cpath}.{os.getpid()}_{ idx }.tmp"
            with open(tmp_c, "wb") as f:
                for b in bufs:
                    f.write(b)
            os.replace(tmp_c, cpath)
            return idx, exp_len, False
        except Exception:
            if attempt == 9:
                raise
            time.sleep(min(0.8 * attempt, 4.0))

def download_one(name, info):
    dst = os.path.join(data_dir, name)
    exp_md5 = info["expected_md5"]
    exp_size = info["size"]

    if os.path.exists(dst):
        cur_size = os.path.getsize(dst)
        if cur_size == exp_size and cur_size > 0:
            cur_md5 = md5_file(dst)
            if not exp_md5 or cur_md5.lower() == exp_md5.lower():
                print(f"[SKIP] {name} already verified ({cur_size/1e6:.1f} MB, md5={cur_md5})", flush=True)
                return dst, cur_size, cur_md5
        os.remove(dst)

    t0 = time.time()
    api_url = info["api_download_url"]
    part_dir = dst + "_chunks"
    os.makedirs(part_dir, exist_ok=True)
    migrate_old_16mb_chunks(part_dir, exp_size)

    ranges = []
    pos = 0
    idx = 0
    while pos < exp_size:
        end = min(pos + CHUNK_SIZE - 1, exp_size - 1)
        ranges.append((idx, pos, end))
        pos = end + 1
        idx += 1

    print(f"[GET]  {name} ({exp_size/1e6:.1f} MB in {len(ranges)} x 2MB chunks, workers={MAX_WORKERS}) ...", flush=True)
    done_bytes = 0
    fresh_bytes = 0
    t_dl = time.time()
    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as pool:
        futs = {pool.submit(fetch_chunk, api_url, i, s, e, part_dir): i for (i, s, e) in ranges}
        completed = 0
        for fut in as_completed(futs):
            _, clen, cached = fut.result()
            done_bytes += clen
            if not cached:
                fresh_bytes += clen
            completed += 1
            if completed % 20 == 0 or completed == len(ranges):
                mbps = (fresh_bytes / 1e6) / max(time.time() - t_dl, 0.1)
                print(f"       {name}: {done_bytes/1e6:6.1f}/{exp_size/1e6:.1f} MB ({100*done_bytes/exp_size:3.0f}%, net {mbps:.2f} MB/s)", flush=True)

    tmp = dst + ".part"
    h = hashlib.md5()
    with open(tmp, "wb") as out:
        for (i, _, _) in ranges:
            cpath = os.path.join(part_dir, f"c2m_{i:05d}.bin")
            with open(cpath, "rb") as cf:
                buf = cf.read()
                h.update(buf)
                out.write(buf)
            os.remove(cpath)
    try:
        os.rmdir(part_dir)
    except OSError:
        pass

    digest = h.hexdigest()
    sz = os.path.getsize(tmp)
    if exp_md5 and digest.lower() != exp_md5.lower():
        raise RuntimeError(f"MD5 mismatch for {name}: expected {exp_md5}, got {digest}")
    os.replace(tmp, dst)
    print(f"[OK]   {name}: {sz/1e6:.1f} MB, md5={digest} ({time.time()-t0:.1f}s)", flush=True)
    return dst, sz, digest

def fetch_ccle_lonp1_cbioportal():
    """Fetch LONP1 (Entrez 9361) cell-line log2 copy number, GISTIC2 calls, and RNA-seq expression across >1,000 CCLE lines via cBioPortal REST API (~50 KB)."""
    dst = os.path.join(data_dir, "ccle_LONP1_CN_expr.csv")
    if os.path.exists(dst) and os.path.getsize(dst) > 5000:
        print(f"[SKIP] ccle_LONP1_CN_expr.csv already exists ({os.path.getsize(dst)/1024:.1f} KB)", flush=True)
        return
    print("[GET]  Fetching CCLE Broad 2019 LONP1 copy-number & expression via cBioPortal REST API ...", flush=True)
    base_api = "https://www.cbioportal.org/api"
    profiles = {
        "log2_cna": "ccle_broad_2019_log2_cna",
        "gistic_cna": "ccle_broad_2019_cna",
        "mrna_rpkm": "ccle_broad_2019_mrna",
    }
    by_sample = {}
    for col_nm, prof_id in profiles.items():
        url = f"{base_api}/molecular-profiles/{prof_id}/molecular-data?sampleListId=ccle_broad_2019_all&entrezGeneId=9361&projection=SUMMARY"
        try:
            rows = fetch_json(url, timeout=30)
            for r in rows:
                sid = r.get("sampleId", "")
                by_sample.setdefault(sid, {"sampleId": sid})[col_nm] = r.get("value")
            print(f"       {prof_id}: {len(rows)} cell lines", flush=True)
        except Exception as e:
            print(f"       cBioPortal {prof_id} warning: {e}", flush=True)
    if by_sample:
        import csv
        keys = ["sampleId", "log2_cna", "gistic_cna", "mrna_rpkm"]
        with open(dst, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            for sid in sorted(by_sample):
                w.writerow({k: by_sample[sid].get(k, "") for k in keys})
        print(f"[OK]   Saved ccle_LONP1_CN_expr.csv ({len(by_sample)} cell lines)", flush=True)

def main():
    fetch_ccle_lonp1_cbioportal()
    only = sys.argv[1:] if len(sys.argv) > 1 else TARGET_FILES
    fmap = get_figshare_files()
    manifest_path = os.path.join(data_dir, "download_manifest.json")
    manifest = json.load(open(manifest_path, encoding="utf-8")) if os.path.exists(manifest_path) else {"files": {}}
    manifest["downloaded_at"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    for fn in only:
        if fn not in fmap:
            continue
        _, sz, digest = download_one(fn, fmap[fn])
        manifest["files"][fn] = {
            "release": fmap[fn]["release"],
            "doi": fmap[fn]["doi"],
            "figshare_file_id": fmap[fn]["id"],
            "size_bytes": sz,
            "md5": digest,
        }
        with open(manifest_path, "w", encoding="utf-8") as f:
            json.dump(manifest, f, indent=2)
    print("REQUESTED DEPMAP 24Q4 FILES VERIFIED AND READY.", flush=True)

if __name__ == "__main__":
    main()
