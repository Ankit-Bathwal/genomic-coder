"""Benchmarks the Genomic Coder (with ablations) against zlib, bz2, xz, zstd and brotli.
Run from the repo root after `make` and `python3 bench/gen_data.py`.
Needs: pip install zstandard brotli
"""
import subprocess, glob, os, tempfile, zlib, bz2, lzma
from concurrent.futures import ThreadPoolExecutor
import zstandard, brotli

GC = "./genomic"
CFG = {"GC full": [], "no frames": ["-nf"], "no regulation": ["-nr"],
       "no proofreading": ["-np"], "no replay": ["-nm"]}
STD = {"zlib -9": lambda d: zlib.compress(d, 9),
       "bz2 -9": lambda d: bz2.compress(d, 9),
       "xz -9e": lambda d: lzma.compress(d, preset=9 | lzma.PRESET_EXTREME),
       "zstd -19": lambda d: zstandard.ZstdCompressor(level=19).compress(d),
       "brotli 11": lambda d: brotli.compress(d, quality=11)}

def run_gc(job):
    f, name = job
    c, d = tempfile.mktemp(), tempfile.mktemp()
    subprocess.run([GC, "c", f, c] + CFG[name], check=True)
    subprocess.run([GC, "d", c, d] + CFG[name], check=True)
    ok = open(f, "rb").read() == open(d, "rb").read()
    n = os.path.getsize(c); os.remove(c); os.remove(d)
    return f, name, n, ok

files = sorted(glob.glob("data/*"))
res = {f: {} for f in files}
with ThreadPoolExecutor(2) as ex:
    for f, name, n, ok in ex.map(run_gc, [(f, n) for f in files for n in CFG]):
        assert ok, f"round-trip failed: {f} {name}"
        res[f][name] = n
for f in files:
    d = open(f, "rb").read(); res[f]["_size"] = len(d)
    for name, fn in STD.items():
        res[f][name] = len(fn(d))

print("bits/byte".ljust(18) + "".join(os.path.basename(f)[:10].rjust(12) for f in files))
for r in list(CFG) + list(STD):
    print(r.ljust(18) + "".join(f"{res[f][r] * 8 / res[f]['_size']:12.3f}" for f in files))
print("all round-trips lossless")
