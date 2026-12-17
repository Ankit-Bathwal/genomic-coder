import csc, zlib, bz2, lzma, zstandard, brotli, time, glob, os, json
from concurrent.futures import ProcessPoolExecutor
cfgs = {"CSC full":csc.Config(),"no mutation":csc.Config(mutate=False),
      "no abundance (uniform ids)":csc.Config(abundance=False),"no memory tier":csc.Config(tiers=False),"no epitope spreading":csc.Config(spread=False)}
def run(args):
    f,name=args; d=open(f,"rb").read(); cfg=cfgs[name]
    t=time.time(); c=csc.compress(d,cfg); te=time.time()-t
    ok=csc.decompress(c,cfg)==d
    return f,name,len(c),ok,te
files=sorted(glob.glob("data/*"))
res={}
with ProcessPoolExecutor(2) as ex:
    for f,name,n,ok,te in ex.map(run,[(f,n) for f in files for n in cfgs]):
        res.setdefault(f,{})[name]=(n,ok,round(te,1))
for f in files:
    d=open(f,"rb").read()
    res[f]["zlib -9"]=(len(zlib.compress(d,9)),True,0)
    res[f]["bz2 -9"]=(len(bz2.compress(d,9)),True,0)
    res[f]["xz -9e"]=(len(lzma.compress(d,preset=9|lzma.PRESET_EXTREME)),True,0)
    res[f]["zstd -19"]=(len(zstandard.ZstdCompressor(level=19).compress(d)),True,0)
    res[f]["brotli 11"]=(len(brotli.compress(d,quality=11)),True,0)
    res[f]["_size"]=len(d)
json.dump(res,open("results.json","w"),indent=1)
names=list(cfgs)+["zlib -9","bz2 -9","zstd -19","brotli 11","xz -9e"]
print("bits/byte".ljust(28)+"".join(os.path.basename(f)[:12].rjust(14) for f in files))
for nm in names:
    print(nm.ljust(28)+"".join(f"{res[f][nm][0]*8/res[f]['_size']:14.3f}" for f in files))
print("roundtrip ok:",all(res[f][n][1] for f in files for n in cfgs))
print("CSC enc secs:",[res[f]["CSC full"][2] for f in files])
