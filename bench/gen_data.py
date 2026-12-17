"""Builds the benchmark files in ./data (3 synthetic, 2 real)."""
import random, json, glob, os, sysconfig
os.makedirs('data', exist_ok=True)
random.seed(7); N=400_000
# 1. app logs: near-repeats with changing timestamps / IDs
ips=[f"10.{random.randint(0,9)}.{random.randint(0,255)}.{random.randint(1,254)}" for _ in range(60)]
paths=["/api/v1/orders","/api/v1/orders/{id}","/api/v1/users/{id}/profile","/health","/api/v1/cart/items","/static/app.js"]
svc=["order-svc","user-svc","cart-svc","gateway"]
out=[];t=1734300000.0
while sum(map(len,out))<N:
    t+=random.expovariate(20); p=random.choice(paths).replace("{id}",str(random.randint(1000,99999)))
    st=random.choices([200,201,404,500],[85,8,5,2])[0]
    out.append(f"2026-12-16T{int(t)%86400//3600:02d}:{int(t)%3600//60:02d}:{t%60:06.3f}Z INFO [{random.choice(svc)}] req_id={random.getrandbits(48):012x} {random.choice(ips)} GET {p} status={st} latency_ms={random.randint(2,900)}\n")
open("data/app.log","w").write("".join(out)[:N])
# 2. CSV transactions
cats=["groceries","fuel","dining","travel","utilities","electronics"];cities=["Boston","Austin","Seattle","Denver","Chicago"]
rows=["txn_id,date,customer_id,city,category,amount,currency,status"];i=500000
while sum(map(len,rows))<N:
    i+=1;rows.append(f"{i},2026-{random.randint(1,12):02d}-{random.randint(1,28):02d},C{random.randint(10000,10999)},{random.choice(cities)},{random.choice(cats)},{random.uniform(1,900):.2f},USD,{random.choice(['settled','pending'])}")
open("data/txn.csv","w").write("\n".join(rows)[:N])
# 3. JSON lines
js=[]
while sum(map(len,js))<N:
    js.append(json.dumps({"event":random.choice(["click","view","purchase"]),"user":{"id":random.randint(1,5000),"tier":random.choice(["free","pro"])},"ts":random.randint(1700000000,1800000000),"props":{"page":random.choice(paths),"ab_bucket":random.choice("ABC")}})+"\n")
open("data/events.jsonl","w").write("".join(js)[:N])
# 4. real Python source
src=b"".join(open(f,"rb").read() for f in sorted(glob.glob(os.path.join(sysconfig.get_paths()["stdlib"], "*.py"))))
open("data/python_src.py","wb").write(src[:N])
# 5. real English (license texts, Debian/Ubuntu only)
lic=glob.glob("/usr/share/common-licenses/*")
if not lic:
    print("no /usr/share/common-licenses on this system; skipping licenses.txt"); raise SystemExit
txt=b"".join(open(f,"rb").read() for f in sorted({__import__("os").path.realpath(x) for x in glob.glob("/usr/share/common-licenses/*")}))
open("data/licenses.txt","wb").write(txt[:N])
