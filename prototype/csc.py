"""
Clonal Selection Coding (CSC) - a compression prototype modeled on the adaptive immune system.

Biology -> algorithm
  Antibody repertoire      -> pool of byte strings ("antibodies"), 4..64 bytes
  Antigen binding          -> a match of upcoming data against any offset of an antibody
  Clonal expansion         -> abundance += bytes covered; abundance IS the coding probability
  Somatic hypermutation    -> a match may carry one edit (sub/ins/del); the edited string is
                              spawned as a new antibody (a mutant clone)
  V(D)J recombination      -> new naive antibodies are made by joining adjacent phrases
  Effector vs memory cells -> two tiers: effectors decay fast, clones with >=3 hits become
                              memory cells that decay slowly
  Apoptosis                -> effectors whose abundance decays to 0 are removed

Encoder and decoder run the same state updates, so no dictionary is ever transmitted.
Entropy coding: 64-bit carry-less range coder (Subbotin style).

Usage:  python3 csc.py c in out | python3 csc.py d in out
"""
import sys, math, struct
from collections import deque

MASK = (1 << 64) - 1
TOP, BOT = 1 << 56, 1 << 48

# ---------------------------------------------------------------- range coder
class RCEnc:
    def __init__(s):
        s.low, s.rng, s.out = 0, MASK, bytearray()
    def encode(s, cum, freq, tot):
        r = s.rng // tot
        s.low += r * cum
        s.rng = r * freq
        s._norm()
    def _norm(s):
        while True:
            if (s.low ^ (s.low + s.rng)) < TOP:
                pass
            elif s.rng < BOT:
                s.rng = (-s.low) & (BOT - 1)
            else:
                break
            s.out.append((s.low >> 56) & 0xFF)
            s.low = (s.low << 8) & MASK
            s.rng = (s.rng << 8) & MASK
    def finish(s):
        for _ in range(8):
            s.out.append((s.low >> 56) & 0xFF)
            s.low = (s.low << 8) & MASK
        return bytes(s.out)

class RCDec:
    def __init__(s, buf, pos=0):
        s.buf, s.p = buf, pos
        s.low, s.rng, s.code = 0, MASK, 0
        for _ in range(8):
            s.code = (s.code << 8) | s._byte()
    def _byte(s):
        if s.p < len(s.buf):
            b = s.buf[s.p]; s.p += 1; return b
        return 0
    def getfreq(s, tot):
        s.r = s.rng // tot
        v = (s.code - s.low) // s.r
        return v if v < tot else tot - 1
    def decode(s, cum, freq):
        s.low += s.r * cum
        s.rng = s.r * freq
        while True:
            if (s.low ^ (s.low + s.rng)) < TOP:
                pass
            elif s.rng < BOT:
                s.rng = (-s.low) & (BOT - 1)
            else:
                break
            s.code = ((s.code << 8) | s._byte()) & MASK
            s.low = (s.low << 8) & MASK
            s.rng = (s.rng << 8) & MASK

# ---------------------------------------------------------------- models
class Freq:
    """Small-alphabet adaptive frequency model."""
    def __init__(s, n, inc=24, limit=1 << 13):
        s.f, s.t, s.inc, s.limit = [1] * n, n, inc, limit
    def _upd(s, x):
        s.f[x] += s.inc; s.t += s.inc
        if s.t > s.limit:
            s.f = [(v + 1) >> 1 for v in s.f]; s.t = sum(s.f)
    def enc(s, rc, x):
        rc.encode(sum(s.f[:x]), s.f[x], s.t); s._upd(x)
    def dec(s, rc):
        v = rc.getfreq(s.t); cum = 0; x = 0
        while cum + s.f[x] <= v:
            cum += s.f[x]; x += 1
        rc.decode(cum, s.f[x]); s._upd(x); return x
    def bits(s, x):
        return math.log2(s.t / s.f[x])

class Fenwick:
    def __init__(s, n):
        s.n, s.t = n, [0] * (n + 1)
        s.log = 1 << (n.bit_length() - 1)
    def add(s, i, d):
        i += 1
        while i <= s.n:
            s.t[i] += d; i += i & -i
    def prefix(s, i):
        r = 0
        while i > 0:
            r += s.t[i]; i -= i & -i
        return r
    def find(s, v):  # returns (idx, cum) with cum <= v < cum + w[idx]
        pos, step, cum = 0, s.log, 0
        while step:
            nx = pos + step
            if nx <= s.n and cum + s.t[nx] <= v:
                pos = nx; cum += s.t[nx]
            step >>= 1
        return pos, cum
    def rebuild(s, w):
        t = [0] + list(w)
        for i in range(1, s.n + 1):
            j = i + (i & -i)
            if j <= s.n:
                t[j] += t[i]
        s.t = t

class LitModel:
    """Order-1 adaptive byte model (one Fenwick tree per previous byte)."""
    def __init__(s):
        s.ctx = {}
    def _get(s, c):
        m = s.ctx.get(c)
        if m is None:
            fw = Fenwick(256); fw.rebuild([1] * 256)
            m = [fw, [1] * 256, 256]; s.ctx[c] = m
        return m
    def _upd(s, m, x):
        fw, f, _ = m
        f[x] += 32; fw.add(x, 32); m[2] += 32
        if m[2] > 1 << 16:
            for i in range(256): f[i] = (f[i] + 1) >> 1
            fw.rebuild(f); m[2] = sum(f)
    def enc(s, rc, c, x):
        m = s._get(c)
        rc.encode(m[0].prefix(x), m[1][x], m[2])
        b = math.log2(m[2] / m[1][x]); s._upd(m, x); return b
    def dec(s, rc, c):
        m = s._get(c)
        x, cum = m[0].find(rc.getfreq(m[2]))
        rc.decode(cum, m[1][x]); s._upd(m, x); return x

class LenModel:
    """Elias-gamma-like: adaptive bucket + raw bits."""
    def __init__(s):
        s.b = Freq(24)
    def enc(s, rc, v):
        b = v.bit_length(); s.b.enc(rc, b)
        if b > 1:
            rc.encode(v - (1 << (b - 1)), 1, 1 << (b - 1))
    def dec(s, rc):
        b = s.b.dec(rc)
        if b <= 1:
            return b
        raw = rc.getfreq(1 << (b - 1)); rc.decode(raw, 1)
        return (1 << (b - 1)) + raw
    def bits(s, v):
        b = v.bit_length()
        return s.b.bits(b) + max(0, b - 1)

# ---------------------------------------------------------------- immune state
CAP = 1 << 17
MINM, MAXAB, RUNMAX = 4, 256, 128
HALF = 128
BUCKET = 32
SEED = 4               # abundance of a newly made naive antibody
DECAY_EVERY = 16384    # bytes between decay sweeps
PROMOTE_HITS = 3

class Config:
    def __init__(s, mutate=True, abundance=True, tiers=True, spread=True):
        s.mutate, s.abundance, s.tiers, s.spread = mutate, abundance, tiers, spread

class Immune:
    def __init__(s, cfg):
        s.cfg = cfg
        s.pool = [None] * CAP; s.ab = [0] * CAP; s.tier = [0] * CAP
        s.hits = [0] * CAP; s.gen = [0] * CAP
        s.free = list(range(CAP - 1, -1, -1))
        s.fen = Fenwick(CAP); s.total = 0
        s.lookup = {}; s.index = {}
        s.last = b""; s.run = bytearray()
        s.pos = 0; s.next_decay = DECAY_EVERY
        # models
        s.mtype = [Freq(2), Freq(2)]
        s.offzero = Freq(2); s.offlen = LenModel()
        s.lenA = LenModel(); s.lenB = LenModel()
        s.eflag = Freq(2); s.etype = Freq(3)
        s.lit = LitModel()
        s.succ = {}; s.prevm = None            # epitope spreading
        s.follow = [Freq(2), Freq(2)]; s.lenF = LenModel()

    def w(s, i):
        return s.ab[i] if s.cfg.abundance else 1

    def _wadd(s, i, d):
        if s.cfg.abundance:
            s.fen.add(i, d); s.total += d

    def kill(s, i):
        del s.lookup[s.pool[i]]
        s.fen.add(i, -s.w(i)); s.total -= s.w(i)
        s.pool[i] = None; s.ab[i] = 0; s.gen[i] += 1; s.free.append(i)

    def spawn(s, x, seed):
        if len(x) < MINM:
            return
        x = bytes(x[:MAXAB])
        j = s.lookup.get(x)
        if j is not None:            # clone already exists -> expand it
            s.ab[j] += seed; s._wadd(j, seed); return
        if not s.free:               # repertoire full -> least abundant clone dies
            alive = [k for k in range(CAP) if s.pool[k] is not None]
            s.kill(min(alive, key=lambda k: s.ab[k]))
        i = s.free.pop()
        s.pool[i] = x; s.ab[i] = seed; s.tier[i] = 0; s.hits[i] = 0; s.gen[i] += 1
        s.lookup[x] = i
        wi = s.w(i); s.fen.add(i, wi); s.total += wi
        g = s.gen[i]; idx = s.index
        for k in range(len(x) - 2):
            key = x[k:k + 3]
            d = idx.get(key)
            if d is None:
                d = idx[key] = deque(maxlen=BUCKET)
            d.append((i, g, k))

    def flush_run(s):
        if s.run:
            r = bytes(s.run)
            s.spawn(r, SEED)
            s.spawn(s.last[-HALF:] + r[:HALF], SEED)   # V(D)J-style junction
            s.last = r; s.run = bytearray()

    def succ_of(s):
        if not s.cfg.spread or s.prevm is None:
            return None
        p, pg = s.prevm
        if s.gen[p] != pg:
            return None
        t = s.succ.get(p)
        if t is None or s.gen[t[0]] != t[1]:
            return None
        return t

    def after_lit(s, b):
        s.prevm = None
        s.run.append(b)
        if len(s.run) >= RUNMAX:
            s.flush_run()

    def after_match(s, i, out, edited, off=0):
        if s.prevm is not None and s.gen[s.prevm[0]] == s.prevm[1]:
            s.succ[s.prevm[0]] = (i, s.gen[i], off)
        n = len(out)
        s.ab[i] += n; s._wadd(i, n); s.hits[i] += 1      # clonal expansion
        if s.cfg.tiers and s.hits[i] >= PROMOTE_HITS:
            s.tier[i] = 1                                  # memory cell
        mseed = max(SEED, s.ab[i] // 4)
        s.flush_run()
        if edited and s.cfg.mutate:
            s.spawn(out, mseed)                            # somatic hypermutation
        s.spawn(s.last[-HALF:] + out[:HALF], SEED)             # junction
        s.last = out
        s.prevm = (i, s.gen[i]) if s.pool[i] is not None else None

    def maybe_decay(s):
        while s.pos >= s.next_decay:
            s.next_decay += DECAY_EVERY
            for i in range(CAP):
                if s.pool[i] is None:
                    continue
                if s.tier[i] == 0:
                    a = (s.ab[i] * 7) >> 3
                    if a == 0:                             # apoptosis
                        del s.lookup[s.pool[i]]
                        s.pool[i] = None; s.gen[i] += 1; s.free.append(i)
                    s.ab[i] = a
                else:
                    s.ab[i] = max(1, s.ab[i] - (s.ab[i] >> 5))
            wl = [(s.w(i) if s.pool[i] is not None else 0) for i in range(CAP)]
            s.fen.rebuild(wl); s.total = sum(wl)

# ---------------------------------------------------------------- helpers
def cpl(a, ai, b, bi, m):
    l = 0
    while l < m and a[ai + l] == b[bi + l]:
        l += 1
    return l

def search(st, data, i, litcost):
    n = len(data)
    d = st.index.get(bytes(data[i:i + 3]))
    if not d:
        return None
    best, bestv = None, 0.0
    lg = math.log2
    for (j, g, off) in d:
        if st.gen[j] != g:
            continue
        ab = st.pool[j]; la = len(ab)
        L1 = cpl(data, i, ab, off, min(n - i, la - off))
        if L1 < 3:
            continue
        et, eb, L2 = 0, 0, 0
        if off + L1 < la and i + L1 < n:
            p, q = i + L1, off + L1
            cands = (
                (1, cpl(data, p + 1, ab, q + 1, min(n - p - 1, la - q - 1))),  # substitute
                (2, cpl(data, p + 1, ab, q, min(n - p - 1, la - q))),          # insert
                (3, cpl(data, p, ab, q + 1, min(n - p, la - q - 1))),          # delete
            )
            for t, l2 in cands:
                if l2 >= 2 and l2 + (t != 3) > L2 + (et in (1, 2)):
                    et, L2 = t, l2
            if et:
                eb = data[p]
        cov = L1 + (L2 + (1 if et in (1, 2) else 0) if et else 0)
        cost = lg(st.total / st.w(j)) + (st.offzero.bits(0) if off == 0 else
               st.offzero.bits(1) + st.offlen.bits(off - 1)) + st.lenA.bits(L1 - 3)
        if off + L1 < la:
            cost += st.eflag.bits(1 if et else 0)
            if et:
                cost += st.etype.bits(et - 1) + st.lenB.bits(L2 - 2) + (litcost if et != 3 else 0)
        v = cov * litcost - cost
        if v > bestv:
            bestv, best = v, (j, off, L1, et, eb, L2, cov)
    return best

def edit_eval(data, i, ab, off, L1):
    n, la = len(data), len(ab)
    et, eb, L2 = 0, 0, 0
    if off + L1 < la and i + L1 < n:
        p, q = i + L1, off + L1
        for t, l2 in ((1, cpl(data, p + 1, ab, q + 1, min(n - p - 1, la - q - 1))),
                      (2, cpl(data, p + 1, ab, q, min(n - p - 1, la - q))),
                      (3, cpl(data, p, ab, q + 1, min(n - p, la - q - 1)))):
            if l2 >= 2 and l2 + (t != 3) > L2 + (et in (1, 2)):
                et, L2 = t, l2
        if et:
            eb = data[p]
    cov = L1 + (L2 + (1 if et in (1, 2) else 0) if et else 0)
    return et, eb, L2, cov

def tail_bits(st, ab, off, L1, et, L2, litcost):
    c = 0.0
    if off + L1 < len(ab):
        c += st.eflag.bits(1 if et else 0)
        if et:
            c += st.etype.bits(et - 1) + st.lenB.bits(L2 - 2) + (litcost if et != 3 else 0)
    return c

def enc_tail(st, rc, ab, off, L1, et, eb, L2):
    if off + L1 < len(ab):
        st.eflag.enc(rc, 1 if et else 0)
        if et:
            st.etype.enc(rc, et - 1)
            if et != 3:
                st.lit.enc(rc, ab[off + L1 - 1], eb)
            st.lenB.enc(rc, L2 - 2)

def dec_tail(st, rc, ab, off, L1):
    piece = bytearray(ab[off:off + L1]); et = 0
    if off + L1 < len(ab) and st.eflag.dec(rc):
        et = st.etype.dec(rc) + 1
        if et != 3:
            piece.append(st.lit.dec(rc, ab[off + L1 - 1]))
        L2 = st.lenB.dec(rc) + 2
        q = off + L1 + (0 if et == 2 else 1)
        piece += ab[q:q + L2]
    return piece, et

# ---------------------------------------------------------------- codec
def compress(data, cfg=Config()):
    st = Immune(cfg); rc = RCEnc()
    n = len(data); i = 0; prev = 0; litcost = 6.0
    while i < n:
        best = search(st, data, i, litcost) if i + 3 <= n else None
        sc = st.succ_of()
        if sc is not None:
            k, _, fo = sc; ab = st.pool[k]
            L1 = cpl(data, i, ab, fo, min(n - i, len(ab) - fo))
            fv = -1e9
            if L1 >= 2:
                et, eb, L2, cov = edit_eval(data, i, ab, fo, L1)
                fv = cov * litcost - st.follow[prev].bits(1) - st.lenF.bits(L1 - 2) - tail_bits(st, ab, fo, L1, et, L2, litcost)
            bv = -1e9
            if best:
                bj, bo, bL1, bet, beb, bL2, bcov = best
                bv = bcov * litcost - math.log2(st.total / st.w(bj)) - 4 - st.follow[prev].bits(0)
            if fv > 0 and fv >= bv:
                st.follow[prev].enc(rc, 1); st.lenF.enc(rc, L1 - 2)
                enc_tail(st, rc, ab, fo, L1, et, eb, L2)
                st.after_match(k, bytes(data[i:i + cov]), bool(et), fo)
                i += cov; prev = 1; st.pos = i; st.maybe_decay(); continue
            st.follow[prev].enc(rc, 0)
        if best:
            j, off, L1, et, eb, L2, cov = best
            ab = st.pool[j]
            st.mtype[prev].enc(rc, 1)
            rc.encode(st.fen.prefix(j), st.w(j), st.total)
            if off == 0:
                st.offzero.enc(rc, 0)
            else:
                st.offzero.enc(rc, 1); st.offlen.enc(rc, off - 1)
            st.lenA.enc(rc, L1 - 3)
            if off + L1 < len(ab):
                st.eflag.enc(rc, 1 if et else 0)
                if et:
                    st.etype.enc(rc, et - 1)
                    if et != 3:
                        st.lit.enc(rc, ab[off + L1 - 1], eb)
                    st.lenB.enc(rc, L2 - 2)
            st.after_match(j, bytes(data[i:i + cov]), bool(et), off)
            i += cov; prev = 1
        else:
            st.mtype[prev].enc(rc, 0)
            b = st.lit.enc(rc, data[i - 1] if i else 0, data[i])
            litcost = 0.98 * litcost + 0.02 * b
            st.after_lit(data[i]); i += 1; prev = 0
        st.pos = i; st.maybe_decay()
    return struct.pack("<I", n) + rc.finish()

def decompress(buf, cfg=Config()):
    n = struct.unpack("<I", buf[:4])[0]
    st = Immune(cfg); rc = RCDec(buf, 4)
    out = bytearray(); prev = 0
    while len(out) < n:
        sc = st.succ_of()
        if sc is not None and st.follow[prev].dec(rc):
            k, _, fo = sc; ab = st.pool[k]
            L1 = st.lenF.dec(rc) + 2
            piece, et = dec_tail(st, rc, ab, fo, L1)
            out += piece; st.after_match(k, bytes(piece), bool(et), fo); prev = 1
            st.pos = len(out); st.maybe_decay(); continue
        if st.mtype[prev].dec(rc):
            j, cum = st.fen.find(rc.getfreq(st.total))
            rc.decode(cum, st.w(j))
            ab = st.pool[j]
            off = 0 if st.offzero.dec(rc) == 0 else st.offlen.dec(rc) + 1
            L1 = st.lenA.dec(rc) + 3
            piece = bytearray(ab[off:off + L1]); et = 0
            if off + L1 < len(ab) and st.eflag.dec(rc):
                et = st.etype.dec(rc) + 1
                if et != 3:
                    piece.append(st.lit.dec(rc, ab[off + L1 - 1]))
                L2 = st.lenB.dec(rc) + 2
                q = off + L1 + (0 if et == 2 else 1)
                piece += ab[q:q + L2]
            out += piece
            st.after_match(j, bytes(piece), bool(et), off); prev = 1
        else:
            b = st.lit.dec(rc, out[-1] if out else 0)
            out.append(b); st.after_lit(b); prev = 0
        st.pos = len(out); st.maybe_decay()
    return bytes(out)

if __name__ == "__main__":
    mode, src, dst = sys.argv[1:4]
    data = open(src, "rb").read()
    open(dst, "wb").write(compress(data) if mode == "c" else decompress(data))
