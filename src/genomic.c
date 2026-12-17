/*
 Genomic Coder (GC) - a predictive compressor modeled on how DNA and the brain store information.

 Nature stores a GENERATOR plus SURPRISES rather than the data itself. GC does the same:
 a small fixed "genome" of prediction rules predicts each next bit, and only the
 prediction error (the surprise) is written, via a binary arithmetic coder.

 Biology -> algorithm
   Genome = compact rule set      -> 10 small predictive models; no data dictionary is stored
   Overlapping reading frames     -> the same bytes are read in several frames at once:
                                     byte orders 0-6, word frame, column frame (same position
                                     in the previous line), field frame (Nth field of a record)
   Gene regulation (promoters)    -> which models are trusted depends on context: mixer weight
                                     sets are switched by partial byte, field position and
                                     whether a replay is active
   Hippocampal replay             -> a match model that replays what followed the last
                                     occurrence of the current context
   Polymerase proofreading        -> adaptive probability maps (APM/SSE) correct the mixer's
                                     systematic errors
 This is a context-mixing design in the PAQ/lpaq tradition; the record "frames" and the
 regulated mixer selection are the biology-driven choices.

 Build:  make   (or: gcc -O2 -o genomic src/genomic.c -lm)
 Use:    genomic c|d in out [-nf no frames] [-nr no regulation] [-np no proofreading] [-nm no replay]
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <ctype.h>

typedef uint8_t U8; typedef uint16_t U16; typedef uint32_t U32; typedef uint64_t U64;

static int F_frames = 1, F_reg = 1, F_proof = 1, F_replay = 1;

/* ---------- squash / stretch (12-bit probabilities, stretch domain +-2047) */
static int sq_t[4096], st_t[4096];
static int squash(int d) { if (d > 2047) d = 2047; if (d < -2047) d = -2047; return sq_t[d + 2048]; }
static int stretch(int p) { return st_t[p]; }
static void init_tables(void) {
    for (int i = 0; i < 4096; i++) {
        int v = (int)(4096.0 / (1.0 + exp(-(i - 2048) / 256.0)));
        sq_t[i] = v < 1 ? 1 : v > 4095 ? 4095 : v;
    }
    int pi = 0;
    for (int x = -2047; x <= 2047; x++) {
        int v = squash(x);
        for (int j = pi; j <= v; j++) st_t[j] = x;
        pi = v + 1;
    }
    for (int j = pi; j < 4096; j++) st_t[j] = 2047;
}

/* ---------- adaptive counters (the "genes") */
#define TB 22
#define TSIZE (1u << TB)
#define LIMIT 60
static int rtab[256];
typedef struct { U16 *p; U8 *n; } Gene;
static void gene_init(Gene *g, U32 size) {
    g->p = malloc(size * sizeof(U16)); g->n = calloc(size, 1);
    for (U32 i = 0; i < size; i++) g->p[i] = 32768;
}
static inline int gene_p(Gene *g, U32 i) { int p = g->p[i] >> 4; return p < 1 ? 1 : p > 4095 ? 4095 : p; }
static inline void gene_upd(Gene *g, U32 i, int bit) {
    int pv = g->p[i], n = g->n[i];
    pv += (((bit ? 65535 : 0) - pv) * rtab[n]) >> 16;
    g->p[i] = (U16)pv; if (n < LIMIT) g->n[i]++;
}

/* ---------- APM: proofreading stage */
typedef struct { U16 *t; int idx; } APM;
static void apm_init(APM *a, int n) {
    a->t = malloc(n * 33 * sizeof(U16));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < 33; j++) a->t[i * 33 + j] = squash((j - 16) * 128) * 16;
}
static int apm_p(APM *a, int pr, int cx) {
    int s = stretch(pr) + 2048, lo = s >> 7, w = s & 127;
    a->idx = cx * 33 + lo + (w >> 6);
    return (a->t[cx * 33 + lo] * (128 - w) + a->t[cx * 33 + lo + 1] * w) >> 11;
}
static void apm_upd(APM *a, int bit) {
    int g = (bit << 16) + (bit << 5) - bit - bit;
    a->t[a->idx] += (g - a->t[a->idx]) >> 6;
}

/* ---------- mixer: gene regulation */
#define NI 12
typedef struct { int nsets; float *w; float x[NI]; int sel; float pr; float dot; } Mixer;
static void mixer_init(Mixer *m, int nsets) {
    m->nsets = nsets; m->w = malloc(sizeof(float) * nsets * NI);
    for (int i = 0; i < nsets * NI; i++) m->w[i] = 0.25f;
}
static float mixer_dot(Mixer *m, int sel) {
    m->sel = sel; float *w = m->w + sel * NI, s = 0;
    for (int i = 0; i < NI; i++) s += w[i] * m->x[i];
    if (s > 7.99f) s = 7.99f; if (s < -7.99f) s = -7.99f;
    m->dot = s; m->pr = 1.0f / (1.0f + expf(-s));
    return s;
}
static void mixer_upd(Mixer *m, int bit, float lr) {
    float err = (bit - m->pr) * lr, *w = m->w + m->sel * NI;
    for (int i = 0; i < NI; i++) w[i] += err * m->x[i];
}

/* ---------- predictor */
#define NM 9           /* hashed context models */
#define MTB 20
typedef struct {
    U8 *buf; U32 pos;
    int c0, bitpos; U32 c4;
    U64 H[NM]; U32 idx[NM]; Gene g[NM];
    /* frames */
    U32 line_start, prev_start, prev_len, wh, pw; int field, fpos;
    /* replay */
    U32 *mt, mptr, mlen; int midx; Gene msm;
    Mixer m1, m2; APM a1, a2; int pmix, pr;
    float lr;
} Pred;

static inline U64 hsh(U64 a, U64 b) { return (a * 0x9E3779B97F4A7C15ULL) ^ (b + 0x632BE59BD9B4E019ULL + (a << 6) + (a >> 2)); }
static int is_sep(int c) { return c == ',' || c == '\t' || c == ';' || c == '|' || c == '=' || c == ':' || c == ' ' || c == '"'; }

static void pred_init(Pred *P, U32 n) {
    memset(P, 0, sizeof *P);
    P->buf = calloc(n + 8, 1); P->c0 = 1;
    for (int i = 0; i < NM; i++) gene_init(&P->g[i], TSIZE);
    gene_init(&P->msm, 64);
    P->mt = calloc(1u << MTB, sizeof(U32));
    mixer_init(&P->m1, 256); mixer_init(&P->m2, 4 * 32);
    apm_init(&P->a1, 65536); apm_init(&P->a2, 65536);
    P->lr = 0.02f;
    for (int i = 0; i < NM; i++) P->H[i] = hsh(i + 1, 0);
}

static int predict(Pred *P) {
    int k = 0;
    for (int i = 0; i < NM; i++) {
        int active = F_frames || i < 6;
        if (!active) { P->m1.x[k] = P->m2.x[k] = 0; k++; continue; }
        U32 ix = (U32)((hsh(P->H[i], P->c0) * 0xD6E8FEB86659FD93ULL) >> (64 - TB));
        P->idx[i] = ix;
        float x = stretch(gene_p(&P->g[i], ix)) / 256.0f;
        P->m1.x[k] = P->m2.x[k] = x; k++;
    }
    /* replay input */
    P->midx = -1; float xm = 0;
    if (F_replay && P->mlen > 0) {
        int eb = P->buf[P->mptr];
        if (((eb | 256) >> (8 - P->bitpos)) == P->c0) {
            int eBit = (eb >> (7 - P->bitpos)) & 1;
            int b = P->mlen < 16 ? P->mlen : 16 + ((P->mlen - 16) >> 4 > 15 ? 15 : (P->mlen - 16) >> 4);
            P->midx = b * 2 + eBit;
            xm = stretch(gene_p(&P->msm, P->midx)) / 256.0f;
        }
    }
    P->m1.x[k] = P->m2.x[k] = xm; k++;
    P->m1.x[k] = P->m2.x[k] = 0.5f; k++;          /* bias */
    for (; k < NI; k++) P->m1.x[k] = P->m2.x[k] = 0;
    /* regulation: which weight set is expressed */
    int s1 = F_reg ? P->c0 : 0;
    int mb = P->midx < 0 ? 0 : P->mlen < 16 ? 1 : P->mlen < 32 ? 2 : 3;
    int s2 = F_reg ? mb * 32 + P->field : 0;
    float d = (mixer_dot(&P->m1, s1) + mixer_dot(&P->m2, s2)) * 0.5f;
    int pr = squash((int)(d * 256));
    P->pmix = pr;
    if (F_proof) {
        int c1 = P->c4 & 255;
        int p1 = apm_p(&P->a1, pr, P->c0 | (c1 << 8));
        int p2 = apm_p(&P->a2, pr, (int)((hsh(P->c4 & 0xFFFF, P->c0) >> 20) & 0xFFFF));
        pr = (2 * pr + p1 + p2 + 2) >> 2;
    }
    if (pr < 1) pr = 1; if (pr > 4095) pr = 4095;
    return P->pr = pr;
}

static void byte_update(Pred *P, int c) {
    P->buf[P->pos++] = (U8)c; P->c4 = (P->c4 << 8) | c;
    /* frames */
    if (c == '\n') { P->prev_start = P->line_start; P->prev_len = P->pos - P->line_start; P->line_start = P->pos; P->field = 0; P->fpos = 0; }
    else if (is_sep(c)) { if (P->field < 31) P->field++; P->fpos = 0; }
    else if (P->fpos < 15) P->fpos++;
    if (isalpha(c)) P->wh = (P->wh + tolower(c) + 1) * 0x3F1u;
    else if (P->wh) { P->pw = P->wh; P->wh = 0; }
    U32 col = P->pos - P->line_start;
    int above = col < P->prev_len ? P->buf[P->prev_start + col] : 0;
    U64 o6 = P->pos >= 6 ? ((U64)P->buf[P->pos - 5] << 32) | ((U64)P->buf[P->pos - 6] << 40) : 0;
    P->H[0] = hsh(1, 0);
    P->H[1] = hsh(2, P->c4 & 0xFF);
    P->H[2] = hsh(3, P->c4 & 0xFFFF);
    P->H[3] = hsh(4, P->c4 & 0xFFFFFF);
    P->H[4] = hsh(5, P->c4);
    P->H[5] = hsh(6, P->c4 | o6);
    P->H[6] = hsh(7, hsh(P->wh, P->pw));                               /* word frame */
    P->H[7] = hsh(8, (U64)above << 16 | (P->c4 & 0xFF) << 8 | (col > 255 ? 255 : col) * 0); /* column frame */
    P->H[8] = hsh(9, (U64)P->field << 24 | (U64)P->fpos << 16 | (P->c4 & 0xFFFF));        /* field frame */
    /* replay */
    if (P->mlen > 0 && P->buf[P->mptr] == c) { P->mlen++; P->mptr++; if (P->mlen > 65535) P->mlen = 65535; }
    else P->mlen = 0;
    if (P->pos >= 6) {
        U64 h = 0; for (int i = 1; i <= 6; i++) h = h * 0x100000001B3ULL + P->buf[P->pos - i] + 1;
        U32 hi = (U32)((h * 0x9E3779B97F4A7C15ULL) >> (64 - MTB));
        if (P->mlen == 0) {
            U32 cand = P->mt[hi];
            if (cand > 0) {
                U32 l = 0;
                while (l < 32 && l < cand && P->buf[cand - 1 - l] == P->buf[P->pos - 1 - l]) l++;
                if (l >= 6) { P->mlen = l; P->mptr = cand; }
            }
        }
        P->mt[hi] = P->pos;
    }
}

static void update(Pred *P, int bit) {
    for (int i = 0; i < NM; i++) if (F_frames || i < 6) gene_upd(&P->g[i], P->idx[i], bit);
    if (P->midx >= 0) gene_upd(&P->msm, P->midx, bit);
    mixer_upd(&P->m1, bit, P->lr); mixer_upd(&P->m2, bit, P->lr);
    if (F_proof) { apm_upd(&P->a1, bit); apm_upd(&P->a2, bit); }
    if (P->lr > 0.004f) P->lr *= 0.999999f;
    P->c0 = (P->c0 << 1) | bit; P->bitpos++;
    if (P->bitpos == 8) { byte_update(P, P->c0 & 255); P->c0 = 1; P->bitpos = 0; }
}

/* ---------- arithmetic coder */
int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: genomic c|d in out [-nf -nr -np -nm]\n"); return 1; }
    for (int i = 4; i < argc; i++) {
        if (!strcmp(argv[i], "-nf")) F_frames = 0;
        if (!strcmp(argv[i], "-nr")) F_reg = 0;
        if (!strcmp(argv[i], "-np")) F_proof = 0;
        if (!strcmp(argv[i], "-nm")) F_replay = 0;
    }
    init_tables();
    for (int i = 0; i < 256; i++) rtab[i] = (int)(65536.0 / (i + 1.5));
    FILE *in = fopen(argv[2], "rb"), *out = fopen(argv[3], "wb");
    if (!in || !out) { perror("open"); return 1; }
    fseek(in, 0, SEEK_END); long sz = ftell(in); fseek(in, 0, SEEK_SET);
    U8 *data = malloc(sz + 1); if (fread(data, 1, sz, in) != (size_t)sz) return 1;
    Pred *P = malloc(sizeof(Pred));
    U32 x1 = 0, x2 = 0xFFFFFFFF, x = 0;
    if (argv[1][0] == 'c') {
        U32 n = (U32)sz; fwrite(&n, 4, 1, out);
        pred_init(P, n);
        for (U32 i = 0; i < n; i++)
            for (int j = 7; j >= 0; j--) {
                int bit = (data[i] >> j) & 1, p = predict(P);
                U32 xm = x1 + (U32)(((U64)(x2 - x1) * p) >> 12);
                if (bit) x2 = xm; else x1 = xm + 1;
                update(P, bit);
                while (((x1 ^ x2) & 0xFF000000) == 0) { fputc(x2 >> 24, out); x1 <<= 8; x2 = (x2 << 8) | 255; }
            }
        for (int k = 0; k < 4; k++) { fputc(x1 >> 24, out); x1 <<= 8; }
    } else {
        U32 n; memcpy(&n, data, 4); long ip = 4;
        pred_init(P, n);
        for (int k = 0; k < 4; k++) x = (x << 8) | (ip < sz ? data[ip++] : 0);
        for (U32 i = 0; i < n; i++) {
            int c = 0;
            for (int j = 7; j >= 0; j--) {
                int p = predict(P);
                U32 xm = x1 + (U32)(((U64)(x2 - x1) * p) >> 12);
                int bit = x <= xm;
                if (bit) x2 = xm; else x1 = xm + 1;
                update(P, bit); c = (c << 1) | bit;
                while (((x1 ^ x2) & 0xFF000000) == 0) { x1 <<= 8; x2 = (x2 << 8) | 255; x = (x << 8) | (ip < sz ? data[ip++] : 0); }
            }
            fputc(c, out);
        }
    }
    fclose(out); return 0;
}
