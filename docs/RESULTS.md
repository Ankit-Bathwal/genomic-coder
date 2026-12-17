# Results

All numbers are in bits per byte (lower is better). Every result was round-trip verified as lossless. Hardware: 2-core cloud VM, gcc -O2.

## Data

| File | Size | Source |
|---|---|---|
| app.log | 400 KB | Synthetic service logs: timestamps, request IDs, IPs, paths, latencies |
| events.jsonl | 400 KB | Synthetic JSON event stream |
| txn.csv | 400 KB | Synthetic transaction records |
| python_src.py | 400 KB | Real: the Python 3.13 standard library source |
| licenses.txt | 237 KB | Real: English licence texts from Debian's common-licenses |

Three of the five files are synthetic, so the results on them may be optimistic. Standard corpora (Silesia, enwik8) should be run next.

## Genomic Coder vs standard compressors

| | app.log | events.jsonl | licenses.txt | python_src.py | txn.csv |
|---|---|---|---|---|---|
| **GC** | **0.764** | **0.371** | **1.192** | **1.321** | **0.763** |
| bz2 -9 | 1.015 | 0.463 | 1.567 | 1.569 | 1.114 |
| brotli 11 | 1.105 | 0.546 | 1.367 | 1.515 | 1.414 |
| xz -9e | 1.159 | 0.571 | 1.468 | 1.566 | 1.389 |
| zstd -19 | 1.143 | 0.566 | 1.511 | 1.604 | 1.437 |
| zlib -9 | 1.406 | 0.692 | 1.851 | 1.813 | 1.673 |

Compared with the best standard compressor on each file, GC's output is 25% smaller on app.log, 20% on events.jsonl, 13% on licenses.txt, 13% on python_src.py and 32% on txn.csv.

## Ablations: does each biological mechanism matter?

| GC with… | app.log | events.jsonl | licenses.txt | python_src.py | txn.csv |
|---|---|---|---|---|---|
| everything on | **0.764** | **0.371** | **1.192** | **1.321** | **0.763** |
| no reading frames (`-nf`) | 0.862 | 0.412 | 1.222 | 1.356 | 0.841 |
| no regulation (`-nr`) | 0.851 | 0.398 | 1.256 | 1.404 | 0.834 |
| no proofreading (`-np`) | 0.776 | 0.386 | 1.211 | 1.345 | 0.778 |
| no replay (`-nm`) | 0.776 | 0.372 | 1.413 | 1.451 | 0.771 |

Every mechanism helps:

- **Reading frames** are worth about 10% on structured records (logs and CSV) and 2–3% on prose and code.
- **Regulation** is worth about 5–10% everywhere.
- **Replay** matters most for prose and code, about 9–16%, because they repeat long phrases. It matters little for random-ID records.
- **Proofreading** is a steady 1.5–4%.

## The failed first design: Clonal Selection Coding (CSC)

CSC (`prototype/csc.py`, pure Python) modeled the adaptive immune system. It kept a pool of byte-string "antibodies". Matches increased an antibody's abundance, which also set its coding probability. Near-miss matches spawned mutants, frequently used clones became slowly decaying memory cells, and unused clones were deleted.

| | app.log | events.jsonl | licenses.txt | python_src.py | txn.csv |
|---|---|---|---|---|---|
| CSC | 1.583 | 0.836 | 2.433 | 2.309 | 1.978 |
| CSC without mutation | 1.574 | 0.829 | 2.432 | 2.300 | 1.967 |
| CSC without abundance coding | 1.550 | 0.814 | 2.420 | 2.273 | 1.952 |
| CSC without memory tier | 1.569 | 0.830 | 2.417 | 2.280 | 1.964 |
| CSC without epitope spreading | 1.586 | 0.843 | 2.444 | 2.310 | 1.980 |
| zlib -9 (for reference) | 1.406 | 0.692 | 1.851 | 1.813 | 1.673 |

**Why it lost:**

- About 34% of the output went to naming which antibody matched, and about 52% to offsets, lengths and flags.
- Matches averaged only 8–16 bytes, because they couldn't run past the end of an antibody.
- On this data, how recently a pattern was seen predicted reuse better than how often it was seen, which is why abundance coding hurt.
- xz already has "rep matches", which resume a match after a single changed byte. That covers most of what hypermutation was meant to do.

**Lesson:** copying the *search mechanism* of a biological system gave nothing new. Copying *what nature stores*, a generator plus surprises, is what worked.
