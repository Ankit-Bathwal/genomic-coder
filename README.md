# Genomic Coder

A lossless compressor modeled on the way nature stores information.

DNA doesn't hold a picture of the body it builds. About 20,000 genes encode *rules* that grow 37 trillion cells and around 100 trillion synapses. The brain works in a similar way: it keeps the gist plus a few details, and rebuilds the rest when it recalls something. In both cases nature stores **a generator plus surprises**, not the data itself.

The Genomic Coder (GC) follows the same principle. A small, fixed "genome" of prediction rules predicts every next bit. Only the prediction error is written to the output, using a binary arithmetic coder. No dictionary of past data is ever transmitted.

## Results

Compressed size in bits per byte (lower is better):

| File | GC | bz2 -9 | brotli 11 | xz -9e | zstd -19 | zlib -9 |
|---|---|---|---|---|---|---|
| app.log (synthetic) | **0.764** | 1.015 | 1.105 | 1.159 | 1.143 | 1.406 |
| events.jsonl (synthetic) | **0.371** | 0.463 | 0.546 | 0.571 | 0.566 | 0.692 |
| txn.csv (synthetic) | **0.763** | 1.114 | 1.414 | 1.389 | 1.437 | 1.673 |
| python_src.py (real) | **1.321** | 1.569 | 1.515 | 1.566 | 1.604 | 1.813 |
| licenses.txt (real) | **1.192** | 1.567 | 1.367 | 1.468 | 1.511 | 1.851 |

GC's output is 13–32% smaller than the best standard compressor on every file, and the gap is largest on structured records (logs and CSV). Every result was round-trip verified as lossless. See [docs/RESULTS.md](docs/RESULTS.md) for the ablation study and the earlier design that failed.

**Trade-off:** GC runs at about 150–300 KB/s in each direction, which is orders of magnitude slower than zstd. It suits archival or cold storage, not hot paths.

## Quick start

```sh
make                                   # builds ./genomic
./genomic c input.csv input.gc         # compress
./genomic d input.gc restored.csv      # decompress
```

Ablation flags, for research:
`-nf` turns off the reading frames, `-nr` turns off regulation, `-np` turns off proofreading and `-nm` turns off replay. The same flags must be passed when compressing and when decompressing.

Reproduce the benchmark:

```sh
pip install zstandard brotli
make bench
```

## How it works

| Biology | In GC |
|---|---|
| Genome as a compact generator | 10 small adaptive predictive models; no stored data dictionary |
| Overlapping reading frames | The same bytes are read in several frames: byte orders 0–6, word, column (same position in the previous line) and field (Nth field of a record) |
| Gene regulation | The context decides which models are trusted: mixer weight sets are switched by partial byte, field position and replay state |
| Hippocampal replay | A match model that replays what followed the last occurrence of the current context |
| Polymerase proofreading | Adaptive probability maps (APM/SSE) correct the mixer's systematic errors |

The full design is in [docs/ALGORITHM.md](docs/ALGORITHM.md).

## Repository layout

```
src/genomic.c          the codec (single file, C99)
bench/gen_data.py      builds the 5 benchmark files into ./data
bench/bench.py         GC + ablations vs zlib, bz2, xz, zstd, brotli
docs/ALGORITHM.md      design and file format
docs/RESULTS.md        results, ablations and lessons learned
prototype/csc.py       Clonal Selection Coding, the first (failed) immune-system design
prototype/bench_csc.py its benchmark
```

## Prior work

GC belongs to the context-mixing family, alongside PAQ, lpaq and cmix. The biology determined which components to build, especially the record-aware reading frames and the regulated mixer selection, but the general technique is established. Top context-mixing compressors such as cmix and paq8px will compress smaller than GC, at even lower speed.

## Status

GC is a research prototype. The file format is not stable, and the encoder and decoder must be built from the same source.

## License

MIT. See [LICENSE](LICENSE).
