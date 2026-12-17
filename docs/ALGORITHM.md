# Genomic Coder: algorithm

## 1. Principle: store the generator, not the data

Dictionary compressors (LZ77, LZW and their descendants) store or point back to earlier copies of the data. Nature mostly doesn't:

- **The genome** is about 750 MB, yet it builds a brain with roughly 100 trillion synapses. It can't list that wiring. It encodes growth rules that regenerate it (Zador's "genomic bottleneck").
- **Memory** is reconstructive. The brain keeps a model plus the details that broke its expectations, and rebuilds the rest when it recalls something.

GC applies this to lossless compression. The encoder and decoder run the same fixed predictor. For each bit, the predictor gives a probability that the bit is 1, and an arithmetic coder spends about `-log2(p)` bits on what actually happened. Bits that were predicted well cost almost nothing. Only the surprises cost real space. The decoder rebuilds the data by running the same predictor and reading the surprises back.

## 2. Architecture

```
            per-bit context
                  │
   ┌──────────────┼───────────────────────────────────────┐
   │   "genes": 9 hashed context models + replay model     │  -> 10 probabilities
   └──────────────┬───────────────────────────────────────┘
                  │ stretch(p) = ln(p/(1-p))
          ┌───────┴────────┐
          │  mixer A       │  weight set chosen by partial byte          (regulation)
          │  mixer B       │  weight set chosen by field × replay state  (regulation)
          └───────┬────────┘
                  │ average in the logistic domain
          ┌───────┴────────┐
          │  APM order-1   │  proofreading
          │  APM order-2   │
          └───────┬────────┘
                  │ p (12-bit)
          binary arithmetic coder  ->  output bytes
```

### 2.1 Genes: adaptive context models

Each model maps a context hash plus the bits already seen in the current byte (`c0`) to a 16-bit probability in a table of 2^22 entries. After each bit, the probability moves toward the observed bit at a rate of `1/(n+1.5)`, where `n` is a confidence count capped at 60. New contexts therefore learn quickly, and established ones settle down.

### 2.2 Overlapping reading frames

Some viruses read one DNA sequence in several frames to make several proteins. GC reads the same input in nine frames at once:

| # | Frame | Context hashed |
|---|---|---|
| 0–5 | Byte orders 0, 1, 2, 3, 4, 6 | The previous k bytes |
| 6 | Word | Hash of the current word + the previous word (letters only, case folded) |
| 7 | Column | The byte at the same column in the previous line + the previous byte |
| 8 | Field | The field index in the current line (separators `, \t ; \| = : space "`), the position in the field and the previous 2 bytes |

The column and field frames let GC recognise that byte 23 of every log line is part of a timestamp, or that field 5 of a CSV row is a category. A plain byte-order model can't see that structure.

### 2.3 Hippocampal replay: the match model

A table maps a hash of the last 6 bytes to the position where that context last occurred. When there is a match, GC predicts that the next byte is the one that followed last time. This continues while the prediction keeps being right, and the match length keeps growing. How much to trust the replay is itself learned, using an adaptive table indexed by (bucketed match length, predicted bit). This is the only component that refers back to past data, and it only *proposes* a byte. The mixer decides how much weight that proposal gets.

### 2.4 Gene regulation: context-selected mixing

The 10 model outputs (plus a bias) are converted to the logistic domain and combined by two online logistic-regression mixers. Each mixer has many weight sets, and the current context chooses which set is used, the way promoters switch genes on and off by cell type:

- **Mixer A** has 256 weight sets, selected by the bits seen so far in the current byte.
- **Mixer B** has 128 weight sets, selected by the replay state (none, short, medium or long) × the field index (0–31).

The two mixer outputs are averaged in the logistic domain. Weights are updated by gradient descent on coding cost, `w += lr · (bit − p) · x`, with a learning rate that starts at 0.02 and decays toward 0.004.

### 2.5 Proofreading: adaptive probability maps

DNA polymerase checks each base it adds. GC runs the mixed probability through two APMs (also known as secondary symbol estimation), each a table of 33 interpolated buckets:

- one indexed by the previous byte and the partial byte (65,536 contexts)
- one indexed by a hash of the previous 2 bytes and the partial byte (65,536 contexts)

The final probability is `(2·p_mix + p_apm1 + p_apm2) / 4`.

### 2.6 Arithmetic coder

A 32-bit binary arithmetic coder in the lpaq style, with 12-bit probabilities clamped to the range [1, 4095].

## 3. File format

```
offset 0   uint32 little-endian   original length n
offset 4   arithmetic-coded bitstream (8·n bits, most significant bit first), ending with 4 flush bytes
```

There is no model state or dictionary in the file. The decoder regenerates everything.

## 4. Complexity

- **Memory:** about 9 × 2^22 × 3 bytes ≈ 113 MB for the gene tables, plus 4 MB for the replay index, plus about 66 KB per 1,000 mixer weights. Encoder and decoder use the same amount.
- **Time:** O(n · models) per bit, with one random table access per model per bit. That gives about 150–300 KB/s on one core, the same in both directions.
- **Determinism:** the mixers use `float`. The encoder and decoder must be built from the same source with the same compiler flags. Don't use `-ffast-math`.

## 5. Design history

The first attempt, Clonal Selection Coding (`prototype/csc.py`), copied the adaptive immune system: a pool of stored byte-string "antibodies" that multiplied, mutated and decayed. It lost to zlib, because naming which stored chunk matched cost more than LZ77's back-references. Its abundance, mutation and memory-tier mechanisms each made compression slightly worse. That failure led to this design: copy what nature *stores* (a generator plus surprises), not how one of its systems *searches*. See [RESULTS.md](RESULTS.md).

## 6. Ideas to try next

- Learn the field separators from the data instead of using a fixed set.
- Represent each context's history as a bit-history state machine instead of a single probability, as lpaq does.
- Run a second pass that compresses with fixed weights pre-trained on the first pass ("sleep consolidation").
- Use SIMD for the mixer dot products, and process several streams in parallel.
