# Benchmarks

Two scripts time training and prediction of the 3 methods on the example images (400 × 400 pixels, window of 51 × 51 pixels). Each measurement is the shortest of 3 runs, and both scripts write their tables to `benchmarks/results/`, which Git ignores.

```bash
python benchmarks/benchmark.py
Rscript benchmarks/benchmark.R
```

Both take `--output-dir DIR`, `--workers N` (threads, default 4) and `--repeats N`.

## Results of 27 December 2026

Apple M3 Pro, macOS; Python 3.12.12 with NumPy 2.4.2, and R 4.5.2 with `terra` 1.8.93; version 3.0.0 in development.

| Method | Threads | Training (s) | One date (s) | Three dates (s) | Model in memory (MB) |
|---|---|---|---|---|---|
| ubESTARFM | 1 | 1.13 | 2.29 | 5.26 | 57 |
| ubESTARFM | 4 | 0.30 | 0.61 | 1.40 | 57 |
| ESTARFM | 1 | 1.37 | 1.82 | 3.80 | 57 |
| ESTARFM | 4 | 0.36 | 0.48 | 1.01 | 57 |
| STARFM | 1 | 0.01 | 0.93 | 2.83 | 5 |
| STARFM | 4 | 0.01 | 0.25 | 0.77 | 5 |

The table gives the Python times. The R times differ from them by at most 0.06 s, because both packages run the same compiled kernel.

## Reading the numbers

- Training searches the similar pixels of every pixel and stores them, one bit per pixel of the window. Its time and the size of the model grow with the number of pixels times the area of the window. STARFM searches while it predicts, so its training only calculates the thresholds.
- A model of ubESTARFM or ESTARFM holds 326 bytes per pixel for a window of 51 × 51 pixels, beside the 4 training images: about 330 MB for an image of 1,000 × 1,000 pixels.
- Prediction time grows with the number of target dates. Several dates in one call share the decoding of the similar pixels.
