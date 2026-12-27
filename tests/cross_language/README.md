# Cross-language tests

`test_cross_language.py` runs every method and both gap fillers on the example images in R (`run_r_fixture.R`) and in Python, and requires the results to agree within 10⁻⁹. It also compares a gap filling on an hourly time axis and the reading of a file of whole numbers with a scale and an offset. Both packages compile the same C++ kernel, so this test guards the 2 bindings: the order of rows and columns, the options and the handling of missing values. ubESTARFM is also compared with the fused image of the 2023 release.

Install both packages first, then run the test from the repository root:

```bash
python -m pip install -e '.[test]'
R CMD INSTALL r
python -m pytest tests/cross_language -v
```

The test is skipped when `Rscript` or the R package is missing. `compare_outputs.py` compares any 2 GeoTIFFs from the command line.
