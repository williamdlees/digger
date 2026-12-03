# Digger
A toolkit for the automatic annotation of V,D and J genes and associated features in IG receptor genomic loci.

For more details, please see the [documentation](https://williamdlees.github.io/digger/index.html).

## Tests

Install the package and NCBI BLAST+ (including `blastn` and `makeblastdb`), then run:

```console
python -m unittest discover -s tests -p "test_*.py" -v
python tests/check_speedups.py
```

GitHub Actions runs these offline tests on pushes and pull requests.

