# test/

| file | what it tests | run |
|---|---|---|
| `test_verifier.py` | the certificate verifier: every document of dimensions 1 to 5 and the 18 documents of `BEYOND_HPPS.tsv` (dimensions 6 and 7) pass; altered documents fail | `python3 test/test_verifier.py` |
| `runtests.jl` with `hpps.jl`, `portfolio.jl`, `direct.jl` | the Julia package: the projection engine and the direct criterion, the structural constructions, direct certificates (T(3,4) from `transportation/t34`) | `julia --project=. -e 'using Pkg; Pkg.test()'` |
