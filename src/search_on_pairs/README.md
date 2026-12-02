# src/search_on_pairs — the search on pairs (paper, Sections 3.5–3.6)

The Python package `search_on_pairs` (this directory on `PYTHONPATH`): Algorithm 3.9 (`nearby`), the components
of B(G′, G_h) of Lemma 3.10 (`blocks`), the exact realizability test with dependences (3.5) (`gate`), recentering
(`recentre`), the further SAT search of Section 4.4 (`blocksat`), Algorithm 3.11 (`pairs`) and the checks of
Proposition 3.6 (`certify`). The table relating the paper to the modules, the commands and the limits are in
[docs/SEARCH_ON_PAIRS.md](../../docs/SEARCH_ON_PAIRS.md).

```bash
pip install numpy scipy highspy python-sat
PYTHONPATH=src/search_on_pairs python3 -m search_on_pairs --help
```
