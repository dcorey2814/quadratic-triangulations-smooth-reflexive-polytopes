"""qtn self-test: the engine's tables and the score of a known state (run by the job preamble)."""
import sys, os, time
from pathlib import Path
HERE = Path(__file__).resolve().parent
import qtn, search
t0 = time.time()
case = os.environ.get("QTN_SELFTEST_CASE")
cases = Path(os.environ.get("QTN_CASE_DIR", HERE / "cases"))
if case is None:
    cands = sorted(cases.glob("proofs/*.terminal.json"))
    if not cands: print("selftest: no cases found (QTN_CASE_DIR), skipped"); sys.exit(0)
    case = cands[0].name.split(".terminal")[0]
PROB = search.setup(str(cases / "proofs" / f"{case}.terminal.json"))
eng = qtn.Engine(); eng.set_heights(search.load_heights(cases / "proofs" / f"{case}.rut_certificate.json.gz")); st = eng.load()
assert st == 0 and eng.missing == 0 and eng.illegal == 0, (st, eng.missing, eng.illegal)
assert eng.check() == 0
print(f"selftest {case}: N={qtn.N} NF={qtn.NF} NT={qtn.NT} excess={eng.excess} ok ({time.time()-t0:.1f}s)")
