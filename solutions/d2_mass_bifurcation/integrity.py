"""SHA-256 check of the 445 / 575 / 627 baselines (followup_d2.integrity). Writes data/integrity.json."""
import collections

from certify_points import *

if __name__ == "__main__":
    r = fu.integrity()
    new = r.pop("new_files_outside")
    r["new_files_by_folder"] = dict(collections.Counter("/".join(p.split("/")[:2]) for p in new))
    r["DMIN_TOL"] = next(l.strip() for l in (ROOT / "verifier/verify_hp.py").read_text(encoding="utf-8").splitlines() if l.startswith("DMIN_TOL"))
    (HERE / "data/integrity.json").write_text(json.dumps(r, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(r, indent=1))
