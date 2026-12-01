from pathlib import Path
import hashlib
root=Path(__file__).resolve().parents[1]
paths=[root/p for p in ["core-cpp/include/perfshift_core.hpp","r-pkg/inst/include/perfshift_core.hpp","python-pkg/include/perfshift_core.hpp"]]
hashes=[hashlib.sha256(p.read_bytes()).hexdigest() for p in paths]
assert len(set(hashes))==1,dict(zip(map(str,paths),hashes))
print("Shared header copies agree:",hashes[0])
