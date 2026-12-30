from pathlib import Path
import hashlib
import sys

src=Path(sys.argv[1])
files={
    "card.cpp": "7fba2d9c3ba8c7c75e9b3bda0c324df0f4229148850f16f0d209ec50f9ccf402",
    "clip.h": "7375a091bb0b8c6cf3cdd49366763ffab51ae9bae5347dec50faa56aa9ddd2e8",
    "device.h": "8abf1b29367bd355852c3b0666c4ea5452bb084f971628b4352427853a204dbe",
    "law.hpp": "694215a73b1152525b3556b1a443742ce05a2d73fbf4de7fbf0d5b3ea413c6a4",
    "interval.h": "aeaea7115f7fe68d2779ca42ce5661b41009d39e3b8892d767f815d1d08b3d60",
    "jet.hpp": "16d6d3758c09c94b242c169624983fd4ece62d374ba50e3a0f07bbccaba68e30",
}
for name,digest in files.items():
    if hashlib.sha256((src/name).read_bytes()).hexdigest()!=digest:
        raise SystemExit("unexpected source "+name)
if hashlib.sha256(Path(sys.argv[2]).read_bytes()).hexdigest()!="c9ed2e513523c57a76912a35b2860cb85e4aaa3402b69757d84efa9cc2fb8410":
    raise SystemExit("unexpected model file")
