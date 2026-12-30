"""One offline replay. Run with python3 replay.py path/to/45nm_HP.pm."""
from fractions import Fraction
import hashlib
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
DEVICE = ROOT / "device"
PY = [sys.executable, "-I", "-B"]
FLAGS = ["-std=c++17", "-O2", "-fno-fast-math", "-ffp-contract=off"]


def check(ok, reason):
    if not ok:
        raise SystemExit(reason)


def arithmetic(model, params):
    # Exact checks for the real decimal model and elementary reductions.
    F = Fraction
    def inside(x, word):
        v = float(word)
        return F(math.nextafter(v, -math.inf)) < x < F(math.nextafter(v, math.inf))

    entries = re.split(r"(?im)^\.model\s+", model.read_text("ascii"))[1:]
    values = [dict(re.findall(r"(\w+)\s*=\s*(\S+)", s.lower())) for s in entries]
    lines = params.read_text("ascii").splitlines()[1:]
    check(len(values) == 2 and len(lines) == 81, "unexpected parameter count")
    for line in lines:
        key, n, p = re.fullmatch(r"B (\w+)=dec\(nmos\?([^:]+):([^)]+)\);", line).groups()
        for table, word in zip(values, (n, p)):
            check(inside(F(table[key]), word), "card decimal " + key)

    # ln(2) = 2 atanh(1/3). Use positive and alternating series for
    # the two constants to avoid relying on a system transcendental.
    x = F(1, 3)
    lower = sum(2*x**k/k for k in range(1, 50, 2))
    upper = lower + 2*x**51/(51*(1-x*x))
    check(float.fromhex("0x1.62e42fefa39eep-1") < lower < upper <
          float.fromhex("0x1.62e42fefa39f0p-1"), "log(2) interval")

    def atan_range(n):
        t = sum(F((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(20))
        return t, t + F(1, 41*n**41)
    a, b = atan_range(5)
    c, d = atan_range(239)
    check(all(inside(z, "3.14159265358979323846") for z in (16*a-4*d, 16*b-4*c)),
          "pi interval")
    z = F(.18)
    check(2*F(.35)**17/math.factorial(17) < F(1e-21) and
          2*z**27/(27*(1-z*z)) < F(1e-20) and F(.051)**17/17 < F(1e-22),
          "series remainder")
    print("Card decimals, constants and series bounds checked", flush=True)


def run(out, model):
    lean = os.environ.get("LEAN", "lean")
    cxx = os.environ.get("CXX", "c++")
    def choose(command):
        path = shutil.which(command)
        check(path, "missing executable " + command)
        return Path(path).absolute()
    lean, cxx = choose(lean), choose(cxx)
    env = dict(os.environ, TMPDIR=str(out))
    env.pop("RACE_OUT", None)
    def execute(*args, **options):
        check(shutil.disk_usage(out).free > 1_100_000_000, "low disk space")
        return subprocess.run(args, cwd=out, env=env, check=True, text=True, **options)
    def build(name, folder=ROOT):
        execute(cxx, *FLAGS, "-I", out, "-I", DEVICE, folder/(name+".cpp"), "-o", out/name)

    execute(*PY, ROOT/"pins.py", DEVICE, model)
    check(not any((s/"params.inc").exists() for s in (DEVICE, ROOT)), "stray params.inc")
    version = execute(lean, "--version", capture_output=True).stdout
    print(version.strip(), flush=True)
    check("version 4.19.0," in version, "use Lean 4.19.0")
    build("card", DEVICE)
    execute(out/"card", model, out/"params.inc")
    arithmetic(model, out/"params.inc")
    for name in ("search", "charge", "spot", "probe"):
        print("Simulation / cross-check", name, flush=True)
        build(name)
        execute(out/name)

    print("Separate static reset check with inputs held", flush=True)
    build("reset_test")
    execute(out/"reset_test")
    print("Computing interval bounds", flush=True)
    build("cert")
    env["RACE_OUT"] = "fail.rows"
    execute(out/"cert", "bad", "227830", "10")
    env["RACE_OUT"] = "pass.rows"
    result = execute(out/"cert", "good", "227900", "25", "80", stdout=subprocess.PIPE)
    print(result.stdout.splitlines()[-1], flush=True)
    del env["RACE_OUT"]
    execute(*PY, ROOT/"audit.py")
    files = (ROOT/"evidence.sha256").read_text().splitlines()
    check([s.split()[1] for s in files] == ["pass.rows", "fail.rows", "Checked.lean"],
          "incomplete manifest")
    for line in files:
        digest, file = line.split()
        h = hashlib.sha256()
        with (out/file).open("rb") as f:
            for block in iter(lambda: f.read(65536), b""):
                h.update(block)
        check(h.hexdigest() == digest, file + " checksum mismatch")
        print(file, "OK", flush=True)
    source = out/"Checked.lean"
    check(source.read_bytes() == (ROOT/source.name).read_bytes(), "Lean source differs")
    proofs = execute(lean, "-j1", source.name, stdout=subprocess.PIPE).stdout
    print(proofs, end="", flush=True)
    check(proofs.splitlines() == [
        "'Race.all_inputs' depends on axioms: [propext, Classical.choice, Quot.sound]",
        "'Race.bad_input' depends on axioms: [propext, Quot.sound]"], "unexpected Lean output")

    # Damage the actual checked table. Require the intended rejection.
    body = source.read_text(encoding="utf8")
    entry = "683950, 684820, 516920"
    check(body.count(entry) == 1, "missing first band")
    (out/"Changed.lean").write_text(body.replace(entry, "683950, 684820, 516919"),
                                   encoding="utf8")
    bad = subprocess.run([lean, "-j1", "Changed.lean"], cwd=out, env=env,
                         text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    check(bad.returncode == 1 and "bands 683950 table = true" in bad.stdout and
          "is false" in bad.stdout, "missing Lean coverage rejection")
    print("Lean rejected the 1 uV gap in the first gate band", flush=True)


if __name__ == "__main__":
    check(len(sys.argv) == 2, "usage: python3 replay.py path/to/45nm_HP.pm")
    model = Path(sys.argv[1]).resolve(strict=True)
    with TemporaryDirectory(prefix=".run-", dir=ROOT) as tmp:
        run(Path(tmp), model)
    print("PASS   227.83 mV fails   |   227.9 through 300 mV pass")
