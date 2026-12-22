"""Python's copy of `MEMORY` must agree with the one KITEx was built with.

`MEMORY` is a compile-time constant in `Src/Generic.hpp`, and it is
`#ifndef`-guarded, so a build can override it with `-DMEMORY=...`. The Python
exporter cannot see that flag: it carries its own `KITE_MEMORY` and rejects a
`num_moments` that is not a multiple of it, naming the nearest counts that work.

That is the early, legible half. KITEx checks the same thing again as it reads
the file, which is what catches a hand-written HDF5 that never passed through
Python. Neither layer is redundant: Python knows which calculation was asked for
and can say so, and only the C++ side sees every input.

If the two copies of the constant diverge, the export check stops matching the
loop it exists to protect -- it would pass a count that KITEx then refuses, or,
worse, one the loop cannot accumulate. This asserts they agree, and that the
Python guard is still wired to the constant rather than to a literal.
"""

import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
GENERIC = REPO / "Src" / "Generic.hpp"
API = REPO / "python" / "kite" / "__init__.py"


def _cpp_default(name):
    """The value `Generic.hpp` compiles with when no -D flag overrides it."""
    for line in GENERIC.read_text().splitlines():
        m = re.match(rf"\s*#define\s+{name}\s+(\d+)\s*$", line)
        if m:
            return int(m.group(1))
    return None


def test_python_and_cpp_agree_on_the_block_size():
    cpp = _cpp_default("MEMORY")
    assert cpp is not None, "Src/Generic.hpp no longer defines MEMORY"
    py = re.search(r"^KITE_MEMORY\s*=\s*(\d+)", API.read_text(), re.M)
    assert py is not None, "python/kite no longer defines KITE_MEMORY"
    assert int(py.group(1)) == cpp, (
        f"KITE_MEMORY is {py.group(1)} but Src/Generic.hpp compiles MEMORY as "
        f"{cpp}. The export check and the C++ loop stride no longer agree, which "
        "is the failure mode this guards: a num_moments that passes export overruns the "
        "block loop")


def test_memory_is_still_overridable_at_build_time():
    """If the guard ever goes, MEMORY stops being a build-time choice."""
    text = GENERIC.read_text()
    assert re.search(r"#ifndef\s+MEMORY", text), (
        "MEMORY is no longer #ifndef-guarded, so a build that sets -DMEMORY=N no "
        "longer changes the block stride the export check is written against")


def test_the_export_check_is_tied_to_the_constant_not_a_literal():
    text = API.read_text()
    assert re.search(r"num_moments\s*%\s*KITE_MEMORY", text), (
        "the block-stepping export check no longer reads KITE_MEMORY; if it "
        "hardcodes a number it cannot be kept in step with Src/Generic.hpp")
