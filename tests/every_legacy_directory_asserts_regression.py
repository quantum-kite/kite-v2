"""No legacy test directory reports success without asserting something.

A directory that runs, prints nothing alarming and exits is indistinguishable
from one that passed, which is how `test005`'s zero-against-zero comparison and
`test017`'s commented-out assertion survived for years. `test000_speed` was a
stopwatch whose pass criterion lived in a comment; `test_12` held a description
and no test at all. Both are gone.

What this pins is structural: every directory the driver runs has a `test.py`,
that `test.py` can print both verdicts, and `test.sh`'s quick path actually
calls it. It does not check that the assertion is *meaningful* -- several
comparisons are still against arrays that are identically zero under
`SEED=ones`, which is recorded separately and left to a later pass.
"""

import re
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
TESTS = REPO / "tests"

DRIVER = (TESTS / "start_tests.sh").read_text()

#: Every regression directory in the tree. A directory is one of these exactly
#: when it carries a test.sh -- the same rule the driver uses, so the two
#: cannot drift apart. `fixtures/` and `__pycache__` have none and are support
#: material, not regressions.
LEGACY = sorted(p for p in TESTS.iterdir()
                if p.is_dir() and (p / "test.sh").exists())

#: Directories the driver reaches, names, and declines to run, each with the
#: reason printed. They are not skipped: being unrunnable is reported, because
#: a directory left out of the glob is indistinguishable from one that passed.
DECLARED_UNRUNNABLE = ("test_11", "tools_test_01")

#: Of those, the ones that have a test.py to check. The declared-unrunnable
#: ones do not, which is part of why they cannot run.
RUNNABLE = [p for p in LEGACY if p.name not in DECLARED_UNRUNNABLE]


def test_the_driver_reaches_every_directory_not_just_test0():
    """The loop used to be `for i in test0*`, which missed seven directories."""
    assert not re.search(r"for\s+i\s+in\s+test0\*", DRIVER), (
        "start_tests.sh is back to looping over test0* only, which leaves the "
        "large* directories, test_11 and tools_test_01 unreachable")
    assert re.search(r"test\.sh", DRIVER), (
        "start_tests.sh no longer selects directories by their test.sh; this "
        "guard and the driver have to agree on what a regression directory is")
    assert len(LEGACY) > 20, f"only {len(LEGACY)} directories found"


@pytest.mark.parametrize("name", DECLARED_UNRUNNABLE)
def test_an_unrunnable_directory_is_named_with_its_reason(name):
    """Unrunnable is a statement the driver has to make out loud."""
    assert (TESTS / name).is_dir(), (
        f"{name} is declared unrunnable but is not in the tree; drop the "
        "declaration rather than leaving it to describe nothing")
    assert name in DRIVER, (
        f"{name} is no longer named in start_tests.sh, so the driver either "
        "runs it silently or skips it silently")
    block = DRIVER.split(name, 1)[1]
    reason = block.split("::", 1)[0].split(";;", 1)[0]
    assert len(reason.strip()) > 40, (
        f"start_tests.sh names {name} without saying why it cannot run")


def test_nothing_is_quietly_dropped():
    """Every directory is either runnable or declared, never neither."""
    for directory in LEGACY:
        runnable = directory.name not in DECLARED_UNRUNNABLE
        has_test = (directory / "test.py").exists()
        assert runnable == has_test, (
            f"{directory.name} has test.py={has_test} but is "
            f"{'not ' if runnable else ''}declared unrunnable; a directory "
            "without a test.py can only ever report success, so it has to be "
            "declared")


@pytest.mark.parametrize("directory", RUNNABLE, ids=lambda p: p.name)
def test_the_directory_has_a_test(directory):
    assert (directory / "test.py").exists(), (
        f"{directory.name} has no test.py, so running it can only ever report "
        "success")


@pytest.mark.parametrize("directory", RUNNABLE, ids=lambda p: p.name)
def test_the_test_can_report_both_verdicts(directory):
    text = (directory / "test.py").read_text()
    # Matched loosely: several of these print "OK " with a trailing space, or
    # "Problem" followed by the comparison numbers.
    for verdict in ("OK", "Problem"):
        assert re.search(rf"print\([^)]*{verdict}", text), (
            f"{directory.name}/test.py never prints {verdict!r}, so it cannot "
            "distinguish a pass from a failure")


@pytest.mark.parametrize("directory", RUNNABLE, ids=lambda p: p.name)
def test_the_quick_path_runs_the_test(directory):
    """A test.py that the driver never calls is the same as no test."""
    script = (directory / "test.sh").read_text()
    quick = script.split('"quick"', 1)
    assert len(quick) == 2, f"{directory.name}/test.sh has no quick path"
    body = quick[1]
    calls = [line for line in body.splitlines()
             if "test.py" in line and not line.strip().startswith("#")]
    assert calls, (
        f"{directory.name}/test.sh's quick path does not call test.py "
        "(commented out, or absent)")
