"""No legacy test directory reports success without asserting something.

A directory that runs, prints nothing alarming and exits is indistinguishable
from one that passed, which is how `test005`'s zero-against-zero comparison and
`test017`'s commented-out assertion survived for years. `test000_speed` was a
stopwatch whose pass criterion lived in a comment; `test_12` held a description
and no test at all. Both are gone.

What this pins is structural: every directory the driver runs has a `test.py`,
that `test.py` can print both verdicts, and `test.sh`'s quick path actually
calls it. Whether a comparison is *meaningful* is the companion question, and
`legacy_zero_reference_regression.py` answers it: `test006` no longer runs with
the uniform probe that made three of its four comparisons zero on both sides,
the one reference that is genuinely zero is asserted to be zero with the reason
it is, the rest are pinned as load-bearing, and a new zero-against-zero
comparison cannot appear unannounced.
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


# --- The last link: a verdict nobody reads is a verdict nobody has -----------
#
# Everything above pins that each directory *can* say Problem. None of it
# reaches the step after that. Every test.py prints its verdict and then exits
# 0 whatever it found, so for as long as the driver neither captured the output
# nor aggregated anything, a suite in which every single directory failed still
# ended successfully. Wired into CI as it stood, it would have reported green
# whatever the numbers did -- which is exactly why it was kept out.
#
# These run the real driver against directories built for the purpose, rather
# than reading it, because the thing being checked is its exit code. The fake
# directories need no binaries, so KITEX/KITE_TOOLS are pointed at /bin/echo
# purely to satisfy the driver's own up-front guard.

DRIVER_PATH = TESTS / "start_tests.sh"

#: Each case is (directory name, what its test.sh prints). "silent" is the
#: case that is easiest to get wrong and worst to get wrong: a directory that
#: runs, says nothing and exits 0 is what a crashed interpreter, a missing
#: configuration script or an emptied quick path all look like.
FAKE = {
    "aaa_green": "echo OK",
    "zzz_problem": "echo Problem",
    "zzz_error": "echo ERROR",
    "zzz_silent": "true",
}


def _run_driver(tmp_path, names):
    """Run the real start_tests.sh over a tree holding only `names`.

    These fake directories never call an interpreter, but the driver demands
    one on PATH before it runs anything, so a shim is put there. pytest is
    routinely started by absolute path, from an environment that was never
    activated and where `python` therefore does not resolve -- which is the
    same shape as the failure the guard exists to catch.
    """
    import os
    import subprocess
    import sys

    for name in names:
        directory = tmp_path / name
        directory.mkdir()
        (directory / "test.sh").write_text(FAKE[name] + "\n")

    shim = tmp_path / "shim_bin"
    shim.mkdir()
    (shim / "python").symlink_to(sys.executable)

    environment = dict(os.environ, KITEX="/bin/echo", KITE_TOOLS="/bin/echo",
                       PATH=f"{shim}{os.pathsep}{os.environ.get('PATH', '')}")
    return subprocess.run(["bash", str(DRIVER_PATH)], cwd=tmp_path,
                          capture_output=True, text=True, env=environment)


def test_a_green_run_succeeds(tmp_path):
    """The baseline, without which the failure cases prove nothing."""
    result = _run_driver(tmp_path, ["aaa_green"])
    assert result.returncode == 0, (
        f"the driver failed a run in which everything passed:\n{result.stdout}")


@pytest.mark.parametrize("bad", ["zzz_problem", "zzz_error", "zzz_silent"])
def test_the_driver_fails_when_a_directory_does_not_pass(tmp_path, bad):
    """Problem, ERROR and silence each have to reach the exit code.

    Silence is included deliberately. Treating "no verdict" as a pass is how a
    suite that executed nothing at all reports as green -- the exact shape of
    the `python`-not-on-PATH failure the driver now guards against up front.
    """
    result = _run_driver(tmp_path, ["aaa_green", bad])
    assert result.returncode != 0, (
        f"a directory that printed {FAKE[bad]!r} did not fail the run, so the "
        f"suite reports success whatever the numbers do:\n{result.stdout}")
    assert bad in result.stdout, (
        f"the run failed without naming {bad}, leaving nothing to act on")


def test_a_run_that_reaches_no_directory_fails(tmp_path):
    """Otherwise a broken glob, or a moved script, reports as a clean pass."""
    result = _run_driver(tmp_path, [])
    assert result.returncode != 0, (
        "a run that executed no directory at all reported success")


def test_the_driver_refuses_a_shell_without_python(tmp_path):
    """Every test.py is invoked as `python`, not `python3`.

    On a machine where only `python3` resolves, every directory printed
    `python: command not found`, none printed a verdict, and the whole suite
    finished in fourteen seconds reporting success. The verdict check catches
    it now, but the guard says so once instead of twenty-three times.
    """
    import os
    import subprocess

    (tmp_path / "aaa_green").mkdir()
    (tmp_path / "aaa_green" / "test.sh").write_text("echo OK\n")
    empty = tmp_path / "empty_path"
    empty.mkdir()
    # A PATH with no `python` on it, but with the shell utilities the driver
    # itself needs.
    environment = dict(os.environ, KITEX="/bin/echo", KITE_TOOLS="/bin/echo",
                       PATH=f"{empty}:/usr/bin:/bin")
    result = subprocess.run(["bash", str(DRIVER_PATH)], cwd=tmp_path,
                            capture_output=True, text=True, env=environment)
    if subprocess.run(["bash", "-c", "command -v python"], env=environment,
                      capture_output=True).returncode == 0:
        pytest.skip("this machine has `python` in /usr/bin or /bin")
    assert result.returncode != 0, (
        "the driver ran with no `python` on PATH; every test.py would fail to "
        "start and the suite would report success")
    assert "python" in result.stdout, (
        "the driver failed without naming the missing interpreter")


def test_ci_runs_the_driver():
    """A regression layer nobody invokes is not a regression layer.

    This is the clause of the acceptance criterion that the other tests in
    this file cannot reach: they pin that the driver works, not that anything
    runs it.
    """
    workflow = (REPO / ".github" / "workflows" / "ci.yml").read_text()
    # Comments are stripped first. For a long time the workflow named
    # start_tests.sh only to explain, at length, why it was NOT wired in --
    # so a plain substring search over the file passes on the apology.
    executable = "\n".join(line.split("#", 1)[0]
                           for line in workflow.splitlines())
    assert "start_tests.sh" in executable, (
        "no CI job runs tests/start_tests.sh, so the layer that compares "
        "numbers only runs when someone remembers to. (The file may still "
        "mention it in a comment; that is not a job.)")
