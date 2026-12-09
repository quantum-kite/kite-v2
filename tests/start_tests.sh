#!/bin/bash

# This script will compare the .h5 files of all the tests
printall=0

# Each test runs from its own directory and reaches the binaries through
# $KITEX / $KITE_TOOLS, falling back to ../../build/ when run on its own.
# Resolving them here, once and absolutely, means a test still finds them if it
# is invoked from somewhere else, and that a missing build says so plainly
# instead of every test failing on "no such file".
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
: "${KITEX:=$here/../build/KITEx}"
: "${KITE_TOOLS:=$here/../build/KITE-tools}"

for binary in "$KITEX" "$KITE_TOOLS"; do
    if [[ ! -x "$binary" ]]; then
        echo "Cannot find $binary -- build the project first, or set KITEX and"
        echo "KITE_TOOLS to where your build put them."
        exit 1
    fi
done
export KITEX KITE_TOOLS

# Every test.py is invoked as `python`, so a shell where only `python3` exists
# runs none of them. That failure used to be silent in the worst way: each
# directory printed "python: command not found", no directory printed a
# verdict, and the run still ended successfully -- a whole suite that executed
# nothing, reporting as a pass. The verdict check below would now catch it, but
# saying so once up front beats twenty-three identical errors.
if ! command -v python >/dev/null 2>&1; then
    echo "Cannot find 'python' on PATH -- the tests invoke it by that name."
    echo "Activate the project environment (see docs/installation.md), or point"
    echo "PATH at an interpreter that answers to 'python'."
    exit 1
fi

# Why a directory cannot be run, or nothing if it can. Being named here is not
# the same as being skipped: the loop still reaches these and prints the
# reason, because a directory left out of the glob is indistinguishable from
# one that passed, which is how both of these sat unreachable for years.
cannot_run() {
    case "$1" in
        test_11)
            echo "its test.sh works inside ../tests/next_14_customlocal, a directory removed from the tree (and a path that resolves to tests/tests/ from here in any case), and relinks ../../lib/libaux.so.1, which this repository does not have. It also has no quick path and no test.py."
            ;;
        tools_test_01)
            echo "it compares KITE-tools output against g64_d64_opt_* reference files that nothing in the repository produces -- they were never committed alongside the script that reads them. It also has no test.py."
            ;;
        *)
            echo ""
            ;;
    esac
}

# large000_KITEt reads the configuration that large000_KITEx leaves behind, so
# it has to run after it. Alphabetically it would come first, which is why the
# dependent directories are held back to a second pass rather than left to the
# glob's order.
runs_last() {
    case "$1" in
        large000_KITEt_sq_dos) return 0 ;;
        *) return 1 ;;
    esac
}

passed=0
failed=0
not_run=0
failures=()

# A directory passes only if it says so. Each test.py prints OK, Problem or
# ERROR and then exits 0 whatever happened, so the exit code carries no
# information and the verdict has to be read from the output -- which is why
# the output is captured here rather than left to flow past. Printing no
# verdict at all counts as a failure too: it is what a crashed interpreter, a
# missing configuration script or an empty quick path look like, and those are
# exactly the cases where believing silence means believing a test that never
# ran.
run_directory() {
    local directory=$1
    local reason output
    reason=$(cannot_run "$directory")

    echo -n "  "
    if [[ -f "$directory/description" ]]; then
        cat "$directory/description" | tr '\n' ' '
    else
        echo -n "$directory "
    fi

    if [[ -n "$reason" ]]; then
        echo -e "\e[1m\e[33mNOT RUN\e[0m -- $reason"
        ((not_run++))
        return
    fi

    output=$( (cd "$directory" && bash ./test.sh quick) 2>&1 )
    echo "$output"

    if grep -qE '\b(Problem|ERROR)\b' <<<"$output"; then
        failures+=("$directory")
        ((failed++))
    elif grep -qE '\bOK\b' <<<"$output"; then
        ((passed++))
    else
        echo -e "    \e[1m\e[31mno verdict\e[0m -- the test printed neither OK nor Problem, so it did not run"
        failures+=("$directory (no verdict)")
        ((failed++))
    fi
}

echo -e "Testing \e[1mKITEx\e[0m functionalities. \e[1m\e[32mOK\e[0m means the test passed perfectly."

deferred=()
for directory in */; do
    directory=${directory%/}
    # A regression directory is one with a test.sh. Anything else under tests/
    # is support material -- fixtures/, __pycache__ and the pytest files.
    [[ -f "$directory/test.sh" ]] || continue
    if runs_last "$directory"; then
        deferred+=("$directory")
        continue
    fi
    run_directory "$directory"
done

for directory in "${deferred[@]}"; do
    run_directory "$directory"
done

echo
echo "$passed passed, $failed failed, $not_run not run."

if (( failed > 0 )); then
    echo -e "\e[1m\e[31mFailed:\e[0m ${failures[*]}"
    exit 1
fi

# A run that reached no directory at all is not a pass. It is what a broken
# glob or a move of this script looks like, and it would otherwise report
# success -- the same class of mistake as a directory that prints no verdict.
if (( passed == 0 )); then
    echo -e "\e[1m\e[31mNo directory ran.\e[0m"
    exit 1
fi

echo -e "\e[1m\e[32mAll good.\e[0m"
