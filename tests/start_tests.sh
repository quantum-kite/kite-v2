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

run_directory() {
    local directory=$1
    local reason
    reason=$(cannot_run "$directory")

    echo -n "  "
    if [[ -f "$directory/description" ]]; then
        cat "$directory/description" | tr '\n' ' '
    else
        echo -n "$directory "
    fi

    if [[ -n "$reason" ]]; then
        echo -e "\e[1m\e[33mNOT RUN\e[0m -- $reason"
        return
    fi

    (cd "$directory" && bash ./test.sh quick)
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

echo -e "\n"
