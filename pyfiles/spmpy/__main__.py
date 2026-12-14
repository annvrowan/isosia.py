"""
Command line:

    python -m spmpy status [run_folder]          # status.m
    python -m spmpy check [test_sim_folder]      # test_sim/check_result.m
    python -m spmpy compare INPUT_A INPUT_B      # compare two input folders
"""

import sys

from .tools import check_result, compare_inputs


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if not argv or argv[0] in ("-h", "--help"):
        print(__doc__)
        return 0
    cmd, rest = argv[0], argv[1:]
    if cmd == "status":
        from .outputs import status
        status(rest[0] if rest else ".")
        return 0
    if cmd == "check":
        return 0 if check_result(rest[0] if rest else ".") else 1
    if cmd == "compare" and len(rest) == 2:
        return 0 if compare_inputs(*rest) else 1
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
