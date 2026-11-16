#!/usr/bin/env python3
"""Compare formatted GRASP transition results from two isolated runs.

--precision sets the relative tolerance (default 3e-5). The existing
one-unit-in-the-last-printed-digit absolute allowance also applies.
Integer identifiers and phase signs are checked exactly.
"""

import argparse
import math
import os
import re
import sys
from pathlib import Path


NUMBER = re.compile(r"(?<![A-Za-z_])[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[DdEe][+-]?\d+)?")
NONFINITE = re.compile(r"(?<![A-Za-z0-9_])[-+]?(?:nan|inf(?:inity)?)(?![A-Za-z0-9_])", re.I)
OVERFLOW = re.compile(r"\*{3,}")
FIELD = re.compile(f"(?:{NUMBER.pattern})|(?:{NONFINITE.pattern})|(?:{OVERFLOW.pattern})", re.I)
PHASE_ROW = re.compile(r"\s[CBM]\s")
SUFFIXES = (".ct", ".t", ".ct.lsj", ".t.lsj")
REAL = r"[+-]?(?:\d+\.\d*|\.\d+|\d+)(?:[DdEe][+-]?\d+)?"
CT_ROW = re.compile(
    rf"^\s*(f[12]?)\s+(\d+)\s+(\d+(?:/\d+)?)\s+([+-])\s+"
    rf"(f[12]?)\s+(\d+)\s+(\d+(?:/\d+)?)\s+([+-])\s+({REAL})\s+([CM])\s+"
)
CT_BABUSHKIN = re.compile(r"^\s*B\s+")
LSJ_STATE = re.compile(rf"^\s*(\d+)(?=\s|[+-])\s*([+-]?\d+\.\d+)\s+(\S+)")
LSJ_WAVELENGTH = re.compile(
    rf"^\s*({REAL})\s+CM-1\s+({REAL})\s+ANGS\(VAC\)\s+"
    rf"({REAL})\s+ANGS\(AIR\)"
)
LSJ_QUANTITY = re.compile(rf"\b(S|GF|AKI|dT)\s*=\s*({REAL})", re.I)
LSJ_CONTINUATION = re.compile(rf"^\s*({REAL})\s+({REAL})\s+({REAL})\s*$")


def results(directory):
    if not directory.is_dir():
        raise ValueError(f"result directory missing: {directory}")
    return {
        path.name: path
        for path in directory.iterdir()
        if path.is_file() and path.name.endswith(SUFFIXES)
    }


def printed_unit(token):
    match = re.search(r"[DdEe]([+-]?\d+)", token)
    exponent = int(match.group(1)) if match else 0
    mantissa = re.split(r"[DdEe]", token)[0]
    places = len(mantissa.split(".")[1]) if "." in mantissa else 0
    return 10.0 ** (exponent - places)


def precision_value(text):
    try:
        value = float(text)
    except ValueError as exc:
        raise argparse.ArgumentTypeError("precision must be a positive finite number") from exc
    if not math.isfinite(value) or value <= 0:
        raise argparse.ArgumentTypeError("precision must be a positive finite number")
    return value


def output_token(token):
    """Show Fortran exponents with uppercase E without changing digits."""
    return re.sub(r"(?<=\d)[DdEe](?=[+-]?\d)", "E", token)


def display(value):
    if value is None:
        return "-"
    if value == 0:
        return "0"
    if not math.isfinite(value):
        return str(value).upper()
    return f"{value:.12E}" if abs(value) < 1e-4 or abs(value) >= 1e6 else f"{value:.12g}"


def match_group(match, numeric_match, group):
    return match.start(group) <= numeric_match.start() and numeric_match.end() <= match.end(group)


def group_labels(match, numbers, mapping):
    labels = {}
    for index, number in enumerate(numbers):
        for group, label in mapping.items():
            if match_group(match, number, group):
                labels[index] = label
                break
    return labels


def describe_ct(line, numbers, state):
    labels = {}
    if "E (" in line:
        unit = re.search(r"E\s*\(([^)]+)\)", line)
        if unit:
            unit = unit.group(1).strip()
            state["energy"] = f"Transition frequency ({unit})" if unit == "Hz" else f"Transition energy ({unit})"
    elif "Wavelength" in line or "(Angstroms)" in line:
        state["energy"] = "Wavelength (Angstroms)"
    if "A (au)" in line:
        state["rate"] = "A (au)"
    elif "A (s-1)" in line:
        state["rate"] = "A (s-1)"
    if "-pole transitions" in line:
        labels = {i: "Multipole rank" for i, number in enumerate(numbers)
                  if number.start() > line.find("2**")}
    match = CT_ROW.match(line)
    if match:
        # GRASP prints the upper (emitting) state first and the lower state second.
        state["initial"] = f"{match.group(1)} level {match.group(2)} J={match.group(3)}{match.group(4)}"
        state["final"] = f"{match.group(5)} level {match.group(6)} J={match.group(7)}{match.group(8)}"
        gauge = "Coulomb-gauge" if match.group(10) == "C" else "Magnetic"
        labels = group_labels(match, numbers, {
            2: "Upper level", 3: "Upper J", 6: "Lower level", 7: "Lower J",
            9: state.get("energy", "Transition energy"),
        })
        trailing = [i for i, number in enumerate(numbers) if number.start() >= match.end()]
        quantities = (f"{gauge} {state.get('rate', 'A')}", f"{gauge} gf",
                      f"{gauge} S", f"{gauge} signed M")
        labels.update({i: quantities[j] for j, i in enumerate(trailing[:4])})
    elif CT_BABUSHKIN.match(line) and state.get("initial"):
        quantities = (f"Babushkin-gauge {state.get('rate', 'A')}",
                      "Babushkin-gauge gf", "Babushkin-gauge S",
                      "Babushkin-gauge signed M")
        labels = {i: quantities[i] for i in range(min(len(numbers), 4))}
    transition = match or CT_BABUSHKIN.match(line)
    initial = state.get("initial", "") if transition else ""
    final = state.get("final", "") if transition else ""
    return [(labels.get(i, f"Unidentified: {output_token(number.group())}"), initial, final)
            for i, number in enumerate(numbers)]


def describe_lsj(line, numbers, state, next_line=""):
    labels = {}
    match = LSJ_STATE.match(line)
    if match:
        role = "Lower" if len(state.setdefault("states", [])) % 2 == 0 else "Upper"
        label = f"{match.group(3)} (2J={match.group(1)})"
        state["states"].append(label)
        if role == "Lower":
            state["final"] = label
            following = LSJ_STATE.match(next_line)
            state["initial"] = (f"{following.group(3)} (2J={following.group(1)})"
                                if following else "")
        else:
            state["initial"] = label
        labels = group_labels(match, numbers, {1: f"{role} 2J", 2: f"{role} level energy"})
    else:
        match = LSJ_WAVELENGTH.match(line)
        if match:
            labels = group_labels(match, numbers, {
                1: "Transition energy (CM-1)", 2: "Wavelength ANGS(VAC)",
                3: "Wavelength ANGS(AIR)",
            })
        elif LSJ_QUANTITY.search(line):
            magnetic = re.match(r"\s*M\d\b", line) is not None
            gauge = "Magnetic" if magnetic else "Babushkin-gauge"
            for quantity in LSJ_QUANTITY.finditer(line):
                name = {"S": "S", "GF": "GF", "AKI": "AKI", "DT": "dT"}[quantity.group(1).upper()]
                for i, number in enumerate(numbers):
                    if match_group(quantity, number, 2):
                        labels[i] = f"{gauge} {name}" if name != "dT" else "dT"
            state["continuation"] = None if magnetic else "Coulomb-gauge"
        else:
            match = LSJ_CONTINUATION.match(line)
            if match and state.get("continuation"):
                gauge = state["continuation"]
                labels = group_labels(match, numbers, {
                    1: f"{gauge} S", 2: f"{gauge} GF", 3: f"{gauge} AKI",
                })
                state["continuation"] = None
    initial = state.get("initial", "") if match or LSJ_QUANTITY.search(line) or LSJ_CONTINUATION.match(line) else ""
    final = state.get("final", "") if match or LSJ_QUANTITY.search(line) or LSJ_CONTINUATION.match(line) else ""
    return [(labels.get(i, f"Unidentified: {output_token(number.group())}"), initial, final)
            for i, number in enumerate(numbers)]


def new_report(name, serial, parallel):
    return {"name": name, "serial": serial, "parallel": parallel, "rows": [],
            "absolute": (0.0, "none", "", ""),
            "relative": (0.0, "none", "", ""),
            "numeric_count": 0, "numeric_passed": 0, "numeric_failed": 0,
            "other_failed": 0}


def add_issue(report, variable, serial="-", parallel="-", initial="", final="",
              numeric=False):
    report["rows"].append((variable, initial, final, output_token(serial),
                           output_token(parallel), None, None, "FAIL"))
    if numeric:
        report["numeric_count"] += 1
        report["numeric_failed"] += 1
    else:
        report["other_failed"] += 1


def compare_file(report, precision):
    left, right = report["serial"], report["parallel"]
    if not left.is_file() or not right.is_file():
        add_issue(report, "Missing result file",
                  "present" if left.is_file() else "MISSING",
                  "present" if right.is_file() else "MISSING")
        return
    lines_a, lines_b = left.read_text().splitlines(), right.read_text().splitlines()
    if not lines_a or not lines_b:
        add_issue(report, "Empty result file",
                  "empty" if not lines_a else "present", "empty" if not lines_b else "present")
    if len(lines_a) != len(lines_b):
        add_issue(report, "Different line counts", str(len(lines_a)), str(len(lines_b)))
    state = {}
    for line_no, (line_a, line_b) in enumerate(zip(lines_a, lines_b), 1):
        numbers_a, numbers_b = list(FIELD.finditer(line_a)), list(FIELD.finditer(line_b))
        if FIELD.sub("#", line_a).strip() != FIELD.sub("#", line_b).strip():
            add_issue(report, "Different labels or structure",
                      line_a.strip(), line_b.strip())
        if len(numbers_a) != len(numbers_b):
            add_issue(report, "Different numeric field counts",
                      str(len(numbers_a)), str(len(numbers_b)))
        next_line = lines_a[line_no] if line_no < len(lines_a) else ""
        descriptions = (describe_lsj(line_a, numbers_a, state, next_line)
                        if report["name"].endswith(".lsj") else describe_ct(line_a, numbers_a, state))
        phase_row = PHASE_ROW.search(line_a) is not None and report["name"].endswith((".ct", ".t"))
        for i, (number_a, number_b) in enumerate(zip(numbers_a, numbers_b)):
            token_a, token_b = number_a.group(), number_b.group()
            variable, initial, final = descriptions[i]
            if OVERFLOW.fullmatch(token_a) or OVERFLOW.fullmatch(token_b):
                add_issue(report, variable + " (Fortran overflow)", token_a, token_b,
                          initial, final, numeric=True)
                continue
            if NONFINITE.fullmatch(token_a) or NONFINITE.fullmatch(token_b):
                add_issue(report, variable + " (NaN or infinity)", token_a, token_b,
                          initial, final, numeric=True)
                continue
            try:
                a = float(token_a.replace("D", "E").replace("d", "e"))
                b = float(token_b.replace("D", "E").replace("d", "e"))
            except ValueError:
                add_issue(report, variable, token_a, token_b, initial, final,
                          numeric=True)
                continue
            if not math.isfinite(a) or not math.isfinite(b):
                add_issue(report, variable + " (nonfinite)", token_a, token_b,
                          initial, final, numeric=True)
                continue
            absolute = abs(a - b)
            relative = absolute / max(abs(a), abs(b)) if a or b else 0.0
            if absolute > report["absolute"][0] or report["absolute"][1] == "none":
                report["absolute"] = (absolute, variable, initial, final)
            if relative > report["relative"][0] or report["relative"][1] == "none":
                report["relative"] = (relative, variable, initial, final)
            integer = all("." not in token and not re.search(r"[DdEe]", token)
                          for token in (token_a, token_b))
            phase = phase_row and i == len(numbers_a) - 1 and not integer
            sign_changed = math.copysign(1.0, a) != math.copysign(1.0, b)
            if (phase and sign_changed) or a * b < 0:
                passed = False
            elif integer:
                passed = int(token_a) == int(token_b)
            else:
                passed = math.isclose(a, b, rel_tol=precision, abs_tol=printed_unit(token_a))
            report["rows"].append((variable, initial, final, output_token(token_a),
                                   output_token(token_b), absolute, relative,
                                   "PASS" if passed else "FAIL"))
            report["numeric_count"] += 1
            report["numeric_passed" if passed else "numeric_failed"] += 1
    if report["numeric_count"] == 0:
        add_issue(report, "No numeric result fields found")


def counts(report):
    return (report["numeric_count"], report["numeric_passed"],
            report["numeric_failed"], report["other_failed"])


def color_status(status, enabled):
    if not enabled:
        return status
    code = "\033[32m" if status.strip() == "PASS" else "\033[31m"
    return f"{code}{status}\033[0m"


def table_row(row):
    return (row[0], row[1], row[2], row[3], row[4], display(row[5]),
            display(row[6]), row[7])


def print_report(report, color):
    print("\n" + "=" * 72)
    print("FILE COMPARISON")
    print("=" * 72)
    print(f"Serial: {report['serial']}")
    print(f"MPI:    {report['parallel']}")
    headers = ("Variable", "Initial State", "Final State", "Serial", "MPI",
               "Abs. Diff.", "Rel. Diff.", "Status")
    rendered = [table_row(row) for row in report["rows"]]
    widths = [max(len(headers[i]), *(len(row[i]) for row in rendered))
              for i in range(len(headers))]
    separator = "-+-".join("-" * width for width in widths)
    print(separator)
    print(" | ".join(headers[i].ljust(widths[i]) if i in (0, 1, 2, 7)
                     else headers[i].rjust(widths[i]) for i in range(len(headers))))
    print(separator)
    for row in rendered:
        fields = [row[i].ljust(widths[i]) if i in (0, 1, 2, 7)
                  else row[i].rjust(widths[i]) for i in range(len(row))]
        fields[7] = color_status(fields[7], color)
        print(" | ".join(fields))
    total, passed, failed, other_failed = counts(report)
    print("=" * 72)
    print(f"FILE SUMMARY: {report['name']}")
    print("=" * 72)
    print(f"Numerical values compared: {total}")
    print(f"Passed:                     {passed}")
    print(f"Failed:                     {failed}")
    print(f"Structure/format failures:  {other_failed}")
    print(f"Maximum absolute difference: {display(report['absolute'][0])}")
    print(f"Maximum relative difference: {display(report['relative'][0])}")
    print(f"FILE STATUS: {color_status('FAIL' if failed or other_failed else 'PASS', color)}")


def print_final(reports, color):
    print("\n" + "=" * 72)
    print("FINAL SUMMARY")
    print("=" * 72)
    headers = ("File", "Numerical values compared", "Passed", "Failed", "Status")
    entries = []
    other_total = 0
    for report in reports:
        total, passed, failed, other_failed = counts(report)
        other_total += other_failed
        entries.append((report["name"], str(total), str(passed), str(failed),
                        "FAIL" if failed or other_failed else "PASS"))
    totals = tuple(sum(int(row[i]) for row in entries) for i in (1, 2, 3))
    overall = "FAIL" if totals[2] or other_total else "PASS"
    entries.append(("TOTAL", *(str(value) for value in totals), overall))
    widths = [max(len(headers[i]), *(len(row[i]) for row in entries))
              for i in range(len(headers))]
    print(" | ".join(headers[i].ljust(widths[i]) if i in (0, 4)
                     else headers[i].rjust(widths[i]) for i in range(len(headers))))
    print("-+-".join("-" * width for width in widths))
    for row in entries:
        fields = [row[i].ljust(widths[i]) if i in (0, 4)
                  else row[i].rjust(widths[i]) for i in range(len(row))]
        fields[4] = color_status(fields[4], color)
        print(" | ".join(fields))
    print(f"Structure/format failures: {other_total}")
    maximum_absolute = max(reports, key=lambda report: report["absolute"][0])
    maximum_relative = max(reports, key=lambda report: report["relative"][0])
    print(f"Maximum absolute difference: {display(maximum_absolute['absolute'][0])}")
    print(f"  File: {maximum_absolute['name']}; variable: {maximum_absolute['absolute'][1]}")
    if maximum_absolute["absolute"][2] or maximum_absolute["absolute"][3]:
        print(f"  States: {maximum_absolute['absolute'][2]} -> {maximum_absolute['absolute'][3]}")
    print(f"Maximum relative difference: {display(maximum_relative['relative'][0])}")
    print(f"  File: {maximum_relative['name']}; variable: {maximum_relative['relative'][1]}")
    if maximum_relative["relative"][2] or maximum_relative["relative"][3]:
        print(f"  States: {maximum_relative['relative'][2]} -> {maximum_relative['relative'][3]}")
    print(f"OVERALL STATUS: {color_status(overall, color)}")
    return overall == "PASS"


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("serial_dir", type=Path, metavar="SERIAL_DIR")
    parser.add_argument("mpi_dir", type=Path, metavar="MPI_DIR")
    parser.add_argument("--precision", type=precision_value, default=3e-5,
                        help="relative tolerance (default: 3e-5); one last printed digit is also allowed absolutely")
    args = parser.parse_args()
    serial_dir, parallel_dir = args.serial_dir, args.mpi_dir
    try:
        serial, parallel = results(serial_dir), results(parallel_dir)
    except ValueError as exc:
        raise SystemExit(str(exc)) from exc
    names = sorted(serial.keys() | parallel.keys())
    if not names:
        raise SystemExit("FAIL: no .ct, .t, or .lsj result files found")
    color = sys.stdout.isatty() and os.environ.get("TERM", "dumb") != "dumb" and "NO_COLOR" not in os.environ
    reports = []
    for name in names:
        report = new_report(name, serial_dir / name, parallel_dir / name)
        compare_file(report, args.precision)
        reports.append(report)
    for report in reports:
        print_report(report, color)
    if not print_final(reports, color):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
