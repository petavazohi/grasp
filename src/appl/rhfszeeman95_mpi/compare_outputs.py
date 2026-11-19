#!/usr/bin/env python3
"""Compare serial and MPI rhfszeeman95 output from separate directories.

Usage: compare_outputs.py SERIAL_DIR MPI_DIR STATE [--ci] [--offdiag]
Floating values use relative tolerance 1e-10 and an absolute allowance of
one unit in the serial value's last printed digit. Identifiers and signs
(including signed zero) are checked exactly.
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
BAD_EXPONENT = re.compile(r"(?<![A-Za-z_])[-+]?(?:\d+\.\d*|\.\d+|\d+)[DdEe](?:[+-](?!\d)|(?![+\-\d]))")
SUFFIXES = (".h", ".ch", ".gjhfs", ".cgjhfs")
HEADINGS = (
    "Zeeman interaction matrix",
    "HFI-matrix for the magnetic dipole operator",
    "HFI-matrix for the electric quadrupole operator",
)
ENERGY_HEADINGS = ("Hartrees", "Kaysers", "eV")
LEVEL_ROW = re.compile(r"^\s*(\d+)\s+([\d.]+)\s+([+-])\s+")
NUCLEAR = ("Nuclear spin", "Nuclear magnetic dipole moment",
           "Nuclear electric quadrupole moment")


def output_files(directory, state):
    if not directory.is_dir():
        raise ValueError(f"result directory missing: {directory}")
    return {
        path.name: path
        for path in directory.iterdir()
        if path.is_file() and path.name.startswith(state + ".")
        and path.name.endswith(SUFFIXES)
    }


def printed_unit(token):
    match = re.search(r"[DdEe]([+-]?\d+)", token)
    exponent = int(match.group(1)) if match else 0
    mantissa = re.split(r"[DdEe]", token)[0]
    decimals = len(mantissa.split(".")[1]) if "." in mantissa else 0
    return 10.0 ** (exponent - decimals)


def output_token(token):
    """Display Fortran exponents as E while retaining their printed digits."""
    return re.sub(r"(?<=\d)[DdEe](?=[+-]?\d)", "E", str(token))


def display(value):
    if value is None:
        return "-"
    if value == 0:
        return "0"
    return f"{value:.12E}" if abs(value) < 1e-4 or abs(value) >= 1e6 else f"{value:.12g}"


def validate_structure(path, errors):
    lines = path.read_text().splitlines()
    if not lines:
        errors.append("empty result file")
        return
    text = "\n".join(lines)
    if path.name.endswith((".gjhfs", ".cgjhfs")):
        if len(lines) < 4 or lines[0].strip() != "Number of relativistic eigenvalues":
            errors.append("missing eigenvalue count")
            return
        try:
            nvec = int(lines[1].strip())
        except ValueError:
            errors.append("invalid eigenvalue count")
            return
        if nvec < 1 or "Lev     J  Parity" not in lines[2]:
            errors.append("invalid level table")
            return
        positions = [next((i for i, line in enumerate(lines) if heading in line), -1)
                     for heading in HEADINGS]
        if not (3 + nvec == positions[0] < positions[1] < positions[2]):
            errors.append("missing or misplaced matrix headings")
            return
        for section, start in enumerate(positions):
            end = positions[section + 1] if section < 2 else len(lines)
            count = sum(len(NUMBER.findall(line)) for line in lines[start + 1:end])
            if count != nvec * nvec:
                errors.append(f"{HEADINGS[section]} has {count} values; expected {nvec*nvec}")
    else:
        for heading in (*NUCLEAR, "Eigenenergies:", "Interaction constants:"):
            if heading not in text:
                errors.append(f"missing {heading}")


def state_label(line):
    match = LEVEL_ROW.match(line)
    if not match:
        return ""
    return f"level {match.group(1)} J={match.group(2)}{match.group(3)}"


def describe_line(line, numbers, context):
    """Name fields using the format's headings and the serial state table."""
    labels = [f"Unidentified: {output_token(item.group())}" for item in numbers]
    initial = final = ""
    if context["matrix_file"]:
        if line.strip() == "Number of relativistic eigenvalues":
            return [(label, "", "") for label in labels]
        if context["line_index"] == 1 and len(numbers) == 1:
            labels[0] = "Number of relativistic eigenvalues"
        elif 3 <= context["line_index"] < 3 + context["nvec"]:
            initial = state_label(line)
            for i, name in enumerate(("Level", "J", "Eigenvalue E")):
                if i < len(labels):
                    labels[i] = name
            context["states"].append(initial)
        elif context["section"] is not None:
            section = context["section"]
            descriptions = []
            for i in range(len(labels)):
                row, col = divmod(context["matrix_index"] + i, context["nvec"] or 1)
                states = context["states"]
                descriptions.append((HEADINGS[section],
                                     states[row] if row < len(states) else "",
                                     states[col] if col < len(states) else ""))
            context["matrix_index"] += len(labels)
            return descriptions
        return [(label, initial, final) for label in labels]

    stripped = line.strip()
    for name in NUCLEAR:
        if stripped.startswith(name) and numbers:
            labels[0] = name
            return [(label, "", "") for label in labels]
    if stripped == "Eigenenergies:":
        context["energy_section"] = "Eigenenergy"
    elif stripped == "Energy of each level relative to immediately lower level:":
        context["energy_section"] = "Energy relative to immediately lower level"
    elif stripped == "Energy of each level relative to lowest level:":
        context["energy_section"] = "Energy relative to lowest level"
    elif stripped == "Interaction constants:":
        context["interaction"] = True
    if state_label(line) and len(numbers) >= 2:
        initial = state_label(line)
        labels[0] = "Level"
        labels[1] = "J"
        if context["interaction"]:
            quantities = ("A (MHz)", "B (MHz)", "g_J", "delta g_J", "total g_J")
            if len(numbers) == 5:  # Nuclear spin zero omits A and B.
                quantities = quantities[2:]
            for i, name in enumerate(quantities, 2):
                if i < len(labels):
                    labels[i] = name
        else:
            for i, unit in enumerate(ENERGY_HEADINGS, 2):
                if i < len(labels):
                    labels[i] = f"{context['energy_section']} ({unit})"
    return [(label, initial, final) for label in labels]


def new_report(name, serial, parallel):
    return {"name": name, "serial": serial, "parallel": parallel, "rows": [],
            "absolute": (0.0, "none", "", ""), "relative": (0.0, "none", "", ""),
            "numeric_count": 0, "numeric_passed": 0, "numeric_failed": 0,
            "other_failed": 0}


def add_issue(report, variable, serial="-", parallel="-", initial="", final="", numeric=False):
    report["rows"].append((variable, initial, final, output_token(serial),
                           output_token(parallel), None, None, "FAIL"))
    report["numeric_count" if numeric else "other_failed"] += 1
    if numeric:
        report["numeric_failed"] += 1


def compare_file(report):
    left, right = report["serial"], report["parallel"]
    if not left.is_file() or not right.is_file():
        add_issue(report, "Missing result file",
                  "present" if left.is_file() else "MISSING",
                  "present" if right.is_file() else "MISSING")
        return
    for path, side in ((left, "Serial"), (right, "MPI")):
        errors = []
        validate_structure(path, errors)
        for error in errors:
            add_issue(report, f"{side} structure: {error}")
    lines_a, lines_b = left.read_text().splitlines(), right.read_text().splitlines()
    if len(lines_a) != len(lines_b):
        add_issue(report, "Different line counts", str(len(lines_a)), str(len(lines_b)))
    matrix_file = left.name.endswith((".gjhfs", ".cgjhfs"))
    try:
        nvec = int(lines_a[1].strip()) if matrix_file else 0
    except (ValueError, IndexError):
        nvec = 0
    context = {"matrix_file": matrix_file, "nvec": nvec, "line_index": 0,
               "states": [], "section": None, "matrix_index": 0,
               "energy_section": "Eigenenergy", "interaction": False}
    for line_index, (line_a, line_b) in enumerate(zip(lines_a, lines_b)):
        context["line_index"] = line_index
        if matrix_file:
            for section, heading in enumerate(HEADINGS):
                if heading in line_a:
                    context["section"], context["matrix_index"] = section, 0
        for pattern, reason in ((OVERFLOW, "Fortran overflow field"),
                                (NONFINITE, "NaN or infinity"),
                                (BAD_EXPONENT, "Invalid exponent")):
            if pattern.search(line_a) or pattern.search(line_b):
                add_issue(report, reason, line_a.strip(), line_b.strip())
        numbers_a, numbers_b = list(NUMBER.finditer(line_a)), list(NUMBER.finditer(line_b))
        if NUMBER.sub("#", line_a).strip() != NUMBER.sub("#", line_b).strip():
            add_issue(report, "Different labels or structure", line_a.strip(), line_b.strip())
        if len(numbers_a) != len(numbers_b):
            add_issue(report, "Different numeric field counts", str(len(numbers_a)), str(len(numbers_b)))
        descriptions = describe_line(line_a, numbers_a, context)
        for i, (number_a, number_b) in enumerate(zip(numbers_a, numbers_b)):
            token_a, token_b = number_a.group(), number_b.group()
            variable, initial, final = descriptions[i]
            try:
                a = float(token_a.replace("D", "E").replace("d", "e"))
                b = float(token_b.replace("D", "E").replace("d", "e"))
            except ValueError:
                add_issue(report, variable, token_a, token_b, initial, final, numeric=True)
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
            if math.copysign(1.0, a) != math.copysign(1.0, b):
                passed = False
            elif integer:
                passed = int(token_a) == int(token_b)
            else:
                passed = math.isclose(a, b, rel_tol=1e-10, abs_tol=printed_unit(token_a))
            report["rows"].append((variable, initial, final, output_token(token_a),
                                   output_token(token_b), absolute, relative,
                                   "PASS" if passed else "FAIL"))
            report["numeric_count"] += 1
            report["numeric_passed" if passed else "numeric_failed"] += 1
    if report["numeric_count"] == 0:
        add_issue(report, "No numeric result fields found")


def color_status(status, enabled):
    if not enabled:
        return status
    code = "\033[32m" if status.strip() == "PASS" else "\033[31m"
    return f"{code}{status}\033[0m"


def render_row(row):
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
    rendered = [render_row(row) for row in report["rows"]]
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
    print("=" * 72)
    print(f"FILE SUMMARY: {report['name']}")
    print("=" * 72)
    print(f"Numerical values compared: {report['numeric_count']}")
    print(f"Passed:                     {report['numeric_passed']}")
    print(f"Failed:                     {report['numeric_failed']}")
    print(f"Structure/format failures:  {report['other_failed']}")
    print(f"Maximum absolute difference: {display(report['absolute'][0])}")
    print(f"Maximum relative difference: {display(report['relative'][0])}")
    status = "FAIL" if report["numeric_failed"] or report["other_failed"] else "PASS"
    print(f"FILE STATUS: {color_status(status, color)}")


def print_final(reports, color):
    print("\n" + "=" * 72)
    print("FINAL SUMMARY")
    print("=" * 72)
    headers = ("File", "Numerical values compared", "Passed", "Failed", "Status")
    entries = [(r["name"], str(r["numeric_count"]), str(r["numeric_passed"]),
                str(r["numeric_failed"]),
                "FAIL" if r["numeric_failed"] or r["other_failed"] else "PASS")
               for r in reports]
    totals = tuple(sum(int(row[i]) for row in entries) for i in (1, 2, 3))
    other_total = sum(r["other_failed"] for r in reports)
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
    for label, key in (("absolute", "absolute"), ("relative", "relative")):
        report = max(reports, key=lambda item: item[key][0])
        value, variable, initial, final = report[key]
        print(f"Maximum {label} difference: {display(value)}")
        print(f"  File: {report['name']}; variable: {variable}")
        if initial or final:
            print(f"  States: {initial} -> {final}")
    print(f"OVERALL STATUS: {color_status(overall, color)}")
    return overall == "PASS"


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("serial_dir", type=Path, metavar="SERIAL_DIR")
    parser.add_argument("mpi_dir", type=Path, metavar="MPI_DIR")
    parser.add_argument("state", metavar="STATE")
    parser.add_argument("--ci", action="store_true", help="CI mixing file (.cm)")
    parser.add_argument("--offdiag", action="store_true", help="off-diagonal matrix mode")
    args = parser.parse_args()
    try:
        serial = output_files(args.serial_dir, args.state)
        parallel = output_files(args.mpi_dir, args.state)
    except ValueError as exc:
        parser.error(str(exc))
    base = args.state + (".c" if args.ci else ".")
    expected = {base + "h"}
    if args.offdiag:
        expected.add(base + "gjhfs")
    reports = []
    for name in sorted(expected | serial.keys() | parallel.keys()):
        report = new_report(name, args.serial_dir / name, args.mpi_dir / name)
        if name not in expected:
            add_issue(report, "Unexpected result file")
        compare_file(report)
        reports.append(report)
    color = sys.stdout.isatty() and os.environ.get("TERM", "dumb") != "dumb" and "NO_COLOR" not in os.environ
    for report in reports:
        print_report(report, color)
    if not print_final(reports, color):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
