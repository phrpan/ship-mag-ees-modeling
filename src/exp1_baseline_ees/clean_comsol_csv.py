#!/usr/bin/env python3
"""Convert one COMSOL reduced-field table to the project's six-column CSV.

The input must contain x/y/z and the three reduced-field components. Pass
--field-unit T when exporting mu0_const*mfnc.redH*; pass A/m when exporting
mfnc.redH* directly. No background field is ever added by this script.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
import sys
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

MU0 = 4.0 * math.pi * 1.0e-7
OUTPUT_COLUMNS = ("x_m", "y_m", "z_m", "Bx_T", "By_T", "Bz_T")
STANDARD_AXIS = tuple(-40.0 + 2.0 * index for index in range(41))
COORDINATE_TOLERANCE_M = 1.0e-6


def normalize_header(header: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", header.strip().lower())


def find_column(headers: Sequence[str], component: str) -> str:
    normalized = {header: normalize_header(header) for header in headers}
    aliases = {
        "x": {"x", "xm", "xcoord", "xcoordinate"},
        "y": {"y", "ym", "ycoord", "ycoordinate"},
        "z": {"z", "zm", "zcoord", "zcoordinate"},
    }
    if component in aliases:
        matches = [h for h, n in normalized.items() if n in aliases[component]]
    else:
        axis = component[-1].lower()
        # Accept explicitly named B components or COMSOL's reduced H variables.
        # Deliberately do not match total-field labels such as Bx_total.
        matches = []
        for header, name in normalized.items():
            short_name = component.lower().replace("_", "")
            if name in {short_name, short_name + "t"}:
                matches.append(header)
            elif name.endswith(
                ("redh" + axis, "redh" + axis + "t", "redh" + axis + "am")
            ):
                matches.append(header)
    if len(matches) != 1:
        raise ValueError(
            "Expected exactly one input column for %s; matched %r among %r"
            % (component, matches, list(headers))
        )
    return matches[0]


def read_rows(source: Path) -> Tuple[List[str], List[Dict[str, str]]]:
    with source.open("r", encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        if not reader.fieldnames:
            raise ValueError("Input CSV has no header row.")
        reader.fieldnames = [header.strip() for header in reader.fieldnames]
        headers = reader.fieldnames
        if any(not header for header in headers) or len(set(headers)) != len(headers):
            raise ValueError("Input CSV contains blank or duplicate column names.")
        rows = list(reader)
    if not rows:
        raise ValueError("Input CSV contains no data rows.")
    return headers, rows


def validate_standard_grid(coordinates: Sequence[Tuple[float, float, float]]) -> None:
    if len(coordinates) != 1681:
        raise ValueError(
            "Expected 1681 points for the standard 41x41 plane; got %d."
            % len(coordinates)
        )

    observed_points = set()
    z_values = []
    for x_value, y_value, z_value in coordinates:
        x_nearest = min(STANDARD_AXIS, key=lambda value: abs(value - x_value))
        y_nearest = min(STANDARD_AXIS, key=lambda value: abs(value - y_value))
        if (
            abs(x_value - x_nearest) > COORDINATE_TOLERANCE_M
            or abs(y_value - y_nearest) > COORDINATE_TOLERANCE_M
        ):
            raise ValueError("Input coordinates do not match the standard 2 m grid.")
        observed_points.add((x_nearest, y_nearest))
        z_values.append(z_value)

    if len(observed_points) != 1681:
        raise ValueError("Input grid contains duplicate or missing x/y points.")
    if max(z_values) - min(z_values) > COORDINATE_TOLERANCE_M:
        raise ValueError("Input rows do not lie on a single z plane.")


def convert(source: Path, destination: Path, field_unit: str) -> int:
    headers, rows = read_rows(source)
    columns = {
        "x_m": find_column(headers, "x"),
        "y_m": find_column(headers, "y"),
        "z_m": find_column(headers, "z"),
        "Bx_T": find_column(headers, "Bx"),
        "By_T": find_column(headers, "By"),
        "Bz_T": find_column(headers, "Bz"),
    }
    scale = MU0 if field_unit == "A/m" else 1.0
    converted_rows = []
    coordinates = []
    for line_number, row in enumerate(rows, start=2):
        converted: Dict[str, float] = {}
        for output_name, input_name in columns.items():
            raw = row.get(input_name, "")
            try:
                value = float(raw)
            except (TypeError, ValueError) as error:
                raise ValueError(
                    "Non-numeric value in column %r at CSV line %d: %r"
                    % (input_name, line_number, raw)
                ) from error
            if not math.isfinite(value):
                raise ValueError(
                    "Non-finite value in column %r at CSV line %d."
                    % (input_name, line_number)
                )
            if output_name.endswith("_T"):
                value *= scale
            converted[output_name] = value
        coordinates.append(
            (converted["x_m"], converted["y_m"], converted["z_m"])
        )
        output_row = {
            name: format(converted[name], ".17g")
            for name in ("x_m", "y_m", "z_m", "Bx_T", "By_T", "Bz_T")
        }
        converted_rows.append(output_row)

    validate_standard_grid(coordinates)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=OUTPUT_COLUMNS, lineterminator="\n")
        writer.writeheader()
        for output_row in converted_rows:
            writer.writerow(output_row)
    return len(rows)


def parse_args(argv: Optional[Iterable[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_csv", type=Path, help="COMSOL CSV export")
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).resolve().parents[2] / "data" / "sub_case.csv",
        help="Output path (default: repository data/sub_case.csv)",
    )
    parser.add_argument(
        "--field-unit",
        choices=("T", "A/m"),
        required=True,
        help="Unit of the three exported field columns",
    )
    return parser.parse_args(argv)


def main(argv: Optional[Iterable[str]] = None) -> int:
    args = parse_args(argv)
    try:
        count = convert(args.input_csv, args.output, args.field_unit)
    except (OSError, ValueError) as error:
        print("CSV cleaning failed: %s" % error, file=sys.stderr)
        return 2
    print("Wrote %d disturbance-field rows to %s" % (count, args.output))
    print("Output columns: %s" % ",".join(OUTPUT_COLUMNS))
    print("Background field was not added.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
