"""
direction_targets.py

Resolve the coordinate targets of `direction` entries before the chain builder
sees them.

A `direction` entry can point a carbon at a fixed point instead of at another
sugar.  The point is written in one of two ways, the same convention that
pipeline.resolve_coordinates already uses for PEtN and lipid targets,
midpoints and connection blobs:

    ['GlcNAc_10', 'C1', [12]]               one number: row 12 of the
                                            coordinates CSV (counted from 0
                                            after the header)
    ['GlcNAc_10', 'C1', [x, y, z]]          three numbers: an explicit point

The coordinate may also come first ([[12], 'GlcNAc_10', 'C1']) or sit in the
acceptor slot of the six element form
([donor, donor_C, [12], None, 'beta', name]).

A CSV row is read as [X (Angstrom), Y (Angstrom), Height], exactly what
pipeline.load_circle_data returns as `circles`; the Z (Angstrom) column is
brightness and is not used here.

Before this module existed, `direction` entries reached the builder
unresolved, and np.array([12]) was broadcast to the point (12, 12, 12).
check_coordinate_target() lets the builder refuse such a target instead.
"""

import numbers

import numpy as np


def _is_number(value):
    """True for int or float values (numpy scalars included), never for bool."""
    return isinstance(value, numbers.Real) and not isinstance(value, (bool, np.bool_))


def _is_coordinate(value):
    return isinstance(value, (list, tuple, np.ndarray))


def resolve_target(value, circles, label="target"):
    """
    Turn one coordinate target into a plain [x, y, z] list of floats.

    value   : [row] or [x, y, z]
    circles : (N, 3) array of [X, Y, Height] rows from the coordinates CSV
    label   : name used in error messages, for example 'GlcNAc_10.C1'

    Raises ValueError for anything else, so a bad target stops the run with a
    clear message instead of being broadcast by numpy.
    """
    items = list(value)

    if len(items) == 1:
        row = items[0]
        if not isinstance(row, numbers.Integral) or isinstance(row, (bool, np.bool_)):
            raise ValueError(
                f"direction target for {label}: a one number target must be an "
                f"integer row of the coordinates CSV, got {value!r}")
        row = int(row)
        if circles is None:
            raise ValueError(
                f"direction target for {label}: row {row} given but no "
                f"coordinates CSV was loaded")
        n_rows = len(circles)
        if row < 0 or row >= n_rows:
            raise ValueError(
                f"direction target for {label}: row {row} is outside the "
                f"coordinates CSV, which has {n_rows} rows counted from 0")
        return [float(v) for v in circles[row]]

    if len(items) == 3:
        if not all(_is_number(v) for v in items):
            raise ValueError(
                f"direction target for {label}: [x, y, z] must be three "
                f"numbers, got {value!r}")
        return [float(v) for v in items]

    raise ValueError(
        f"direction target for {label}: expected [row] or [x, y, z], "
        f"got {value!r} ({len(items)} values)")


def resolve_direction_targets(direction_entries, circles, verbose=True):
    """
    Return a copy of the `direction` list with every coordinate target resolved
    to [x, y, z].  Entries between two sugars are returned unchanged.
    """
    if not direction_entries:
        return direction_entries

    resolved = []
    report = []

    for entry in direction_entries:
        entry = list(entry)

        if len(entry) == 3 and _is_coordinate(entry[2]):
            label = f"{entry[0]}.{entry[1]}"
            original = entry[2]
            entry[2] = resolve_target(original, circles, label)
            report.append((label, original, entry[2]))

        elif len(entry) == 3 and _is_coordinate(entry[0]):
            label = f"{entry[1]}.{entry[2]}"
            original = entry[0]
            entry[0] = resolve_target(original, circles, label)
            report.append((label, original, entry[0]))

        elif len(entry) == 6 and _is_coordinate(entry[2]):
            label = f"{entry[0]}.{entry[1]}"
            original = entry[2]
            entry[2] = resolve_target(original, circles, label)
            report.append((label, original, entry[2]))

        resolved.append(entry)

    if verbose and report:
        print("\n" + "=" * 70)
        print("DIRECTION TARGETS")
        print("=" * 70)
        for label, original, xyz in report:
            source = (f"row {int(list(original)[0])}" if len(list(original)) == 1
                      else "explicit")
            print(f"  {label:<22} {source:<10} "
                  f"({xyz[0]:.3f}, {xyz[1]:.3f}, {xyz[2]:.3f}) A")

    return resolved


def check_coordinate_target(coord, label="target"):
    """
    Guard for the chain builder: a coordinate target must already be [x, y, z].

    A one number target here means the row was never looked up; numpy would
    silently broadcast it to (n, n, n).
    """
    items = list(coord)
    if len(items) != 3 or not all(_is_number(v) for v in items):
        raise ValueError(
            f"coordinate target for {label} must be [x, y, z], got {coord!r}. "
            f"A one number target is a row of the coordinates CSV; resolve it "
            f"with resolve_direction_targets() before building the chain.")
