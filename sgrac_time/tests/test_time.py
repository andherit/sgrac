"""Build sgrac-time and sgrac-velocity before running these tests."""

import math
from pathlib import Path
import statistics
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
TIME = ROOT / "bin/sgrac-time"
VELOCITY = ROOT / "bin/sgrac-velocity"
EXAMPLE = next((p for p in (ROOT / "examples/iamafault/scratch_slip_raw.vtk",
                           ROOT / "examples/iamafault/slip_raw.vtk") if p.is_file()), None)
UNREACHED = 1e32

TRIANGLES = """# vtk DataFile Version 3.0
Two disconnected triangles
ASCII
DATASET POLYDATA
POINTS 6 double
0 0 0 3 0 0 0 3 0
30 0 0 33 0 0 30 3 0
POLYGONS 2 8
3 0 1 2 3 3 4 5
POINT_DATA 6
VECTORS direction double
1 0 0 1 0 0 1 0 0 1 0 0 1 0 0 1 0 0
SCALARS rupt_time double 1
LOOKUP_TABLE default
2.5 1e32 1e32
5.0 1e32 1e32
METADATA
COMPONENT_NAMES
arrival

SCALARS point_id int 1
LOOKUP_TABLE default
1 2 3 4 5 6
CELL_DATA 2
FIELD CellFields 1
region 1 2 int
4 6
SCALARS velocity double 1
LOOKUP_TABLE default
3 6
SCALARS slip double 1
LOOKUP_TABLE default
2 7
"""


def run_time(mesh, *args):
    return subprocess.run([TIME, *args], input=mesh, capture_output=True, text=True, timeout=60)


def split_arrivals(vtk, count):
    before, values_and_tail = vtk.split("SCALARS rupt_time double 1\nLOOKUP_TABLE default\n")
    lines = values_and_tail.splitlines(keepends=True)
    values = []
    for i, line in enumerate(lines, start=1):
        values.extend(map(float, line.split()))
        if len(values) >= count:
            return values, before, "".join(lines[i:])
    raise AssertionError("rupt_time payload incomplete")


def planar_grid(width, spacing):
    points = [(x * spacing, y * spacing, 0) for y in range(width) for x in range(width)]
    cells = []
    for y in range(width - 1):
        for x in range(width - 1):
            node = y * width + x
            cells.extend(((node, node + 1, node + width),
                          (node + 1, node + width + 1, node + width)))
    records = ["# vtk DataFile Version 3.0", "Planar grid", "ASCII", "DATASET POLYDATA",
               f"POINTS {len(points)} double"]
    records.extend(" ".join(map(str, point)) for point in points)
    records.append(f"POLYGONS {len(cells)} {4 * len(cells)}")
    records.extend(f"3 {a} {b} {c}" for a, b, c in cells)
    return points, "\n".join(records) + "\n"


class TimeTest(unittest.TestCase):
    def assert_only_arrivals_changed(self, before, after, count):
        _, old_prefix, old_tail = split_arrivals(before, count)
        times, new_prefix, new_tail = split_arrivals(after, count)
        self.assertEqual((new_prefix, new_tail), (old_prefix, old_tail))
        self.assertEqual(len(times), count)
        return times

    def test_multiple_start_times_and_attribute_preservation(self):
        result = run_time(TRIANGLES)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("starting trilateration", result.stderr)
        self.assertTrue(result.stdout.startswith("# vtk"))
        self.assertEqual(self.assert_only_arrivals_changed(TRIANGLES, result.stdout, 6),
                         [2.5, 3.5, 3.5, 5.0, 5.5, 5.5])

    def test_disconnected_nodes_keep_sentinel(self):
        mesh = TRIANGLES.replace("5.0 1e32 1e32", "1e32 1e32 1e32")
        result = run_time(mesh)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("3 node(s) remain unreached", result.stderr)
        self.assertEqual(split_arrivals(result.stdout, 6)[0], [2.5, 3.5, 3.5] + [UNREACHED] * 3)

    def test_invalid_inputs(self):
        cases = {
            "missing velocity": TRIANGLES.replace("SCALARS velocity", "SCALARS speed"),
            "missing arrivals": TRIANGLES.replace("SCALARS rupt_time", "SCALARS other"),
            "negative speed": TRIANGLES.replace("\n3 6\n", "\n-3 6\n"),
            "zero speed": TRIANGLES.replace("\n3 6\n", "\n3 0\n"),
            "nonfinite speed": TRIANGLES.replace("\n3 6\n", "\n3 1e999\n"),
            "NaN speed": TRIANGLES.replace("\n3 6\n", "\n3 NaN\n"),
            "no source": TRIANGLES.replace("2.5 1e32", "1e32 1e32").replace("5.0 1e32", "1e32 1e32"),
            "invalid start time": TRIANGLES.replace("2.5 1e32", "2e32 1e32"),
            "short scalar": TRIANGLES.replace("\n3 6\n", "\n3\n"),
            "too many arrivals": TRIANGLES.replace("5.0 1e32 1e32", "5.0 1e32 1e32 1e32"),
        }
        for case, mesh in cases.items():
            with self.subTest(case=case):
                result = run_time(mesh)
                self.assertNotEqual(result.returncode, 0)
                self.assertEqual(result.stdout, "")
                self.assertIn("sgrac-", result.stderr)

    def test_planar_analytical_reference(self):
        width, speed = 21, 3000
        points, mesh = planar_grid(width, 300)
        source = len(points) // 2
        initialized = subprocess.run([VELOCITY, "type=constant", f"velocity={speed}", f"source={source + 1}"],
                                     input=mesh, capture_output=True, text=True, timeout=60, check=True)
        result = run_time(initialized.stdout)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertNotIn("unreached", result.stderr)
        values = self.assert_only_arrivals_changed(initialized.stdout, result.stdout, len(points))
        errors = [value - math.dist(point, points[source]) / speed for point, value in zip(points, values)]
        print(f"Planar grid ({len(points)} nodes), errors in s: min={min(errors):.9g}, max={max(errors):.9g}, "
              f"MAE={statistics.mean(map(abs, errors)):.9g}, RMS={math.sqrt(statistics.mean(e**2 for e in errors)):.9g}")
        self.assertEqual(values[source], 0)
        self.assertTrue(all(math.isfinite(value) and 0 <= value < UNREACHED for value in values))
        self.assertLess(max(map(abs, errors)), 0.1)

    @unittest.skipUnless(EXAMPLE is not None, "local Iamafault slip mesh unavailable")
    def test_iamafault_pipeline_and_file_output(self):
        with tempfile.TemporaryDirectory() as directory:
            initialized = Path(directory) / "scratch_velocity.vtk"
            propagated = Path(directory) / "scratch_time.vtk"
            args = [VELOCITY, "type=constant", "velocity=3000", "source=123", f"in={EXAMPLE}"]
            subprocess.run([*args, f"out={initialized}"], check=True, capture_output=True, timeout=60)
            subprocess.run([TIME, f"in={initialized}", f"out={propagated}"],
                           check=True, capture_output=True, timeout=60)
            redirected = run_time(initialized.read_text())
            self.assertEqual(redirected.returncode, 0, redirected.stderr)
            with subprocess.Popen(args, stdout=subprocess.PIPE) as upstream:
                piped = subprocess.run([TIME, "in=-", "out=-"], stdin=upstream.stdout,
                                       capture_output=True, text=True, timeout=60)
                self.assertEqual(upstream.wait(timeout=60), 0)
            self.assertEqual(piped.returncode, 0, piped.stderr)
            self.assertIn("starting trilateration", piped.stderr)
            self.assertNotIn("unreached", piped.stderr)
            self.assertTrue(piped.stdout.startswith("# vtk"))
            self.assertEqual(piped.stdout, redirected.stdout)
            self.assertEqual(piped.stdout, propagated.read_text())
            count = int(initialized.read_text().splitlines()[4].split()[1])
            times = self.assert_only_arrivals_changed(initialized.read_text(), piped.stdout, count)
            self.assertEqual(times[122], 0)
            self.assertTrue(all(math.isfinite(value) and 0 <= value < UNREACHED for value in times))


if __name__ == "__main__":
    unittest.main()
