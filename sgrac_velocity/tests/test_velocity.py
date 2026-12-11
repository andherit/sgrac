"""Run after building, with python3 -m unittest discover -s sgrac_velocity/tests."""

from pathlib import Path
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
EXE = ROOT / "bin/sgrac-velocity"
EXAMPLE = ROOT / "examples/iamafault/slip_raw.vtk"
ARGS = ("type=constant", "velocity=2500.0", "source=2")

GEOMETRY = """# vtk DataFile Version 3.0
Two triangles
ASCII
DATASET POLYDATA
POINTS 4 double
0 0 0 1 0 0
0 1 0 1 1 0
METADATA
COMPONENT_NAMES
x
y
z

POLYGONS 2 8
3 0 1 2 3 1 3 2
"""
POINT_DATA = """POINT_DATA 4
VECTORS direction double
1 0 0 0 1 0
0 0 1 1 1 0
FIELD PointFields 1
node_id 1 4 int
11 12 13 14
"""
CELL_DATA = """CELL_DATA 2
SCALARS slip double 1
LOOKUP_TABLE default
2.5 4.5
METADATA
COMPONENT_NAMES
slip

"""


def run_filter(mesh, *args):
    return subprocess.run([EXE, *args], input=mesh, capture_output=True, text=True)


class VelocityTest(unittest.TestCase):
    def check_fields(self, output, points, cells, source):
        lines = output.splitlines(keepends=True)
        for field, count, expected in (
            ("velocity", cells, [2500.0] * cells),
            ("rupt_time", points, [0.0 if i == source else 1e32 for i in range(1, points + 1)]),
        ):
            header = f"SCALARS {field} double 1\n"
            self.assertEqual(lines.count(header), 1)
            start = lines.index(header)
            association = "CELL_DATA" if field == "velocity" else "POINT_DATA"
            sections = [line for line in lines[:start] if line.startswith(("CELL_DATA ", "POINT_DATA "))]
            self.assertEqual(sections[-1], f"{association} {count}\n")
            self.assertEqual(lines[start + 1], "LOOKUP_TABLE default\n")
            self.assertEqual(list(map(float, lines[start + 2:start + 2 + count])), expected)
            del lines[start:start + 2 + count]
        return "".join(lines)

    def test_section_orders_and_preservation(self):
        for attributes in (POINT_DATA + CELL_DATA, CELL_DATA + POINT_DATA, "", POINT_DATA, CELL_DATA):
            with self.subTest(attributes=attributes):
                mesh = GEOMETRY + attributes
                result = run_filter(mesh, *ARGS)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(result.stderr, "")
                original = self.check_fields(result.stdout, 4, 2, 2)
                if "CELL_DATA" not in mesh:
                    original = original.replace("CELL_DATA 2\n", "")
                if "POINT_DATA" not in mesh:
                    original = original.replace("POINT_DATA 4\n", "")
                self.assertEqual(original, mesh)

    @unittest.skipUnless(EXAMPLE.is_file(), "local Iamafault slip mesh unavailable")
    def test_iamafault_file_redirection_and_pipeline(self):
        args = (*ARGS[:2], "source=123")
        with tempfile.TemporaryDirectory() as directory:
            file = Path(directory) / "scratch_velocity_file.vtk"
            result = subprocess.run([EXE, *args, f"in={EXAMPLE}", f"out={file}"], capture_output=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            mesh = EXAMPLE.read_text()
            with EXAMPLE.open() as stream:
                redirected = subprocess.run([EXE, *args], stdin=stream, capture_output=True, text=True)
            self.assertEqual(redirected.returncode, 0, redirected.stderr)
            with subprocess.Popen(["cat", EXAMPLE], stdout=subprocess.PIPE) as producer:
                piped = subprocess.run([EXE, *args, "in=-", "out=-"],
                                       stdin=producer.stdout, capture_output=True, text=True)
                self.assertEqual(producer.wait(), 0)
            self.assertEqual(piped.returncode, 0, piped.stderr)
            self.assertEqual(file.read_text(), redirected.stdout)
            self.assertEqual(file.read_text(), piped.stdout)
            original = self.check_fields(piped.stdout, 5575, 10818, 123)
            self.assertEqual(original.removesuffix("POINT_DATA 5575\n"),
                             "".join(line.rstrip() + "\n" for line in mesh.splitlines()))

    def test_errors_leave_stdout_empty(self):
        cases = [
            (GEOMETRY, (law, velocity, source))
            for law, velocity, source in (
                ("type=inverse", ARGS[1], ARGS[2]),
                (ARGS[0], "velocity=0", ARGS[2]),
                (ARGS[0], "velocity=-1", ARGS[2]),
                (ARGS[0], "velocity=NaN", ARGS[2]),
                (ARGS[0], "velocity=1e999", ARGS[2]),
                (ARGS[0], "velocity=1,2", ARGS[2]),
                (ARGS[0], ARGS[1], "source=0"),
                (ARGS[0], ARGS[1], "source=5"),
                (ARGS[0], ARGS[1], "source=2.5"),
            )
        ]
        cases.extend((GEOMETRY, ARGS[:i] + ARGS[i+1:]) for i in range(3))
        cases.extend((mesh, ARGS) for mesh in (
            GEOMETRY.replace("3 1 3 2", "3 1 4 2"),
            GEOMETRY + POINT_DATA.replace("POINT_DATA 4", "POINT_DATA 3"),
            GEOMETRY + POINT_DATA.replace("11 12 13 14", "11 12 13"),
            GEOMETRY + CELL_DATA.replace("SCALARS slip", "SCALARS velocity"),
            GEOMETRY + POINT_DATA.replace("node_id", "rupt_time"),
        ))
        for mesh, args in cases:
            with self.subTest(mesh=mesh, args=args):
                result = run_filter(mesh, *args)
                self.assertNotEqual(result.returncode, 0)
                self.assertEqual(result.stdout, "")
                self.assertIn("sgrac-", result.stderr)


if __name__ == "__main__":
    unittest.main()
