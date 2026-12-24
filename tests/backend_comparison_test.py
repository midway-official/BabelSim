"""Small parser checks for the retained backend comparison tools."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from compare_backend_case_fields import babel_fields, foam_fields, foam_list
from prepare_backend_study import prepare_scaling


class ComparisonTest(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="babelsim-comparison-test-")
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.case = self.root / "case"

    def write(self, relative, text):
        path = self.root / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        return path

    def babel_rank(self, rank, ranks, ids):
        prefix = f"case/results/test/rank-{rank:04d}"
        self.write(prefix + "/metadata.bs", f"format babelsim_result 3\ntime 0.2\n"
                   f"rank {rank}\nranks {ranks}\nglobal_cell_count 2\n"
                   f"owned_cells {len(ids)}\nfield p scalar cell\nfield U vector cell\n")
        for name, values in (("p", lambda i: f"{i+5}"), ("U", lambda i: f"{i},0,0")):
            self.write(prefix + f"/{name}.csv", "global_id,x,y,z,value0" +
                       (",value1,value2" if name == "U" else "") + "\n" +
                       "".join(f"{i},100,200,300,{values(i)}\n" for i in ids))

    def test_uniform_and_nonuniform_foam_fields(self):
        uniform = self.write("uniform", "FoamFile { }\ninternalField uniform (1 2 3);\n")
        self.assertEqual(foam_list(uniform, 2).tolist(), [[1, 2, 3], [1, 2, 3]])
        field = self.write("nonuniform", "FoamFile { }\ninternalField nonuniform List<scalar>\n2\n(\n4\n5\n);\n")
        self.assertEqual(foam_list(field).tolist(), [[4], [5]])

    def test_babel_global_order_excludes_coordinates(self):
        self.babel_rank(0, 2, [1])
        self.babel_rank(1, 2, [0])
        fields, count, time = babel_fields(self.case, "test", 2)
        self.assertEqual((count, time), (2, .2))
        self.assertEqual(fields["U"].tolist(), [[0, 0, 0], [1, 0, 0]])
        self.assertEqual(fields["p"].tolist(), [[5], [6]])

    def test_duplicate_owned_ids_are_rejected(self):
        self.babel_rank(0, 2, [0])
        self.babel_rank(1, 2, [0])
        with self.assertRaisesRegex(ValueError, "duplicate ownership"):
            babel_fields(self.case, "test", 2)

    def test_serial_foam_and_pressure_offset(self):
        self.babel_rank(0, 1, [1, 0])
        self.write("trial/fields/processor0/p", "FoamFile { }\ninternalField nonuniform List<scalar>\n2\n(\n0\n1\n);\n")
        self.write("trial/fields/processor0/U", "FoamFile { }\ninternalField nonuniform List<vector>\n2\n(\n(0 0 0)\n(1 0 0)\n);\n")
        result = subprocess.run([sys.executable, str(ROOT / "tools/compare_backend_case_fields.py"),
                                 str(self.case), "test", str(self.case), str(self.root / "trial"),
                                 "--ranks", "1", "--pressure-demean"],
                                capture_output=True, text=True, check=True)
        comparison = json.loads(result.stdout)
        self.assertEqual(comparison["fields"]["p"]["maxAbs"], 0)
        self.assertEqual(comparison["fields"]["U"]["maxAbs"], 0)

    def test_parallel_foam_global_order(self):
        for rank, identifier in ((0, 1), (1, 0)):
            self.write(f"case/foam/processor{rank}/constant/polyMesh/cellProcAddressing",
                       f"FoamFile {{ }}\n1\n(\n{identifier}\n)\n")
            self.write(f"trial/fields/processor{rank}/p", f"FoamFile {{ }}\ninternalField uniform {identifier+1};\n")
        fields = foam_fields(self.case, self.root / "trial", 2, ["p"], 2)
        self.assertEqual(fields["p"].tolist(), [[1], [2]])

    def test_orthogonal_scaling_omits_unused_correction_controls(self):
        self.write("case/numerics/methods.bs", "time bdf2\nequation momentum {\n    convection linearUpwind\n}\n"
                   "equation pressureCorrection {\n    diffusion orthogonal\n}\n")
        self.write("case/numerics/solution.bs", "linearSolver momentum {\n}\n")
        prepare_scaling(self.case, "cavity")
        solution = (self.case / "numerics/solution.bs").read_text()
        self.assertNotIn("nonOrthogonalCorrections", solution)
        self.assertNotIn("initialNonOrthogonalCorrections", solution)
        self.assertIn("nCorrectors 2", solution)

    def test_nonorthogonal_scaling_keeps_correction_controls(self):
        self.write("case/numerics/methods.bs", "time bdf2\n")
        self.write("case/numerics/solution.bs", "linearSolver momentum {\n    relativeTol 1e-6\n}\n")
        self.write("case/physics/kOmega.bs", "kOmegaBeta 0.075\nkOmegaGamma 0.5555555555555556\n")
        prepare_scaling(self.case, "cylinder")
        solution = (self.case / "numerics/solution.bs").read_text()
        self.assertIn("nonOrthogonalCorrections 0", solution)
        self.assertIn("initialNonOrthogonalCorrections 0", solution)
        self.assertIn("nCorrectors 1", solution)


if __name__ == "__main__":
    unittest.main()
