"""Run with python3 tests/test_signed_exits.py after building the two executables."""
import csv
import math
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

BIN = Path(os.environ.get("HELPROP_BIN", Path(__file__).resolve().parents[1])).resolve()
# Fixed proton examples for the GCC/libstdc++ build.
SHOCK = ["--seed=55", "--number=1", "--etoa=.43299,.6,2", "--polarity=-1",
         "--B0=7.439085177145898", "--angle=1.1748961871489882",
         "--indexA=.5531772654503584", "--indexB=1.284656091593206", "--D0=.12653442404776516"]
FAST = ["--seed=341", "--polarity=1", "--B0=7.658335577696562", "--angle=71.1233827052638",
        "--indexA=1.464642982929945", "--indexB=.9629726316779852", "--D0=5.490238719975262"]


class ExitTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def invoke(self, program, *args, ok=True):
        run = subprocess.run([BIN/program, *args], cwd=self.root, capture_output=True,
                             text=True, timeout=30)
        self.assertEqual(run.returncode, 0 if ok else 1, run.stderr)

    def test_signed_shift_is_valid_for_event_and_matrix(self):
        (self.root/"lis").write_text("# E F\n0.01 1\n1 1\n1000 1\n")
        self.invoke("HelProp", *SHOCK, "--exit-audit=exits", "--spectrum-mode=events", "lis", "spectrum")
        row, seed, valid, delta, radius = (self.root/"exits").read_text().splitlines()[0].split()
        self.assertEqual((row, seed, valid), ("0", "55", "1"))
        self.assertGreaterEqual(float(radius), 100)
        self.assertLess(float(delta), 0)
        e = .43299
        t = e + float(delta)
        self.assertGreater(t, 0)
        flux = float((self.root/"spectrum").read_text().splitlines()[1].split()[1])
        self.assertAlmostEqual(flux, e*(e+1.876544)/(t*(t+1.876544)), places=7)
        self.invoke("HelProp", *SHOCK, "--matrix-refine=48", "matrix")
        header, values, _ = (self.root/"matrix").read_text().splitlines()
        axis = list(map(float, header.split()[1:]))
        mass = list(map(float, values.split()[1:]))
        self.assertEqual(len(axis), 48)
        self.assertEqual(sum(mass), 1)
        self.assertLess(axis[mass.index(1)], e)

    def test_radial_cap_and_step_limit(self):
        def track(mode, n):
            self.invoke("ParticleTest", *FAST, "--ekin=61", "--radial-cap="+mode,
                        "--max-step="+str(n), "path.csv")
            with (self.root/"s341_path.csv").open() as f:
                return list(csv.DictReader(f))
        off, first, every = [track(m, 3) for m in ("off", "first", "all")]
        self.assertEqual(len(track("first", 1)), 2)  # one update and the final state
        self.assertEqual(off[0]["t[month]"], first[0]["t[month]"])
        self.assertEqual(first[0], every[0])
        self.assertEqual(first[1]["t[month]"], every[1]["t[month]"])
        light_au_month = 2.99792e8 * 30 * 86400 / 1.496e11
        limit = float(first[0]["t[month]"]) * light_au_month
        self.assertGreater(float(off[0]["dr[AU]"]), limit)
        self.assertTrue(math.isclose(float(first[0]["dr[AU]"]), limit, rel_tol=1e-5))
        self.assertGreater(float(first[1]["dr[AU]"]), float(every[1]["dr[AU]"]))
        self.assertTrue(math.isclose(float(first[1]["r[AU]"]), 1+limit, rel_tol=1e-5))

    def test_off_matches_default_and_thread_order(self):
        opts = [*FAST, "--number=8", "--etoa=61,100,2", "--matrix-refine=32"]
        self.invoke("HelProp", *opts, "--exit-audit=a", "default")
        self.invoke("HelProp", *opts, "--radial-cap=off", "--nthread=2", "--exit-audit=b", "off")
        for x, y in [("a", "b"), ("default", "off")]:
            self.assertEqual((self.root/x).read_bytes(), (self.root/y).read_bytes())

    def test_bad_mode_aliasing_and_empty_grid(self):
        opts = [*FAST, "--number=1", "--etoa=61,100,2"]
        self.invoke("HelProp", *opts, "--radial-cap=bad", "m", ok=False)
        self.invoke("HelProp", *opts, "--exit-audit=./m", "m", ok=False)
        self.invoke("HelProp", *opts, "--elis=.01,.02,2", "m", ok=False)
        self.assertFalse((self.root/"m").exists())


if __name__ == "__main__":
    unittest.main()
