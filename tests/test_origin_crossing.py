"""Check the endpoint recorded by ParticleTest against the signed proposal."""
import csv
import math
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

BIN = Path(os.environ.get("HELPROP_BIN", Path(__file__).resolve().parents[1])).resolve()


def direction(theta, phi):
    return (math.sin(theta) * math.cos(phi), math.sin(theta) * math.sin(phi),
            math.cos(theta))


class OriginCrossingTest(unittest.TestCase):
    def step(self, seed, rin=0.2):
        with tempfile.TemporaryDirectory() as folder:
            subprocess.run([BIN / "ParticleTest", "--ekin=5", "--D0=2", "--polarity=1",
                            "--max-step=1", "--radial-cap=first", f"--rin={rin}",
                            f"--seed={seed}", "step.csv"], cwd=folder, check=True,
                           capture_output=True, timeout=15)
            with (Path(folder) / f"s{seed}_step.csv").open() as f:
                start, end = csv.DictReader(f)
        return start, end

    def check_step(self, seed, crossed, reflected):
        start, end = self.step(seed)
        r = float(start["r[AU]"])
        q = r + float(start["dr[AU]"])
        self.assertEqual(q < 0, crossed)
        self.assertEqual(abs(q) < 0.2, reflected)
        radius = 0.4 - abs(q) if reflected else abs(q)
        self.assertEqual(int(end["nflect"]), int(reflected))
        self.assertAlmostEqual(float(end["r[AU]"]), radius, delta=1e-5)

        # Compare directions in Cartesian space so that angle wrapping is immaterial.
        raw = direction(float(start["theta[rad]"]) + float(start["dtheta[rad]"]),
                        float(start["phi[rad]"]) + float(start["dphi[rad]"]))
        theta, phi = float(end["theta[rad]"]), float(end["phi[rad]"])
        self.assertTrue(0 <= theta <= math.pi and 0 <= phi < 2 * math.pi)
        for component, expected in zip(direction(theta, phi), raw):
            self.assertAlmostEqual(component, -expected if crossed else expected, delta=2e-5)

        # Here V is constant in r, so the secant of r^2 V is (r + radius) V.
        dt = float(start["t[month]"]) * 30 * 86400
        speed = float(start["Vs[km/s]"]) / 149600000
        ek = float(start["Ek[GeV]"])
        p2_over_e = ek * (ek + 2 * 0.93827) / (ek + 0.93827)
        expected = (r + radius) * speed * dt * p2_over_e / (3 * max(r, radius)**2)
        # The upstream trajectory log rounds to six significant digits.
        self.assertAlmostEqual(float(start["dEk[GeV]"]), expected, delta=3e-5 * expected)
        self.assertAlmostEqual(float(end["Ek[GeV]"]), ek + expected, delta=1e-5)

    # Fixed first-step proposals for GCC/libstdc++.
    def test_reflection_returns_to_starting_radius(self):
        # Place the boundary halfway between the full-precision proposal and 1 AU.
        start, end = self.step(4, rin=(1 + 0.8859421574145192) / 2)
        self.assertAlmostEqual(float(end["r[AU]"]), 1, places=12)
        self.assertEqual(int(end["nflect"]), 1)
        self.assertTrue(math.isfinite(float(end["Ek[GeV]"])))
        self.assertGreater(float(start["dEk[GeV]"]), 0)

    def test_crosses_origin(self):
        self.check_step(184, crossed=True, reflected=False)

    def test_crosses_origin_and_ends_inside_inner_boundary(self):
        self.check_step(109, crossed=True, reflected=True)

    def test_positive_inner_reflection(self):
        self.check_step(57, crossed=False, reflected=True)

    def test_ordinary_inward_step(self):
        self.check_step(4, crossed=False, reflected=False)


if __name__ == "__main__":
    unittest.main()
