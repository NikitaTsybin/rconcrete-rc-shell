"""Проверка установленного wheel без доступа к исходному дереву."""
import math
import unittest
import rconcrete_rc_shell as rc


ZERO = dict(n=[0., 0., 0.], m=[0., 0., 0.])
SHELL = dict(thickness_mm=200., settings=dict(concrete=2, steel=0))
LAYERS = [dict(id=i, group=1 if i<=2 else 2, cover_mm=35.,
               face="MinusZ" if i%2 else "PlusZ", diameter_mm=20.,
               area_cm2=50. if i<=2 else 5., angle_deg=45. if i<=2 else 135.)
          for i in range(1,5)]


class WheelTest(unittest.TestCase):
    def test_no_embedded_regression_data(self):
        self.assertFalse(hasattr(rc._native, "ROTATION_CASES"))
        from pathlib import Path
        package = Path(rc.__file__).parent
        self.assertFalse(list(package.rglob("rotated_uls.json")))

    def test_n09(self):
        f = dict(n=[2200.,2200.,1800.], m=[0.,0.,0.])
        demands = [dict(id=1,design=f,design_long=ZERO)]
        q = [2.,2.,0.,0.,0.,0.]
        r = rc.resultants(SHELL,LAYERS,q)
        for actual, expected in zip(r["n"], f["n"]):
            self.assertAlmostEqual(actual, expected)
        self.assertEqual(len(r["jacobian"]),6)
        self.assertTrue(rc.strength(SHELL,LAYERS,f)["passed"])
        self.assertTrue(rc.check_groups(SHELL,LAYERS,demands,[50.,5.])["passed"])
        self.assertEqual(rc.design_groups(SHELL,LAYERS,demands)["total_cm2"],110.)
        # Nxy в осях сетки равно 1600 кН/м, выше предела 1450.
        bad = [dict(id=2,design=dict(n=[-1600.,1600.,0.],m=[0.,0.,0.]),design_long=ZERO)]
        report=rc.check_groups(SHELL,LAYERS,bad,[50.,5.])
        self.assertFalse(report["passed"])
        self.assertTrue(report["error"])

    def test_rotation(self):
        # Одна и та же мембранная нагрузка в исходной и повёрнутой системах.
        layouts = []
        for angle, n in [(0, [4000., 400., 0.]), (45, [2200., 2200., 1800.])]:
            layers = [dict(v, angle_deg=v["angle_deg"]-45+angle, area_cm2=3.) for v in LAYERS]
            data = dict(shell=SHELL, layers=layers,
                        demands=[dict(id=1, design=dict(n=n, m=ZERO["m"]), design_long=ZERO)])
            layouts.append((data, rc.design_groups(**data)["areas"]))
        for i, (data, areas) in enumerate(layouts):
            other = layouts[1-i][1]
            self.assertTrue(rc.check_groups(**data, areas=other)["passed"])
            for x, y in zip(areas, other):
                self.assertAlmostEqual(x, y, delta=.001)

    def test_orthogonal(self):
        load=dict(n=[0.,0.,0.],m=[15.,10.,0.])
        demands=[dict(id=1,design=load,design_long=ZERO,normative=load,normative_long=ZERO)]
        limits=[[dict(cover_mm=a,area_cm2=40.,diameter_mm=14.)]for a in [35.,45.,45.,35.]]
        for m in ("classic","variable","angular","combined","layered"):
            design=rc.design_rows(SHELL,demands,limits,method=m)
            mode="layered" if m=="layered" else "strip"
            self.assertTrue(rc.check_rows(SHELL,demands,design["rows"],method=mode)["passed"])

    def test_service_examples(self):
        from rconcrete_rc_shell.service_demo import plate, wall
        for make in (plate, wall):
            data = make()
            result = rc.design_service(**data)
            self.assertTrue(result["passed"])
            self.assertTrue(result["service"]["passed"])
            self.assertEqual(result["strength_areas"], rc.design_groups(**data)["areas"])
            self.assertTrue(all(b >= a for a, b in zip(result["strength_areas"], result["areas"])))
            check = rc.check_service(**data, areas=result["areas"])
            self.assertTrue(check["passed"], check)
            self.assertEqual(check["layers"], result["layers"])
            self.assertAlmostEqual(sum(row["area_cm2"] for row in check["layers"]), result["total_cm2"])
            for width in ("long_mm", "short_mm"):
                self.assertAlmostEqual(result["service"][width], check["service"][width], places=7)
            if make is wall:
                self.assertEqual(result["group_ids"], [1, 2])
                self.assertAlmostEqual(2 * sum(result["areas"]), result["total_cm2"])
            else:
                self.assertEqual(result["group_ids"], [1, 2, 3, 4])
                self.assertTrue(any(x["id"] == 7 for x in result["layers"]))
                self.assertGreater(result["service"]["long_mm"], 0)
                for row in result["layers"]:
                    if row["id"] in (5, 6):
                        self.assertEqual(row["area_cm2"], 3.0)

    def test_service_rejects_missing_loads(self):
        from rconcrete_rc_shell.service_demo import plate
        for field in ("normative", "normative_long"):
            data = plate()
            del data["demands"][0][field]
            with self.assertRaises(ValueError):
                rc.design_service(**data)
        with self.assertRaises(ValueError):
            rc.check_service(**plate(), areas=None)

    def test_service_rejects_underreinforcement(self):
        from rconcrete_rc_shell.service_demo import plate
        report = rc.check_service(**plate(), areas=[3., 3., 3., 3.])
        self.assertFalse(report["passed"])
        self.assertFalse(report["strength_passed"])
        self.assertTrue(report["strength_error"])

    def test_invalid_input(self):
        with self.assertRaises(ValueError):
            rc.design_groups(SHELL,LAYERS,[])
        with self.assertRaises(ValueError):
            rc.strength(dict(thickness_mm=200,settings={"concret":2}),LAYERS,ZERO)
        with self.assertRaises(ValueError):
            rc.resultants(SHELL,LAYERS,[math.nan]*6)
        with self.assertRaises(ValueError):
            rc.check_rows(SHELL,[dict(id=1,design=ZERO,design_long=ZERO)],[[]]*4)
        with self.assertRaises(ValueError):
            rc.check_groups(SHELL,LAYERS,[],None)


if __name__ == "__main__":
    print("rconcrete-rc-shell",rc.__version__,rc.__file__)
    unittest.main(verbosity=2)
