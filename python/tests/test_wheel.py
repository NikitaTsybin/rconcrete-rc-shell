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
        data = rc.rotation_cases()
        self.assertEqual(len(data),100)
        self.assertEqual(sum(len(c["loads"]) for c in data),1297)
        case = next(c for c in data if c["id"]==9917)
        for angle in [0,45]:
            kwargs=rc.rotation_input(9917,angle)
            answer=rc.design_groups(**kwargs)
            self.assertEqual(answer["group_ids"],[1,2,3,4])
            self.assertEqual(len(answer["layers"]),case["rows"])
            self.assertTrue(rc.check_groups(**kwargs,areas=case[f"areas_{45-angle}"])["passed"])
            for x,y in zip(answer["areas"],case[f"areas_{angle}"]):
                self.assertAlmostEqual(x,y,delta=.001)

    def test_orthogonal(self):
        load=dict(n=[0.,0.,0.],m=[15.,10.,0.])
        demands=[dict(id=1,design=load,design_long=ZERO,normative=load,normative_long=ZERO)]
        limits=[[dict(cover_mm=a,area_cm2=40.,diameter_mm=14.)]for a in [35.,45.,45.,35.]]
        for m in ("classic","variable","angular","combined","layered"):
            design=rc.design_rows(SHELL,demands,limits,method=m)
            mode="layered" if m=="layered" else "strip"
            self.assertTrue(rc.check_rows(SHELL,demands,design["rows"],method=mode)["passed"])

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
