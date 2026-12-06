import math
import unittest
from m3_runtime.manager import simulate


class TetOTests(unittest.TestCase):
    def test_activation_then_decay(self):
        task = dict(formula_version="teto7_v1", tick_seconds=1, initial_M=0,
                    k_on=1, k_off=1, k_trs=2, n=[1,0])
        result = simulate(task)
        a,b = result["trace"]
        m = (1-math.exp(-2))/2
        self.assertAlmostEqual(a["M"], m)
        self.assertEqual(b["previous_M"], a["M"])
        self.assertAlmostEqual(b["M"], m*math.exp(-1))
        self.assertAlmostEqual(result["window_total"], 1-m+2*m*(1-math.exp(-1)))
        task.update(k_on=0,k_off=0,initial_M=.25)
        self.assertEqual(simulate(task)["window_total"],1)
