import unittest
import numpy as np
import pandas as pd
from scipy.integrate import quad
from src.trial import design,event_target,event_probability,simulate,analyze,km,ACCRUAL,FOLLOWUP,DROPOUT
class TestTrial(unittest.TestCase):
    def test_event_formula(self):
        self.assertEqual(event_target(.7),247)
        self.assertEqual(design()["total_n"]%2,0)
        self.assertGreaterEqual(design()["expected_events"],design()["required_events"])
    def test_probability(self):
        rate=.057
        expected=quad(lambda a:rate/(rate+DROPOUT)*(1-np.exp(-(rate+DROPOUT)*(ACCRUAL+FOLLOWUP-a))),0,ACCRUAL)[0]/ACCRUAL
        self.assertAlmostEqual(event_probability(rate),expected,12)
    def test_logrank(self):
        d=pd.DataFrame({"time_month":[1,2,3,4],"arm":[0,1,0,1],"event":[1,1,1,0]})
        # O-E = -.5 + (1-2/3) - .5 = -2/3; V = .25+2/9+.25.
        from scipy.stats import norm
        self.assertAlmostEqual(analyze(d)["logrank_p"],2*norm.sf(abs((-2/3)/np.sqrt(.25+2/9+.25))),10)
    def test_km(self):
        t,s=km(pd.DataFrame({"time_month":[1,2,3,4],"event":[1,0,1,0]}))
        np.testing.assert_allclose(s,[1,.75,.75,.375,.375])
    def test_simulate(self):
        x=simulate(100,.7,np.random.default_rng(1))
        pd.testing.assert_frame_equal(x,simulate(100,.7,np.random.default_rng(1)))
        self.assertEqual(x.arm.sum(),50)
        self.assertTrue((x.time_month<=30-x.entry_month+1e-10).all())
        self.assertTrue(x.event.isin([0,1]).all())
if __name__=="__main__": unittest.main()
