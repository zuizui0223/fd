import itertools,unittest
import numpy as np
import pandas as pd
from goal_conditioned import evaluate,select,SUBSETS,GOALS
from reward_goal_receipt import compare
class TestGoal(unittest.TestCase):
    def test_target_specific_choice(self):
        e={t:{s:np.array([0.1 if ('tube' if t=='nectar' else 'shape') in s else 1.]) for s in SUBSETS} for t in GOALS}
        s,a=select(e,tuple(x for x in SUBSETS if len(x)==1),0.)
        self.assertEqual(a,{'nectar':('tube',),'pollen':('shape',)})
        self.assertIn(s,[('tube',),('shape',)])
    def test_nested_fixture(self):
        rows=[]
        for g in range(25):
            for a,b,c in itertools.product(range(2),repeat=3):
                rows.append(dict(genus=str(g),family=str(g//2),tube=float(a),shape=str(b),symmetry=['radial','bilateral'][c],nectar=float(a),pollen=float(b)))
        r=evaluate(pd.DataFrame(rows),'genus')['modes']['exact_budget_1']
        self.assertGreater(r['gain'],.2);self.assertEqual(r['distinct_goal_choices_folds'],5)
    def test_cost_window(self):
        d={t:{'mse':dict(no_cue=1.,symmetry=1.,tube=v,symmetry_tube_joint=v,symmetry_tube_routed=v)} for t,v in [('nectar',.7),('pollen',1.1)]}
        r=compare(d,.1,.5);self.assertAlmostEqual(r['common_minus_aware'],.1);self.assertAlmostEqual(r['strict_favorable_cost_interval_interior'][1],.3)
if __name__=='__main__':unittest.main()
