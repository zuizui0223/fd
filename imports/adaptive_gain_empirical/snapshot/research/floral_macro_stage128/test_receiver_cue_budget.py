import itertools, unittest
import numpy as np
import pandas as pd
from receiver_cue_budget import evaluate,weights

class PolicyTests(unittest.TestCase):
    def test_exact_routing_fixture(self):
        rows=[]
        for g in range(30):
            for r,t,u in itertools.product(range(2),repeat=3):
                rows.append(dict(source='fixture',plant=f'{g}_{r}_{t}_{u}',genus=str(g),family=str(g),tube=r,shape=t if r==0 else u,symmetry=u if r==0 else t,y=float(t)))
        df=pd.DataFrame(rows)
        a=evaluate(df[df.genus.astype(int)<24].reset_index(drop=True),df[df.genus.astype(int)>=24].reset_index(drop=True),'genus')
        self.assertEqual(a['router'],'tube')
        self.assertEqual(a['distinct_test_routes'],2)
        self.assertGreater(a['gain'],0.1)
    def test_missing_class_training_only(self):
        d=pd.DataFrame({'source':['mixed','mixed','pure'],'y':[0.,1.,1.]})
        p,n=weights(d,training=True)
        self.assertEqual(p[-1]+n[-1],0)
        self.assertAlmostEqual(p.sum(),n.sum())
        with self.assertRaises(ValueError):weights(d)
    def test_constant_policy_equivalence(self):
        d=pd.DataFrame([dict(source='x',plant=f'{g}_{t}',genus=str(g),family=str(g),tube=0,shape=t,symmetry=0,y=float(t)) for g in range(20) for t in range(2)])
        a=evaluate(d.iloc[:32].reset_index(drop=True),d.iloc[32:].reset_index(drop=True),'genus')
        self.assertAlmostEqual(a['gain'],0)

if __name__=='__main__':unittest.main()
