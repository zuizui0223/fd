import unittest
import numpy as np
from guild_lineage_null import matrices,score,nulls
class TestNull(unittest.TestCase):
    def test_exact_contrast_and_shared_species_weights(self):
        p=[(("s1","s2"),{"a one","a two"},{"a two","b one"},{"c one"},{"d one"})]
        st={"a one":1,"a two":1,"b one":0,"c one":1,"d one":0}
        sp,z,A,B,w,n=matrices(p,st)
        self.assertAlmostEqual(score(z,A,B,w),.5)
        self.assertAlmostEqual(A[0,sp.index("a two")],0)
        self.assertAlmostEqual(w.sum(),1.)
    def test_fixed_within_genus_labels(self):
        p=[(("s1","s2"),{"a one"},{"b one"},{"c one"},{"d one"})]
        st={"a one":1,"b one":0,"c one":1,"d one":0}
        r=nulls(p,st,[{"pool":set(st)}],reps=19)
        self.assertEqual(r["nulls"]["genus"]["movable_species"],0)
        self.assertEqual(r["nulls"]["genus"]["upper_tail"],1.)
if __name__=="__main__":unittest.main()
