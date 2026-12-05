import unittest
import numpy as np,pandas as pd
from pollen_components import matched,slope_components
class TestComponents(unittest.TestCase):
    def test_exact_log_identity(self):
        x=np.arange(10.);d=pd.DataFrame({"tube":x,"pollen":2*x,"pollen_mass":x})
        r=slope_components(d,"pollen","pollen_mass")
        self.assertAlmostEqual(r["pollen"],2.)
        self.assertAlmostEqual(r["difference"],-1.)
    def test_separate_rows_not_same_row(self):
        d=pd.DataFrame({"source":["s","s"],"species":["a a","a a"],"site_key":[("s",1),("s",1)],"site_ok":[True,True],"single_source":[True,True],"tube":[2.,2.],"genus":["a","a"],"family":["f","f"],"pollen":[100.,np.nan],"pollen_mass":[np.nan,10.]})
        self.assertEqual(len(matched(d,"pollen","pollen_mass","same_row")),0)
        self.assertEqual(len(matched(d,"pollen","pollen_mass","exact_site_separate_rows")),1)
    def test_different_years_no_match(self):
        d=pd.DataFrame({"source":["s","s"],"species":["a a","a a"],"site_key":[("s",1),("s",2)],"site_ok":[True,True],"single_source":[True,True],"tube":[2.,2.],"genus":["a","a"],"family":["f","f"],"pollen":[100.,np.nan],"pollen_mass":[np.nan,10.]})
        self.assertEqual(len(matched(d,"pollen","pollen_mass","exact_site_separate_rows")),0)
if __name__=="__main__":unittest.main()
