import unittest
import pandas as pd,numpy as np
from reward_study_site_transfer import citation_key,aggregate,contrast_skill,paired_study
class Tests(unittest.TestCase):
    def test_citation(self):
        self.assertEqual(citation_key("Baude et al., 2016"),("baude","2016"))
        self.assertIsNone(citation_key("unknown"))
    def test_species_collapse(self):
        d=pd.DataFrame({"source":["a"]*3,"species":["s","s","t"],"nectar":[1.,100.,10.],"tube":[1.,1.,2.],"genus":["g","g","h"],"family":["f"]*3})
        x=aggregate(d,["nectar"],["source","species"])
        self.assertEqual(len(x),2)
        self.assertAlmostEqual(x.loc[x.species=="s","nectar"].iloc[0],1.)
    def test_rank_intercept_difference(self):
        y=np.array([1.,2.,3.]);self.assertAlmostEqual(contrast_skill(y,y+20),1.)
    def test_paired_support(self):
        d=pd.DataFrame({"source":["s"]*12,"species":[f"s{i}" for i in range(12)],"genus":[f"g{i}" for i in range(12)],"family":["f"]*12,"tube":np.arange(12),"nectar":10.**(np.arange(12)/2),"pollen":10.**(-np.arange(12)/2)})
        z=paired_study(d)
        self.assertEqual(z["n_groups"],1)
        self.assertAlmostEqual(z["median_paired_delta"],2.)
if __name__=="__main__":unittest.main()
