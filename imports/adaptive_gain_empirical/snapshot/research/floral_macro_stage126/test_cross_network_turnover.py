import unittest
from cross_network_turnover import exclusive_pools,geo_dist
class TestCrossNetwork(unittest.TestCase):
    def test_exclude_shared_species_and_genera(self):
        a={"a one","b one","c one"};b={"a one","b two","d one"}
        self.assertEqual(exclusive_pools(a,b,False),({"b one","c one"},{"b two","d one"}))
        self.assertEqual(exclusive_pools(a,b,True),({"c one"},{"d one"}))
    def test_distance(self):
        self.assertAlmostEqual(geo_dist({"lat":0,"lon":0},{"lat":0,"lon":1}),111.1949266,places=5)
if __name__=="__main__":unittest.main()
