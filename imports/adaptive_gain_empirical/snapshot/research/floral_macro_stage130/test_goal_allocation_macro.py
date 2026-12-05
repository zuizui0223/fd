import unittest
from goal_allocation_macro import allocation, block_summary
class TestAllocation(unittest.TestCase):
    def test_equal_budget_and_window(self):
        a=allocation(.3,-.1,.1)
        self.assertAlmostEqual(a['same_mean_budget_gain'],.1)
        self.assertAlmostEqual(a['gain_vs_best_common'],.1)
        self.assertTrue(a['strict_window'])
        self.assertEqual(a['nonnegative_cost_lower'],0.)
    def test_outside_window(self):
        self.assertLess(allocation(.3,-.1,.4)['gain_vs_best_common'],0)
        self.assertLess(allocation(.1,.3,.2)['same_mean_budget_gain'],0)
        self.assertFalse(allocation(.1,.3,.2)['strict_window'])
    def test_equal_block_weights(self):
        s=block_summary([{'block':'a','v':1},{'block':'a','v':3},{'block':'b','v':-1}],'v')
        self.assertAlmostEqual(s['equal_block_mean'],.5)
        self.assertEqual(s['leave_one_block_out_minmax'],[-1,2])
if __name__=='__main__':unittest.main()
