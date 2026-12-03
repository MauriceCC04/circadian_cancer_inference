import unittest
import numpy as np
import pandas as pd
from census_cyclops.robustness import assign_donor_folds, shuffle_within_donor_depth


class RobustnessTests(unittest.TestCase):
    def test_stratified_donor_holdouts_and_shared_donor(self):
        rows=[]
        for condition,cell_type in [('normal','basal cell'),('malignant','malignant cell')]:
            for donor in ['shared','a','b','c']:
                key=donor if donor=='shared' else condition+donor
                for i in range(3):
                    rows.append({'donor_key':key,'cell_type':cell_type,'normal_pool':condition=='normal'})
        obs=pd.DataFrame(rows)
        mapping,table=assign_donor_folds(obs,2,7)
        self.assertEqual(len(table),obs.donor_key.nunique())
        for fold in [0,1]:
            block=table[table.fold.eq(fold)]
            self.assertTrue(block.has_normal.any())
            self.assertTrue(block.has_malignant.any())
        reverse,_=assign_donor_folds(obs.iloc[::-1],2,7)
        self.assertEqual(mapping,reverse)

    def test_shuffle_preserves_within_stratum_marginals(self):
        rng=np.random.default_rng(7)
        x=rng.integers(0,6,(40,4)).astype(float)
        obs=pd.DataFrame({'donor_key':np.repeat(['a','b'],20),'cell_type':'basal cell','raw_sum':np.tile(np.arange(20)+100,2)})
        shuffled,groups=shuffle_within_donor_depth(x,obs,9)
        for _,block in obs.groupby('donor_key'):
            q=pd.qcut(block.raw_sum.rank(method='first'),4,labels=False)
            for depth in range(4):
                take=block.index[q.to_numpy()==depth]
                np.testing.assert_array_equal(np.sort(x[take],axis=0),np.sort(shuffled[take],axis=0))
        self.assertFalse(np.array_equal(x,shuffled))
        self.assertEqual(40,groups.cells.sum())


if __name__=='__main__':
    unittest.main()
