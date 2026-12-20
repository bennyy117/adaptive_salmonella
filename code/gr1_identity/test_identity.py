import unittest
import importlib.util
from pathlib import Path
import numpy as np
import torch
from model import IdentityGCN,fit_vocabulary,train


class IdentityTests(unittest.TestCase):
    def test_runner_refuses_test_evaluation_before_reading_data(self):
        spec=importlib.util.spec_from_file_location('identity_runner_contract',Path(__file__).with_name('run.py'))
        module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
        with self.assertRaisesRegex(ValueError,'train/validation'):
            module.evaluate(None,None,None,None,'test')

    def test_vocabulary_is_fit_only_from_training_nodes_and_unknown_maps_zero(self):
        global_ids=np.array([0,2,1,3,2])
        ptr=np.array([0,2,4,5])
        mapping,used=fit_vocabulary(global_ids,ptr,[0],4)
        np.testing.assert_array_equal(used,[0,2])
        np.testing.assert_array_equal(mapping,[1,0,2,0])
        self.assertEqual(int(mapping[global_ids[2:4]].sum()),0)

    def test_zero_identity_branch_matches_native_and_preserves_dropout_rng(self):
        torch.manual_seed(42);native=train.GR1GCN();expected_rng=torch.get_rng_state().clone()
        torch.manual_seed(42);new=IdentityGCN(5)
        torch.testing.assert_close(torch.get_rng_state(),expected_rng,rtol=0,atol=0)
        for name,value in native.state_dict().items():torch.testing.assert_close(new.state_dict()[name],value,rtol=0,atol=0)
        x=torch.tensor([[.2,.3,.1],[.5,.1,.2]])
        adjacency=torch.eye(2).to_sparse_csr();sizes=[1,1];ids=torch.tensor([0,2])
        native.eval();new.eval()
        torch.testing.assert_close(native(x,adjacency,sizes),new(x,adjacency,sizes,ids),rtol=0,atol=0)
        native.train();new.train();before=torch.get_rng_state().clone()
        a=native(x,adjacency,sizes);torch.set_rng_state(before)
        b=new(x,adjacency,sizes,ids)
        torch.testing.assert_close(a,b,rtol=0,atol=0)

    def test_unknown_embedding_remains_zero_after_updates(self):
        model=IdentityGCN(4)
        optimizer=torch.optim.Adam(model.parameters(),lr=.001)
        for _ in range(2):
            optimizer.zero_grad()
            loss=model(torch.ones(2,3),torch.eye(2).to_sparse_csr(),[1,1],torch.tensor([0,2])).sum()
            loss.backward();optimizer.step()
        torch.testing.assert_close(model.identity.weight[0],torch.zeros(16),rtol=0,atol=0)


if __name__=='__main__':unittest.main()
