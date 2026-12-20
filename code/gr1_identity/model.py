"""Train-only protein identity vocabulary; zero-initialized residual into GR1 layer1."""
from pathlib import Path
import hashlib
import sys
import numpy as np
import pandas as pd
import torch

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'code/gr1_gcn'))
import train
from audit_results import require

DIM=16
IDENTITY_SEED=20261108


def fit_vocabulary(global_ids,node_ptr,train_indices,n_proteins):
    used=np.unique(np.concatenate([global_ids[node_ptr[i]:node_ptr[i+1]] for i in train_indices]))
    mapping=np.zeros(n_proteins,dtype=np.int64)
    mapping[used]=np.arange(1,len(used)+1,dtype=np.int64)
    return mapping,used


class IdentityDataset:
    def __init__(self):
        self.base=train.GraphDataset()
        self.ids,self.y,self.drugs=self.base.ids,self.base.y,self.base.drugs
        self.node_ptr=self.base.node_ptr
        data=ROOT/'data/gr1_gcn'
        with np.load(data/'accessory_original.npz',allow_pickle=False) as a:
            matrix,genes,ids=a['X'],a['genes'].astype(str),a['genomes'].astype(str)
        require(np.array_equal(ids,self.ids),'Source graph/accessory ID order differs')
        require(len(set(genes))==len(genes),'Repeated source gene')
        mapping=pd.read_csv(data/'gene_protein_mapping.csv')
        mapping=mapping[mapping.status=='accepted']
        self.proteins=np.asarray(sorted(mapping.string_id.unique()),dtype=str)
        positions={g:i for i,g in enumerate(genes)}
        presence=np.column_stack([matrix[:,[positions[g] for g in mapping.loc[mapping.string_id==p,'feature']]].max(axis=1)
                                  for p in self.proteins]).astype(bool)
        audit=pd.read_csv(ROOT/'results/gr1_gcn/graph_audit.csv').set_index('genome_id').reindex(ids)
        hashes=[hashlib.sha256(row.tobytes()).hexdigest() for row in presence]
        require(np.array_equal(hashes,audit.graph_sha256.to_numpy()),'Membership signatures differ')
        require(np.array_equal(presence.sum(axis=1),np.diff(self.node_ptr)),'Node counts differ')
        self.global_ids=np.concatenate([np.flatnonzero(row) for row in presence]).astype(np.int64)
        info=pd.read_csv(data/'string_protein_info.txt.gz',sep='\t',index_col=0)
        lengths=info.reindex(self.proteins).protein_size.to_numpy(dtype=np.float32)
        require(np.array_equal(lengths[self.global_ids],self.base.x[:,2]),'Per-node protein length/order differs')

    def prepare(self,indices):
        self.base.prepare(indices)
        self.scaler=self.base.scaler
        self.mapping,self.train_proteins=fit_vocabulary(self.global_ids,self.node_ptr,indices,len(self.proteins))
        self.embedding_ids=torch.from_numpy(self.mapping[self.global_ids])
        self.vocab_size=len(self.train_proteins)+1
        self.vocabulary=pd.DataFrame(dict(global_index=np.arange(len(self.proteins)),protein_id=self.proteins,
                                          embedding_index=self.mapping,observed_in_train=self.mapping>0))

    def batch(self,indices):
        structural=self.base.batch(indices)
        identity=torch.cat([self.embedding_ids[self.node_ptr[i]:self.node_ptr[i+1]] for i in indices])
        return (*structural,identity)

    def unknown_statistics(self,indices):
        counts=[int((self.embedding_ids[self.node_ptr[i]:self.node_ptr[i+1]]==0).sum()) for i in indices]
        return dict(n_graphs=len(indices),n_unknown_nodes=sum(counts),n_graphs_with_unknown=sum(c>0 for c in counts))


class IdentityGCN(train.GR1GCN):
    def __init__(self,vocab_size):
        super().__init__()
        # Preserve the exact backbone initialization and subsequent dropout stream.
        with torch.random.fork_rng(devices=[]):
            torch.manual_seed(IDENTITY_SEED)
            self.identity=torch.nn.Embedding(vocab_size,DIM,padding_idx=0)
            torch.nn.init.normal_(self.identity.weight,mean=0.,std=.05)
            with torch.no_grad():self.identity.weight[0].zero_()
            self.id_w=torch.nn.Parameter(torch.zeros(DIM,128))

    def forward(self,normalized_ax,adjacency,sizes,identity_ids):
        identity_ax=torch.sparse.mm(adjacency,self.identity(identity_ids))
        h=torch.relu(normalized_ax@self.w1+identity_ax@self.id_w+self.b1)
        h=torch.relu(torch.sparse.mm(adjacency,h)@self.w2+self.b2)
        pooled=torch.stack([part.mean(dim=0) for part in torch.split(h,sizes)])
        return self.head(pooled).squeeze(-1)
