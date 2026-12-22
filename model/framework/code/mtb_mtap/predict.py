"""Inference for Mtb-MTAP (the authors' repository only has training code).

``model.py`` and ``featurization.py`` are unmodified copies of the authors' files.
The trained models (networks, random forests and XGBoost) are the authors' released files.
Two small files were recomputed with the authors' code:

- ``ensemble_weights.json``: how much each fold trusts the network over the tree model. The
  release does not include these values (``find_best_weight`` in ``train.py``). Their means
  match Table 7 of the paper.
- ``descriptor_scaler.json``: the released scaler differs slightly from the one that
  ``build_dataset.py`` computes for training, so the training one is used.
"""

import json
import os

import joblib
import numpy as np
import torch
from rdkit import Chem, RDLogger
from torch_geometric.data import Data
from torch_geometric.loader import DataLoader

from .desalt import desalt
from .featurization import ATOM_FDIM, featurize_molecule
from .model import GAT_MultiTask_V3

RDLogger.DisableLog("rdApp.*")

# Order of the classification heads, as in the authors' train.py. Do not reorder.
TARGETS = ["DXR", "DNA gyrase", "InhA", "MptpA", "MptpB", "PknB", "TMPK", "DprE1"]
N_FOLDS = 5
N_DESC = 20
N_FEATURES = 2048 + 167 + N_DESC
BATCH_SIZE = 128


class MoleculeData(Data):
    """Graph whose molecule-level features are stacked, not concatenated, in a batch."""

    def __cat_dim__(self, key, value, *args, **kwargs):
        if key == "mol_feature":
            return None
        return super().__cat_dim__(key, value, *args, **kwargs)


class MtbMtap:
    """Five-fold ensemble of graph attention networks and tree models.

    Parameters
    ----------
    checkpoints : str
        Folder with the released models, the scaler and the ensemble weights.
    """

    def __init__(self, checkpoints):
        with open(os.path.join(checkpoints, "descriptor_scaler.json")) as f:
            scaler = json.load(f)
        self.mean = torch.tensor(scaler["mean"], dtype=torch.float)
        self.std = torch.tensor(scaler["std"], dtype=torch.float)
        with open(os.path.join(checkpoints, "ensemble_weights.json")) as f:
            self.weights = json.load(f)
        self.folds = [self._load_fold(checkpoints, k) for k in range(1, N_FOLDS + 1)]

    @staticmethod
    def _load_fold(checkpoints, k):
        net = GAT_MultiTask_V3(
            atom_dim=ATOM_FDIM, fp_dim=N_FEATURES, num_targets=len(TARGETS), num_experts=3
        )
        path = os.path.join(checkpoints, f"best_model_fold_{k}.pt")
        net.load_state_dict(torch.load(path, map_location="cpu", weights_only=True))
        net.eval()
        forest = joblib.load(os.path.join(checkpoints, f"rf_fold_{k}.pkl"))
        boosters = [
            joblib.load(os.path.join(checkpoints, f"xgb_{t.replace(' ', '_')}_fold_{k}.pkl"))
            for t in TARGETS
        ]
        return net, forest, boosters

    def _featurize(self, smiles):
        mol = Chem.MolFromSmiles(smiles) if smiles else None
        if mol is None or mol.GetNumAtoms() == 0:
            return None
        # The training set was built from canonical SMILES without salts or solvents
        result = featurize_molecule(Chem.MolToSmiles(desalt(mol)))
        if result is None:
            return None
        graph, feature = result
        scaled = (feature[-N_DESC:] - self.mean) / self.std
        return MoleculeData(
            x=graph.x,
            edge_index=graph.edge_index,
            mol_feature=torch.cat([feature[:-N_DESC], scaled]),
        )

    def predict(self, smiles_list):
        """Predict pMIC and target activity.

        Parameters
        ----------
        smiles_list : list of str
            Input molecules.

        Returns
        -------
        list of list
            One row per input: pMIC, then one probability per entry of ``TARGETS``.
            Molecules that cannot be parsed get a row of ``None``.
        """
        rows = [[None] * (1 + len(TARGETS)) for _ in smiles_list]
        data = [self._featurize(smi) for smi in smiles_list]
        valid = [i for i, d in enumerate(data) if d is not None]
        if not valid:
            return rows
        data = [data[i] for i in valid]
        features = np.stack([d.mol_feature.numpy() for d in data])

        total = np.zeros((len(valid), 1 + len(TARGETS)))
        for (net, forest, boosters), weights in zip(self.folds, self.weights):
            pmic, proba = [], []
            with torch.no_grad():
                for batch in DataLoader(data, batch_size=BATCH_SIZE, shuffle=False):
                    out = net(batch)
                    pmic.append(out[0].reshape(-1).numpy())
                    proba.append(torch.sigmoid(out[1]).numpy())
            deep = np.column_stack([np.concatenate(pmic), np.concatenate(proba)])
            trees = np.column_stack(
                [forest.predict(features)] + [b.predict_proba(features)[:, 1] for b in boosters]
            )
            w = np.array([weights["pmic"]] + [weights["targets"][t] for t in TARGETS])
            total += w * deep + (1 - w) * trees
        total /= len(self.folds)

        for i, row in zip(valid, total.tolist()):
            rows[i] = row
        return rows
