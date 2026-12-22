"""Salt and solvent removal with RDKit.

The authors removed salts and solvents from their training data (section 2.1 of the
paper), but their repository has no code for it. Molecules with a single part are never
changed here.
"""

from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize

# Counter-ions that can be larger than a small drug, so "keep the largest part" alone
# would keep them instead of the drug. Neutral forms, without stereochemistry.
COUNTER_IONS = {
    Chem.CanonSmiles(smi)
    for smi in [
        "OC(=O)C=CC(=O)O",  # fumaric, maleic
        "OC(=O)CCC(=O)O",  # succinic
        "OC(=O)C(O)CC(=O)O",  # malic
        "OC(=O)C(O)C(O)C(=O)O",  # tartaric
        "OC(=O)CC(O)(CC(=O)O)C(=O)O",  # citric
        "OC(=O)C(O)C(O)C(O)C(O)CO",  # gluconic
        "Cc1ccc(S(=O)(=O)O)cc1",  # tosylic
        "O=S(=O)(O)c1ccccc1",  # besylic
        "O=S(=O)(O)c1cccc2ccccc12",  # napsylic
        "O=S(=O)(O)c1ccc2ccccc2c1",  # napsylic
        "CC1(C)C2CCC1(CS(=O)(=O)O)C(=O)C2",  # camsylic
        "OC(=O)c1cc2ccccc2c(Cc2c(O)c(C(=O)O)cc3ccccc23)c1O",  # pamoic
    ]
}


def desalt(mol):
    """Return the main part of a molecule, neutralised if other parts were removed.

    Parameters
    ----------
    mol : rdkit.Chem.Mol
        Input molecule.

    Returns
    -------
    rdkit.Chem.Mol
        The input itself when it has a single part.
    """
    parts = Chem.GetMolFrags(mol, asMols=True)
    if len(parts) == 1:
        return mol
    uncharger = rdMolStandardize.Uncharger()
    parts = [uncharger.uncharge(part) for part in parts]
    kept = [p for p in parts if Chem.MolToSmiles(p, isomericSmiles=False) not in COUNTER_IONS]
    # If no organic part is left, a counter-ion is itself the compound of interest
    if not any(atom.GetAtomicNum() == 6 for part in kept for atom in part.GetAtoms()):
        kept = parts
    combined = kept[0]
    for part in kept[1:]:
        combined = Chem.CombineMols(combined, part)
    return rdMolStandardize.LargestFragmentChooser(preferOrganic=True).choose(combined)
