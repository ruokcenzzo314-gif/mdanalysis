# -*- Mode: python; tab-width: 4; indent-tabs-mode:nil; coding:utf-8 -*-
#
# Regression test for issue #5622.

import MDAnalysis as mda
import MDAnalysis.analysis.align as align
import pytest
from MDAnalysis import SelectionWarning
from numpy.testing import assert_array_equal


def test_duplicate_resids_in_different_segments():
    """Only discard the residue with a mismatching atom count."""
    atom_resindex_ref = [0] * 3 + [1] * 3 + [2] * 3 + [3] * 3 + [4] * 3 + [5] * 3
    atom_resindex_mobile = (
        [0] * 3 + [1] * 2 + [2] * 3 + [3] * 3 + [4] * 3 + [5] * 3
    )
    residue_segindex = [0, 0, 0, 1, 1, 1]

    reference = mda.Universe.empty(
        n_atoms=18,
        n_residues=6,
        n_segments=2,
        atom_resindex=atom_resindex_ref,
        residue_segindex=residue_segindex,
    )
    mobile = mda.Universe.empty(
        n_atoms=17,
        n_residues=6,
        n_segments=2,
        atom_resindex=atom_resindex_mobile,
        residue_segindex=residue_segindex,
    )

    for universe in (reference, mobile):
        universe.add_TopologyAttr("resids", [1, 2, 3, 1, 2, 3])
        universe.add_TopologyAttr("segids", ["A", "B"])
        universe.add_TopologyAttr("resnames", ["ALA"] * 6)
        universe.add_TopologyAttr("masses", [12.0] * universe.atoms.n_atoms)

    reference.add_TopologyAttr(
        "names", ["C1", "C2", "C3"] * 6
    )
    mobile.add_TopologyAttr(
        "names",
        ["C1", "C2", "C3", "C1", "C2"] + ["C1", "C2", "C3"] * 4,
    )

    with pytest.warns(SelectionWarning):
        ref_atoms, mobile_atoms = align.get_matching_atoms(
            reference.atoms, mobile.atoms, strict=False
        )

    assert ref_atoms.n_atoms == mobile_atoms.n_atoms == 15
    expected_resindices = (
        [0] * 3 + [2] * 3 + [3] * 3 + [4] * 3 + [5] * 3
    )
    assert_array_equal(ref_atoms.resindices, expected_resindices)
    assert_array_equal(mobile_atoms.resindices, expected_resindices)
