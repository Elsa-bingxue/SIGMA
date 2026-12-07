"""Regression checks for binary anchors and joint SM/ST matrix selection."""

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import torch
from scipy.sparse import csr_matrix, issparse

from sigma_spatial import run_sigma
from sigma_spatial.preprocessing import get_msi_matrix, resolve_sm_matrix
from sigma_spatial.validation import validate_sigma_input
from sigma_spatial.weak_anchor import _validate_weak_anchor_input


def joint_input(sparse=False):
    rng = np.random.default_rng(51)
    sm = rng.gamma(2, 1, (25, 6))
    st = rng.normal(100, 20, (25, 3))
    matrix = np.column_stack([sm, st])
    a = ad.AnnData(csr_matrix(matrix) if sparse else matrix)
    a.var['feature_type'] = ['SM'] * 6 + ['ST'] * 3
    xx, yy = np.meshgrid(np.arange(5), np.arange(5))
    a.obsm['spatial'] = np.column_stack([xx.ravel(), yy.ravel()]).astype(float)
    a.obsm['X_harmony'] = rng.normal(size=(25, 2))
    a.obs['sigma_anchor'] = np.where(xx.ravel() == 0, 0., np.where(xx.ravel() == 4, 1., np.nan))
    return a, sm


def validate(a, weak):
    if weak:
        _validate_weak_anchor_input(a, 'sigma_anchor', 'spatial')
    else:
        validate_sigma_input(a, anchor_key='sigma_anchor', representation_key='X_harmony')


@pytest.mark.parametrize('weak', [False, True])
@pytest.mark.parametrize('bad', [2, -1, .5, np.inf, -np.inf, '1'])
def test_both_entry_points_reject_nonbinary_values(weak, bad):
    a, _ = joint_input()
    values = a.obs['sigma_anchor'].astype(object)
    values.iloc[1] = bad
    a.obs['sigma_anchor'] = values
    with pytest.raises(ValueError, match='no other non-missing'):
        validate(a, weak)


@pytest.mark.parametrize('weak', [False, True])
def test_nullable_boolean_anchors_are_valid_and_unchanged(weak):
    a, _ = joint_input()
    a.obs['sigma_anchor'] = a.obs['sigma_anchor'].astype('boolean')
    before = a.obs.copy(deep=True)
    validate(a, weak)
    pd.testing.assert_frame_equal(a.obs, before)


@pytest.mark.parametrize('sparse', [False, True])
@pytest.mark.parametrize('source', ['X', 'raw', 'layer:counts'])
def test_core_and_downstream_select_identical_sm_columns(sparse, source):
    a, sm = joint_input(sparse)
    if source != 'X':
        key = source.split(':')[-1]
        a.layers[key] = a.X * 3
        sm = sm * 3
    before = a.copy()
    core = get_msi_matrix(a, layer='counts' if source == 'layer:counts' else None)
    downstream, names = resolve_sm_matrix(a, source)
    values = core.toarray() if issparse(core) else core
    np.testing.assert_array_equal(values, sm)
    np.testing.assert_array_equal(values, downstream.toarray() if issparse(downstream) else downstream)
    assert len(names) == 6 and issparse(core) == sparse
    assert a.shape == before.shape == (25, 9)
    np.testing.assert_array_equal(a.X.toarray() if sparse else a.X, before.X.toarray() if sparse else before.X)


def test_explicit_msi_matrix_is_not_resubset_by_joint_variable_axis():
    a, sm = joint_input()
    a.uns['msi'] = sm + 7
    a.uns['mz_features'] = [f'ion{i}' for i in range(6)]
    a.layers['raw'] = a.X * 2
    np.testing.assert_array_equal(get_msi_matrix(a), sm + 7)
    np.testing.assert_array_equal(get_msi_matrix(a, layer='raw'), sm * 2)
    a.uns['msi'] = sm[:-1]
    with pytest.raises(ValueError, match='shape'):
        get_msi_matrix(a)


def test_no_sm_or_conflicting_annotations_fail_explicitly():
    a, _ = joint_input()
    a.var['type'] = ['ST'] * 6 + ['SM'] * 3
    with pytest.raises(ValueError, match='Conflicting'):
        get_msi_matrix(a)
    del a.var['type']
    a.var['feature_type'] = 'ST'
    for read in (get_msi_matrix, lambda x: resolve_sm_matrix(x, 'X')):
        with pytest.raises(ValueError, match='No SM features'):
            read(a)


def test_unannotated_msi_preserves_matrix_and_type_annotation_is_supported():
    a, sm = joint_input()
    a.var['type'] = a.var.pop('feature_type')
    np.testing.assert_array_equal(get_msi_matrix(a), sm)
    pure = a[:, :6].copy()
    del pure.var['type']
    np.testing.assert_array_equal(get_msi_matrix(pure), sm)


def test_joint_input_matches_sm_only_fit_with_same_rna_target():
    torch.set_num_threads(1)
    a, _ = joint_input()
    a.obs['sigma_anchor'] = a.obs['sigma_anchor'].astype('boolean')
    pure = a[:, :6].copy()
    options = dict(n_components=4, n_neighbors=4, epochs=2, random_state=7, device='cpu')
    joint = run_sigma(a, **options)
    reference = run_sigma(pure, **options)
    np.testing.assert_array_equal(joint.obsm['X_sigma_msi'], reference.obsm['X_sigma_msi'])
    np.testing.assert_allclose(joint.obs['sigma_region_probability'], reference.obs['sigma_region_probability'], rtol=0, atol=0)
    assert a.shape == (25, 9) and '_sigma_public_anchor' not in a.obs
