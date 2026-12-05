import anndata as ad
import numpy as np
from sigma_spatial.interface_selection import rank_interface_metabolites


def test_continuity_uses_the_nearest_other_position():
    x = np.array([0., .1, 10., 10.12, 20., 20.14, 30., 30.16, 40., 40.18, 50., 50.2])
    signal = np.array([1., 1.1, 5., 5.1, 2., 2.1, 8., 8.1, 3., 3.1, 6., 6.1])
    obj = ad.AnnData(signal[:, None])
    obj.var_names = ['100.1']
    obj.var['feature_type'] = 'SM'
    obj.obsm['spatial'] = np.column_stack([x, np.zeros_like(x)])
    obj.obs['sigma_d_signed'] = x - 25
    obj.obs['sigma_inside'] = x < 25
    actual = rank_interface_metabolites(obj, n_neighbors=1).iloc[0].spatial_continuity
    log_signal = np.log1p(signal)
    pair_mates = np.arange(len(x)).reshape(-1, 2)[:, ::-1].ravel()
    expected = np.corrcoef(log_signal, log_signal[pair_mates])[0, 1]
    np.testing.assert_allclose(actual, expected, atol=1e-12)


def test_default_neighbours_allow_a_small_section():
    obj = ad.AnnData(np.arange(1., 7.)[:, None])
    obj.var['feature_type'] = 'SM'
    obj.obsm['spatial'] = np.column_stack([np.arange(6.), np.zeros(6)])
    obj.obs['sigma_d_signed'] = np.arange(6.) - 2.5
    obj.obs['sigma_inside'] = np.arange(6.) < 3
    table = rank_interface_metabolites(obj)
    assert len(table) == 1
    assert np.isfinite(table.iloc[0].spatial_continuity)
