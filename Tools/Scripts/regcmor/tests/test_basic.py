"""Unit tests that need no RegCM file: python -m pytest tests"""

import numpy as np
import pytest

from regcmor import digits, grid, recipes, shave, writer


def test_chunk_years():
    assert writer.chunk_years(1980, 'mon') == (1971, 1980)
    assert writer.chunk_years(1981, 'mon') == (1981, 1990)
    assert writer.chunk_years(1980, 'day') == (1976, 1980)
    assert writer.chunk_years(1981, 'day') == (1981, 1985)
    assert writer.chunk_years(1980, '1hr') == (1980, 1980)


def test_interpolate_pressure():
    p = np.array([200.0, 500.0, 900.0, 1000.0])[None, :, None, None] * 100
    logp = np.log(p)
    f = np.array([1.0, 2.0, 3.0, 4.0])[None, :, None, None]
    out = recipes.interpolate_pressure(f, logp, 85000.0)
    w = np.log(850 / 500) / np.log(900 / 500)
    assert np.isclose(out[0, 0, 0], 2.0 + w)
    # below the lowest level: lowest value; above the top: missing
    assert recipes.interpolate_pressure(f, logp, 105000.0)[0, 0, 0] == 4.0
    assert np.isnan(recipes.interpolate_pressure(f, logp, 1000.0)[0, 0, 0])
    t = np.full_like(f, 288.0)
    tb = recipes.interpolate_pressure(t, logp, 105000.0, 'temperature')
    assert tb[0, 0, 0] > 288.0


def test_parse_cell_methods():
    parse = recipes.parse_cell_methods
    assert parse('area: mean time: point', True).kind == 'point'
    s = parse('area: mean time: maximum within days time: mean over days',
              True)
    assert (s.within, s.over, s.sub) == ('maximum', 'mean', 'days')
    s = parse('area: mean where land time: mean', True)
    assert (s.over, s.where) == ('mean', 'land')
    assert parse('time: sum', True).over == 'sum'
    assert parse('area: mean', False).kind == 'fx'


def test_rank_prefers_exact_statistics():
    info = {
        'SRF': recipes.StreamInfo('SRF', '', 1 / 24, {'tas': 'point'}),
        'STS': recipes.StreamInfo('STS', '', 1.0, {'tas': 'mean',
                                                   'tasmax': 'maximum'}),
    }
    groups = [recipes.Group(f'tas:{s}', s, ('tas',), ('tas',), None,
                            {'tas': 'K'}) for s in ('SRF', 'STS')]
    mean = recipes.parse_cell_methods('area: time: mean', True)
    point = recipes.parse_cell_methods('area: mean time: point', True)
    assert recipes.select(groups, info, 'tas', 'day', mean).stream == 'STS'
    assert recipes.select(groups, info, 'tas', 'mon', mean).stream == 'STS'
    assert recipes.select(groups, info, 'tas', '1hr', point).stream == 'SRF'
    assert recipes.select(groups, info, 'tas', '1hr', mean) is None


def test_grid_angle_regular():
    lat, lon = np.meshgrid(np.linspace(30, 50, 21), np.linspace(0, 30, 31),
                           indexing='ij')
    assert np.allclose(grid.grid_angle(lat, lon), 0.0)
    u, v = grid.rotate_winds(np.ones(1), np.zeros(1), np.radians(90.0))
    assert np.allclose([u[0], v[0]], [0.0, 1.0])


def test_cell_bounds():
    b = grid.Grid.cell_bounds(np.array([0.0, 1.0, 2.0]))
    assert np.allclose(b, [[-0.5, 0.5], [0.5, 1.5], [1.5, 2.5]])


def test_accumulator():
    acc = recipes._Accumulator('mean')
    acc.add(np.array([[1.0, np.nan]]))
    acc.add(np.array([[3.0, np.nan]]))
    out = acc.result()
    assert out[0] == 2.0 and np.isnan(out[1])
    # trapezoidal weights
    acc = recipes._Accumulator('mean')
    acc.add(np.array([[0.0], [1.0], [2.0]]), np.array([0.5, 1.0, 0.5]))
    assert acc.result()[0] == 1.0


def test_month_bounds():
    key = 1980 * 12 + 1           # February 1980
    lo, hi = recipes.period_bounds(key, 'mon', 'standard')
    assert hi - lo == 29.0


def test_remove_partial_keeps_finished_files(tmp_path):
    stem = 'zg70_MED-12_ERA5_evaluation_r1i1p1f1_ICTP_RegCM5-0_v2-r1'
    finished = [f'{stem}_day_19790801-19791231.nc',
                f'{stem}_6hr_197908010000-197912311800.nc',
                f'{stem}_mon_197908-197912.nc']
    partial = [f'{stem}_day_19820101-19821231aB3xYz12345.nc',
               f'{stem}_day7Qp2Lk4242.nc']
    for fname in finished + partial:
        (tmp_path / fname).touch()
    removed = writer.remove_partial(str(tmp_path), ['zg70'], 'day')
    assert sorted(removed) == sorted(partial)
    assert sorted(p.name for p in tmp_path.iterdir()) == sorted(finished)
    assert writer.remove_partial(str(tmp_path), ['zg70'], '6hr') == []


def test_significant_digits():
    assert digits.significant_digits('tas') == 4
    assert digits.significant_digits('psl') == 6
    assert digits.significant_digits('zg500') == 6
    assert digits.significant_digits('ua100m') == 4
    assert digits.significant_digits('od550aer') == digits.DEFAULT_DIGITS
    assert all(1 <= n <= 7 for n in digits.DIGITS.values())


def _archive_file(path, dtype='f4'):
    import netCDF4
    data = np.random.default_rng(1).normal(280, 10, (5, 4, 3)).astype(dtype)
    data[:, 0, 0] = 1e20
    data[:, 1, 1] = 0.0
    with netCDF4.Dataset(path, 'w', format='NETCDF4_CLASSIC') as ds:
        ds.variable_id = 'tas'
        for name, n in (('time', None), ('y', 4), ('x', 3)):
            ds.createDimension(name, n)
        t = ds.createVariable('time', 'f8', ('time',))
        t[:] = np.arange(5) / 24
        v = ds.createVariable('tas', dtype, ('time', 'y', 'x'), zlib=True,
                              chunksizes=(2, 4, 3), fill_value=1e20)
        v.units = 'K'
        v[:] = data
    return data


def test_shave(tmp_path):
    import netCDF4
    path = str(tmp_path / 'tas.nc')
    data = _archive_file(path)
    assert shave.shave(path, dry_run=True)[0] is None
    assert shave.shave(path)[0] is None
    with netCDF4.Dataset(path) as ds:
        ds.set_auto_mask(False)
        new = ds['tas'][:]
        assert ds['tas'].quantization_nsd == 4
        assert np.array_equal(ds['time'][:], np.arange(5) / 24)
    assert not np.array_equal(new, data)
    assert np.array_equal(new == 1e20, data == 1e20)
    assert np.all(new[:, 1, 1] == 0.0)
    shave.check_values(data, new, np.float32(1e20), 4)
    assert shave.shave(path)[0] == 'already quantized'
    assert [p.name for p in tmp_path.iterdir()] == ['tas.nc']


def test_shave_keeps_the_original_on_failure(tmp_path, monkeypatch):
    path = tmp_path / 'tas.nc'
    _archive_file(str(path))
    before = path.read_bytes()

    def fail(*args):
        raise shave.ShaveError('test')

    monkeypatch.setattr(shave, 'check_values', fail)
    with pytest.raises(shave.ShaveError):
        shave.shave(str(path))
    assert path.read_bytes() == before
    assert [p.name for p in tmp_path.iterdir()] == ['tas.nc']


def test_check_values():
    old = np.array([280.0, 1e20], dtype=np.float32)
    shave.check_values(old, np.array([280.1, 1e20], 'f4'), old[1], 4)
    for new in ([281.0, 1e20], [280.0, 280.0], [1e20, 1e20]):
        with pytest.raises(shave.ShaveError):
            shave.check_values(old, np.array(new, 'f4'), old[1], 4)
