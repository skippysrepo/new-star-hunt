import importlib.util
from pathlib import Path
from types import SimpleNamespace

import numpy as np

SCRIPT = Path(__file__).resolve().parents[1] / "scripts/ztf_diffimg_check.py"


def _mod():
    spec = importlib.util.spec_from_file_location("ztf_diffimg_check", SCRIPT)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def test_masked_detects_constant_fill_but_not_noise():
    m = _mod()
    rng = np.random.default_rng(1)
    img = rng.normal(0, 10, (40, 40))
    assert not m.masked(img, 20.0, 20.0)
    img[15:26, 15:26] = -4506.0 + rng.normal(0, 0.01, (11, 11))  # IPAC fill with float jitter
    assert m.masked(img, 20.0, 20.0)
    img2 = rng.normal(0, 10, (40, 40))
    img2[20, 20] = np.nan
    assert m.masked(img2, 20.0, 20.0)


def test_cutout_url_parses_hex_ccd_and_quadrant():
    m = _mod()
    r = SimpleNamespace(filefracday=20221025312345, field=769, filtercode="zr", ccdid="0x0a", qid="0x3")
    u = m.cutout_url(r, 323.5, 46.2)
    assert "/2022/1025/312345/ztf_20221025312345_000769_zr_c10_o_q3_scimrefdiffimg.fits.fz" in u
    assert "center=323.5,46.2&size=40arcsec" in u


def _epoch(inwin, grid, snr=-5.0, band="zr", noise=1.0, seeing=2.0):
    return dict(inwin=inwin, grid=list(grid), snr=snr, band=band, noise=noise, seeing=seeing)


def test_dip_offset_finds_injected_dip_and_cancels_static_residual():
    m = _mod()
    rng = np.random.default_rng(2)
    target = np.array([1.5, -1.0])  # arcsec east, north
    static = np.where(np.hypot(*(m.GRID - [-3.0, 3.0]).T) < 0.8, -50.0, 0.0)  # residual present in every frame
    dip = -20.0 * np.exp(-np.sum((m.GRID - target) ** 2, axis=1) / 2.0)
    outs = [_epoch(False, static + rng.normal(0, 0.5, len(m.GRID)), snr=0.0) for _ in range(5)]
    ins = [_epoch(True, static + dip + rng.normal(0, 0.5, len(m.GRID))) for _ in range(3)]
    assert abs(m.dip_offset(outs + ins) - np.hypot(*target)) < 0.3
    # without enough out-of-eclipse frames there is no baseline, hence no localisation
    assert m.dip_offset(outs[:1] + ins) is None


def test_seeing_matched_out_uses_only_equally_bad_frames():
    m = _mod()
    ins = [_epoch(True, [], seeing=s) for s in (2.0, 2.2, 2.4)]
    good_seeing_quiet = [_epoch(False, [], snr=0.1, seeing=1.6) for _ in range(3)]
    bad_seeing_dip = [_epoch(False, [], snr=-4.0, seeing=s) for s in (2.3, 2.6)]
    assert m.seeing_matched_out(ins, good_seeing_quiet + bad_seeing_dip) == 4.0
    assert m.seeing_matched_out(ins, good_seeing_quiet) is None


def test_download_leaves_no_empty_file_on_timeout(tmp_path, monkeypatch):
    m = _mod()

    def boom(url, timeout):
        raise TimeoutError("read timed out")

    monkeypatch.setattr(m.urllib.request, "urlopen", boom)
    p = tmp_path / "lc.csv"
    try:
        m.download("http://x", str(p), 1)
    except TimeoutError:
        pass
    assert not p.exists()
    p.write_bytes(b"")  # an empty file left by an older run is refetched, not trusted

    class R:
        def read(self):
            return b"oid,mag\n1,18.0\n"

    monkeypatch.setattr(m.urllib.request, "urlopen", lambda url, timeout: R())
    m.download("http://x", str(p), 1)
    assert p.read_bytes().startswith(b"oid")
