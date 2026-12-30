import base64
import zlib
import numpy as np
import pandas as pd
import pytest
from nemo import soc


def model():
    mu = np.zeros((2, 2, 3))
    mu[0, 1, 0] = mu[1, 0, 0] = 1.
    h = np.zeros((2, 1, 3), complex)
    h[1, 0, 0] = .001j
    raw = np.r_[2., 2., mu.ravel(), np.zeros(3), h.ravel(), np.zeros(9)]
    payload = base64.b64encode(zlib.compress(raw.astype("<c16").tobytes())).decode()
    return pd.Series(dict(mix_v1=payload, e_s1=2., e_t1=2.,
                          gamma_s0=.1, gamma_s1=.3, gamma_t1=.1,
                          chi_s1=.25, chi_t1=.25, dmu_s1_x=1.,
                          dmu_t1_x=-1., dmu_s1_y=0., dmu_s1_z=0.,
                          dmu_t1_y=0., dmu_t1_z=0.))


def test_opposed_response_at_resonance():
    s, t = soc.optical_states(model(), 0., 0.)
    assert s[1, 2] == pytest.approx(0., abs=1e-14)
    assert s[1, 3] == pytest.approx(.2)
    assert t[0, 2] == pytest.approx(1/6)
    assert s[1, 1]+t[0, 1] == pytest.approx(4/(3*soc.HA))


def test_common_source_field():
    row = model()
    es, et, *_ = soc.medium(row, .6, .4, 't1')
    assert es[0] == pytest.approx(2.-.6*.2-.4*.25+.4*.25)
    assert et[0] == pytest.approx(2.-.4*.25-.4*.25)
    assert soc.optical_states(row, .6, .4, 't1')[1][0, 1] < 1e-5
    with pytest.raises(ValueError):
        soc.medium(row, .3, .4)
