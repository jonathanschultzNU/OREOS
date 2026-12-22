"""
Checks of the frequency axes and the bath lineshape against analytic results.

Run with:  python -m pytest tests
"""

import numpy as np
import pytest

from milk.signal_processing import response_FFT
from milk.simulations import kubo_lineshape

C_LIGHT = 2.9979e-5  # [cm/fs]


def _grid(n_t=64, dt=4.0, n_w=256, e1=14500.0):
    """Time and frequency grids built exactly as in milk.simulations.response_simulation."""
    R = {'rnum': 4, 'nt1': n_t, 'nt2': 1, 'nt3': n_t, 'nw1': n_w, 'nw3': n_w}
    R['t1'] = R['t3'] = np.arange(n_t) * dt
    R['dw1'] = R['dw3'] = 1 / (C_LIGHT * dt * n_w)
    R['w1'] = np.arange(-n_w * R['dw1'] / 2, n_w * R['dw1'] / 2, R['dw1']) + e1
    R['w3'] = np.arange(-n_w * R['dw3'] / 2, n_w * R['dw3'] / 2, R['dw3']) + e1
    return R, e1


@pytest.mark.parametrize('m', [0, 7, -12])
def test_fft_peak_lands_on_its_frequency(m):
    """A coherence oscillating at an on-grid offset W peaks exactly at w1 = w3 = e1 + W, in every pathway."""
    R, e1 = _grid()
    offset = m * R['dw1']                         # [cm^-1], exactly on the grid
    W = 2 * np.pi * C_LIGHT * offset              # [rad/fs]
    t3, t1 = np.meshgrid(R['t3'], R['t1'], indexing='ij')   # arrays are [t3, t1, t2]
    decay = np.exp(-(t1 + t3) / 60.0)
    nonreph = (np.exp(-1j * W * (t3 + t1)) * decay)[..., None]
    reph = (np.exp(-1j * W * (t3 - t1)) * decay)[..., None]   # t1 coherence is the conjugate
    signals = {'1': nonreph, '2': reph, '3': reph, '4': nonreph}

    _, _, Rw1w3 = response_FFT({}, R, signals)

    for k in '1234':
        i3, i1 = np.unravel_index(np.argmax(np.abs(Rw1w3[k][:, :, 0])), Rw1w3[k].shape[:2])
        assert R['w3'][i3] == pytest.approx(e1 + offset, abs=1e-6), k
        assert R['w1'][i1] == pytest.approx(e1 + offset, abs=1e-6), k


@pytest.mark.parametrize('disorder', [50.0, 150.0])
def test_kubo_static_limit_has_rms_width_in_wavenumbers(disorder):
    """With a long correlation time the line is a Gaussian whose standard deviation is `disorder` cm^-1."""
    dt, n = 0.5, 2 ** 16
    t = np.arange(n) * dt
    tau = 1e6                                     # static limit (tau >> line decay time)
    signal = kubo_lineshape(t, disorder, tau)

    # Independent reference: the time-domain Gaussian exp(-sigma^2 t^2 / 2), sigma = 2 pi c D
    sigma = 2 * np.pi * C_LIGHT * disorder
    np.testing.assert_allclose(signal[t < 200], np.exp(-0.5 * (sigma * t[t < 200]) ** 2), rtol=0, atol=1e-4)

    # Spectral check: the standard deviation of the absorption line, in cm^-1
    full = np.concatenate([signal, signal[:0:-1]])           # even extension in time -> real spectrum
    spec = np.real(np.fft.fft(full))
    nu = np.fft.fftfreq(full.size, d=dt) / C_LIGHT           # [cm^-1]
    std = np.sqrt(np.sum(spec * nu ** 2) / np.sum(spec))
    assert std == pytest.approx(disorder, rel=1e-3)


def test_kubo_fast_modulation_limit():
    """For t >> tau the decay is exponential with rate Delta^2 tau (motional narrowing)."""
    disorder, tau = 30.0, 5.0
    delta = 2 * np.pi * C_LIGHT * disorder
    t = np.linspace(200.0, 400.0, 5)
    g = -np.log(kubo_lineshape(t, disorder, tau))
    np.testing.assert_allclose(np.diff(g) / np.diff(t), delta ** 2 * tau, rtol=1e-12)
