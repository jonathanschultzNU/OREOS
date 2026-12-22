"""
Monomer model checks against analytic results for a displaced harmonic oscillator.

For a single mode of frequency w and Huang-Rhys displacement d (S = d**2) at zero
temperature, the rotating-frame excited-state Hamiltonian is w (b + d)^dag (b + d), whose
eigenvalues are n*w, and the line-shape function of every third-order pathway at t2 = 0 is

    J(t) = <0| exp(-i H_e t) |0> = exp(S * (exp(-i w t) - 1)),

with w in rad/fs. These tests pin the monomer Hamiltonian to that unit convention.

Run with:  python -m pytest tests
"""

import numpy as np
import pytest

from milk.defaults import check_inputs
from milk.simulations import process_time_domain_response, response_simulation
from milk.system_model import get_Hamiltonian

C_LIGHT = 2.9979e-5  # [cm/fs], as in milk/system_model.py
E1 = 14500.0
VIB = 1300.0


def _params(**overrides):
    p = {
        'model': 'monomer',
        'e1': str(E1),
        'vib_freq': {'1': str(VIB)},
        'displacement': {'1': '0.3'},
        'vmax': {'1': '8'},
        'temperature': '0',
        't2_points': '1',
        't1_points': '40',
        't3_points': '40',
        't1_step': '1',
        't3_step': '1',
    }
    p.update(overrides)
    return p


@pytest.fixture
def logfile(tmp_path):
    path = tmp_path / 'test.log'
    path.write_text('')
    return str(path)


def _build(p, logfile):
    p = check_inputs(p, logfile)
    return p, get_Hamiltonian(p, logfile)


def test_monomer_energies_are_angular_frequencies(logfile):
    """Rotating-frame energies are 2*pi*c*(n*w): ground block exactly, excited block analytically."""
    _, H = _build(_params(), logfile)
    w = 2 * np.pi * C_LIGHT * VIB  # [rad/fs]

    ground = np.sort(np.real(np.linalg.eigvals(H['Hgg'])))
    np.testing.assert_allclose(ground, w * np.arange(len(ground)), rtol=1e-12)

    # Displaced oscillator: levels n*w; the truncated basis is accurate for low n
    excited = np.sort(np.real(np.linalg.eigvals(H['Hee'])))
    np.testing.assert_allclose(excited[:4], w * np.arange(4), rtol=0, atol=1e-6 * w)


def test_monomer_ground_eigensystem_present(logfile):
    """The thermal initial state needs the ground-block eigensystem (KeyError otherwise)."""
    _, H = _build(_params(), logfile)
    assert 'ground eigenvals' in H and 'ground eigenvecs' in H


def test_monomer_response_matches_displaced_oscillator(logfile):
    """Each pathway at t2 = 0 follows J(t) along t3 and J (non-rephasing) or J* (rephasing) along t1."""
    p, H = _build(_params(), logfile)
    R, Rt1t3 = response_simulation(p, H, logfile)

    w = 2 * np.pi * C_LIGHT * VIB
    S = 0.3 ** 2
    t = R['t1']
    J = np.exp(S * (np.exp(-1j * w * t) - 1))

    for k, J_t1 in (('1', J), ('2', J.conj()), ('3', J.conj()), ('4', J)):
        along_t3 = Rt1t3[k][:, 0, 0]
        along_t1 = Rt1t3[k][0, :, 0]
        np.testing.assert_allclose(along_t3 / along_t3[0], J, atol=1e-7)
        np.testing.assert_allclose(along_t1 / along_t1[0], J_t1, atol=1e-7)


def test_monomer_vibronic_peak_spacing(logfile):
    """The 0-0 and 0-1 diagonal peaks of the absorptive 2D spectrum are one vibrational quantum apart."""
    p, H = _build(
        _params(
            displacement={'1': '0.7'},
            t1_points='64',
            t3_points='64',
            t1_step='4',
            t3_step='4',
            **{'padding value': '256', 'bath_t1t3_disorder': '150'},
        ),
        logfile,
    )
    R, Rt1t3 = response_simulation(p, H, logfile)
    R = process_time_domain_response(p, R, Rt1t3, H, logfile)['R']

    diag = np.abs(np.diag(R['Rw1w3Absorptive'][:, :, 0]))
    w1 = R['w1']
    dw = R['dw1']

    # strongest local maxima on the diagonal
    is_peak = (diag[1:-1] > diag[:-2]) & (diag[1:-1] > diag[2:])
    idx = np.where(is_peak)[0] + 1
    top2 = np.sort(w1[idx[np.argsort(diag[idx])[-2:]]])

    assert abs(top2[0] - E1) <= 0.5 * dw
    assert abs((top2[1] - top2[0]) - VIB) <= 1.5 * dw
