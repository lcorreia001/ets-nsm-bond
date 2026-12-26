"""Values printed in the paper. Run: python -m pytest tests   (or python tests/test_paper_values.py)"""
import math, os, sys
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
sys.path[:0] = [os.path.join(ROOT, 'model'), os.path.join(ROOT, 'calibration'), os.path.join(ROOT, 'parametric')]
from ets_nsm import run, TANGENT
from laws import ets, nsm
from pullout import peaks

STRAIGHT = {(8, 50): (18.87, 20.32), (8, 100): (35.34, 37.96), (8, 300): (60.39, 64.09),
            (10, 50): (23.70, 25.52), (10, 100): (44.96, 48.34), (10, 300): (81.83, 86.81),
            (12, 50): (28.52, 30.71), (12, 100): (54.58, 58.72), (12, 300): (105.08, 111.43)}
# d 10, Lh 100, Li 200 mm, G_LT 4 GPa. Transition of the paper (tangent length of 4d) and sharp bend
BENT = {1.0: {0: 85.6, 15: 85.0, 30: 83.8, 45: 82.5, 60: 64.3, 75: 51.1, 90: 45.3}, 0.6: {30: 81.8, 45: 74.4, 60: 64.2, 90: 45.3}}
SHARP = {0: 85.6, 15: 76.6, 30: 59.1, 45: 51.7, 60: 49.2, 75: 47.9, 90: 47.4}


def test_straight_bars():
    for (d, L), ref in STRAIGHT.items():
        for law, r in zip((nsm(25), ets(25)), ref):
            F, _ = peaks([L], d, 150e3, law[1], law[2], law[3], law[4])
            assert abs(F[0]/1e3 - r) < 0.02, (d, L)
            fe = run(L/2, L/2, 0, d, 150e3, 2000, 25, law, law, du=0.005)['capacity']/1e3
            assert abs(fe/r - 1) < 0.002, (d, L)


def test_bent_bar():
    k = lambda t, **a: run(100, 200, t, 10, 150e3, 2000, 25, nsm(25), ets(25), du=0.005, **a)['capacity']/1e3
    for beta, v in BENT.items():
        for t, r in v.items():
            assert abs(k(t, tangent=TANGENT*10, beta=beta) - r) < 0.06, (beta, t)
    for t, r in SHARP.items():
        assert abs(k(t) - r) < 0.06, t


def test_worked_example():
    law = nsm(25)
    assert abs(law[1] - 15.36) < 0.01 and abs(law[3] - 1.015) < 0.002
    assert abs(math.sqrt(2*150e3*math.pi*25*math.pi*10*0.5*0.85*law[1]*law[3])/1e3 - 70.1) < 0.1


def test_bend_assumptions():
    import bend_assumptions as b                     # second version of the program
    law = nsm(25)
    for lh, t, T, beta, ref in ((50, 30, 40, 1, 3.38), (50, 30, 40, .6, 3.37), (50, 30, 0, 1, 2.11), (100, 30, 40, .6, 1.82), (200, 30, 40, 1, 1.25), (50, 60, 30, 1, 2.17)):
        F0 = peaks([lh], 10, 150e3, law[1], law[2], law[3], law[4])[0][0]/1e3
        F = b.run(lh, 200, t, law_h=law, law_i=ets(25), tangent=T, beta=beta, umax=4., drop=.25)['F']
        assert abs(F/F0 - ref) < 0.01, (lh, t, T, beta)
        assert abs(run(lh, 200, t, 10, 150e3, 2000, 25, law, ets(25), tangent=T, beta=beta, umax=4.)['capacity']/1e3/F - 1) < 1e-4


def test_simplified_equations():
    from design_equations import simple, refined
    assert abs(simple(10, 100, 200, 30) - 85.0) < .1 and abs(refined(10, 100, 200, 30, 25, 1.0) - 77.5) < .1
    from common_equation import estimate, terms
    for v, ref in ((terms(8, 50, 300, 45, 40), (3.23, 27.62, 70.64, 75.24, 73.23)), ((estimate(8, 50, 300, 45, 40, .8), estimate(10, 100, 200, 30, 16, .6)), (61.81, 73.23))):
        assert all(abs(x - y) < .01 for x, y in zip(v, ref)), v
    for b, ref in ((1., 71.31), (.8, 61.38), (.6, 50.35)):
        assert abs(run(50, 300, 45, 8, 150e3, 2000, 40, nsm(40), ets(40), tangent=32., beta=b, du=.005)['capacity']/1e3 - ref) < .01, b


if __name__ == '__main__':
    test_straight_bars(); test_bent_bar(); test_worked_example(); test_bend_assumptions(); test_simplified_equations(); print('all values reproduced')
