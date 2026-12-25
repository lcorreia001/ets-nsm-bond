"""Bond laws of the two segments (paper, Eqs. for the NSM and ETS laws). fc = mean cylinder strength [MPa]."""
import json, math, os
from ets_nsm import new_law

_C = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'bond_law_coefficients.json')))
NSM, ETS = _C['NSM']['coefficients'], _C['ETS']


def fcm(fck):
    """Mean cylinder strength, EN 1992-1-1 Table 3.1."""
    return fck + 8.0


def nsm(fck, deformed=1, cementitious=0, k=2.0, factor=1.0):
    """NSM bar. k = groove width / bar diameter; factor multiplies tau_m."""
    tm = factor*math.exp(NSM['a_0'] + NSM['a_fc']*math.log(fcm(fck)/30) + NSM['a_def']*deformed
                         + NSM['a_cem']*cementitious + NSM['a_k']*math.log(k/2))
    return new_law(tm, math.exp(NSM['c0'] + NSM['c_def']*deformed), 1.2 + math.exp(NSM['e_0'] + NSM['e_def']*deformed))


def ets(fck, fibre='cfrp', epoxy=True, factor=1.0):
    """ETS bar. fibre: 'cfrp', 'gfrp', 'steel' or 'afrp'."""
    f = 1.0 if fibre == 'cfrp' else ETS['factors'][fibre]
    if not epoxy:
        f *= ETS['factors']['nonep']
    return new_law(factor*f*ETS['tau_m_CFRP_epoxy_fc30']*math.sqrt(fcm(fck)/30), ETS['s_m'], ETS['eta'])
