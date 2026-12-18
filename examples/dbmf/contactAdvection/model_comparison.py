#!/usr/bin/env python3
"""
model_comparison.py - why the mixture Gamma is advected quasi-conservatively (volume-weighted) and not as den*Gamma.

    python3 model_comparison.py [--nx 200] [--steps 400]

Stand-alone 1D first-order HLLC scheme with Gamma = 1/(gamma-1) as the interface variable, helium slab in air at uniform
p = 1e5 Pa and u = 100 m/s (periodic). Two ways of carrying Gamma are compared:

  conservative  d(den*Gamma)/dt + d(den*Gamma*u)/dx = 0        Gamma = (den*Gamma)/den  (mass-weighted: the "mass fraction"
                                                               way, as in the first proposal of the project notes)
  quasi-cons.   dGamma/dt + d(Gamma u)/dx - Gamma du/dx = 0   (Abgrall 1996; the alpha equation of dbmf, Gamma linear in alpha)

In a mixed cell the update of the internal energy den*e = Gamma p is volume-weighted, the update of den*Gamma is mass-weighted;
the two differ whenever the densities differ, so the conservative form cannot keep p uniform (Karni 1994), while the
quasi-conservative form keeps p and u uniform to round-off. Prints the maximum relative pressure and velocity errors.
"""
import argparse
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('--nx', type=int, default=200)
ap.add_argument('--steps', type=int, default=400)
args = ap.parse_args()

G1, G2 = 1.0 / (1.6667 - 1.0), 1.0 / (1.4 - 1.0)       # helium, air
R1, R2 = 2077.1, 287.058
p0, u0, T0 = 1.0e5, 100.0, 300.0
nx = args.nx
dx = 1.0 / nx
x = (np.arange(nx) + 0.5) * dx
he = (x > 0.2) & (x < 0.4)
Gam0 = np.where(he, G1, G2)
rho0 = p0 / (np.where(he, R1, R2) * T0)


def c_of(rho, p, Gam):
    return np.sqrt((Gam + 1.0) * p / (Gam * rho))


def hllc_flux(rL, uL, pL, GL, rR, uR, pR, GR):
    """HLLC with the contact speed S*; returns fluxes of rho, rho u, E, and the Gamma-flux carrier (upwind Gamma), S*."""
    cL, cR = c_of(rL, pL, GL), c_of(rR, pR, GR)
    SL = np.minimum(uL - cL, uR - cR)
    SR = np.maximum(uL + cL, uR + cR)
    Ss = (pR - pL + rL * uL * (SL - uL) - rR * uR * (SR - uR)) / (rL * (SL - uL) - rR * (SR - uR))
    EL, ER = GL * pL + 0.5 * rL * uL ** 2, GR * pR + 0.5 * rR * uR ** 2
    FL = np.array([rL * uL, rL * uL ** 2 + pL, (EL + pL) * uL])
    FR = np.array([rR * uR, rR * uR ** 2 + pR, (ER + pR) * uR])
    UL, UR = np.array([rL, rL * uL, EL]), np.array([rR, rR * uR, ER])

    def star(r, u, p, E, S):
        f = (S - u) / (S - Ss)
        return np.array([r * f, r * f * Ss, r * f * (E / r + (Ss - u) * (Ss + p / (r * (S - u))))])
    FsL = FL + SL * (star(rL, uL, pL, EL, SL) - UL)
    FsR = FR + SR * (star(rR, uR, pR, ER, SR) - UR)
    F = np.where(SL >= 0, FL, np.where(SR <= 0, FR, np.where(Ss >= 0, FsL, FsR)))
    Sc = np.where(SL >= 0, uL, np.where(SR <= 0, uR, Ss))
    return F, Sc


def run(kind):
    rho, u, p, Gam = rho0.copy(), np.full(nx, u0), np.full(nx, p0), Gam0.copy()
    rhoG = rho * Gam
    c = c_of(rho, p, Gam)
    dt = 0.4 * dx / np.max(np.abs(u) + c)
    E = Gam * p + 0.5 * rho * u ** 2
    q = np.array([rho, rho * u, E])
    pmax = 0.0
    umax = 0.0
    for n in range(args.steps):
        rho, mom, E = q
        u = mom / rho
        if kind == 'conservative':
            Gam = rhoG / rho
        p = (E - 0.5 * rho * u ** 2) / Gam
        pmax = max(pmax, np.max(np.abs(p - p0)) / p0)
        umax = max(umax, np.max(np.abs(u - u0)) / u0)
        rR, uR, pR, GR = [np.roll(a, -1) for a in (rho, u, p, Gam)]
        F, Sc = hllc_flux(rho, u, p, Gam, rR, uR, pR, GR)      # flux through face i+1/2
        Fm = np.roll(F, 1, axis=1)
        Scm = np.roll(Sc, 1)
        q = q - dt / dx * (F - Fm)
        Gup = np.where(Sc >= 0, Gam, GR)                      # upwind Gamma at face i+1/2 (by the contact speed)
        if kind == 'conservative':
            fG = Gup * F[0]                                   # HLLC: flux of den*Gamma = Gamma_upwind * mass flux
            rhoG = rhoG - dt / dx * (fG - np.roll(fG, 1))
        else:
            Gam = Gam - dt / dx * (Gup * Sc - np.roll(Gup * Sc, 1) - Gam * (Sc - Scm))
    return pmax, umax


for kind in ('conservative', 'quasi-conservative'):
    pe, ue = run(kind)
    print('%-20s max |p-p0|/p0 = %.3e   max |u-u0|/u0 = %.3e   (nx = %d, %d steps)' % (kind, pe, ue, nx, args.steps))
