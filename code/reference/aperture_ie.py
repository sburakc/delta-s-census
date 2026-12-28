"""Reference solution for the window and resonator families (P, K, R): integral equation for the tangential
electric field in the apertures, Galerkin method with a basis that contains the edge condition.

The formulation is independent of the finite element method. The unknown is the tangential electric field in the
aperture planes; every region enters through its own sum of waveguide modes (TE/TM, closed form).
Basis: products of weighted Gegenbauer polynomials on the aperture rectangle. The field component normal to an edge
behaves as d^(lam-1), the component parallel to it as d^lam (lam = 1/2 for a sheet of zero thickness, 2/3 for a
right-angled metal edge of a thick wall). The projections onto the modes are Bessel functions in closed form
(Gradshteyn and Ryzhik 7.321).
Geometry: a = 1 (u = y), b = 0.45 (v = z), propagation along x. Time convention exp(+j w t). The S-parameters refer
to the port planes at the distance L, as in the finite element model.
abc=True: the single-mode port condition of the finite element model (n x curl E = j beta10 E_t) is also applied to
the evanescent modes, so that both methods solve the SAME boundary value problem. abc=False: infinite waveguide.

Units: lengths in units of the guide width a, k0 in units of 1/a.
Geometry dictionaries (see DATA_CARD.md): family 'P' {window, L}, 'K' {window, thickness, L},
'R' {windows, thickness, spacing, L}.
"""
import numpy as np
from scipy.special import jv, gamma, eval_gegenbauer, eval_chebyt, roots_jacobi

A_ = 1.
B_ = .45


def g_functions(nu, Nb, kap):
    """g_i(kap), i = 0..Nb-1:  int_{-1}^{1} (1-s^2)^(nu-1/2) P_i(s) e^{j kap s} ds = j^i g_i(kap),
    g_i = 2^nu Gamma(nu+1) (1+i) J_{i+nu}(kap)/kap^nu"""
    kap = np.asarray(kap, float); out = np.zeros((Nb, len(kap))); z = kap > 1e-12
    for i in range(Nb):
        out[i, z] = 2**nu * gamma(nu + 1) * (1 + i) * jv(i + nu, kap[z]) / kap[z]**nu
        if i == 0: out[i, ~z] = 1.
    return out


def basis_polynomial(nu, i, s):
    """polynomial consistent with g_functions (used only for the self test)"""
    if nu == 0: return eval_chebyt(i, s) * (1 + i) / np.pi
    return eval_gegenbauer(i, nu, s) * (1 + i) * 2**(2 * nu - 1) * gamma(nu + 1) * gamma(nu) * gamma(i + 1) / (np.pi * gamma(i + 2 * nu))


def check_projection(nu, Nb=6, kaps=(0., .7, 3.3, 25.)):
    """closed form against Gauss-Jacobi quadrature; largest absolute difference"""
    s, w = roots_jacobi(400, nu - .5, nu - .5); f = 0.
    for kap in kaps:
        g = g_functions(nu, Nb, [kap])[:, 0]
        for i in range(Nb):
            I = np.sum(w * basis_polynomial(nu, i, s) * np.exp(1j * kap * s)); f = max(f, abs(I - 1j**i * g[i]))
    return f


def projection_tables(nu, Nb, k, w, uc, U0):
    """Tc[i,m] = int W_i cos(k_m (u-U0)) du, Ts[i,m] = int W_i sin(k_m (u-U0)) du; aperture width w, centre uc"""
    k = np.asarray(k, float); g = g_functions(nu, Nb, k * w / 2); ph = (k * (uc - U0))[None, :] + np.arange(Nb)[:, None] * np.pi / 2
    return (w / 2) * g * np.cos(ph), (w / 2) * g * np.sin(ph)


class AperturePlane:
    def __init__(s, rect, lam, Nu, Nv): s.rect = rect; s.lam = lam; s.Nu = Nu; s.Nv = Nv; s.n = 2 * Nu * Nv

    def tables(s, guide, Mu, Mv):
        U0, W, V0, H = guide; u1, u2, v1, v2 = s.rect; ku = np.pi * np.arange(Mu + 1) / W; kv = np.pi * np.arange(Mv + 1) / H; nn = s.lam - .5; nt = s.lam + .5
        TcnU, _ = projection_tables(nn, s.Nu, ku, u2 - u1, (u1 + u2) / 2, U0); _, TstU = projection_tables(nt, s.Nu, ku, u2 - u1, (u1 + u2) / 2, U0)
        TcnV, _ = projection_tables(nn, s.Nv, kv, v2 - v1, (v1 + v2) / 2, V0); _, TstV = projection_tables(nt, s.Nv, kv, v2 - v1, (v1 + v2) / 2, V0)
        return ku, kv, TcnU, TstU, TcnV, TstV


def coth(z): e = np.exp(-2 * z); return (1 + e) / (1 - e)
def csch(z): e = np.exp(-z); return 2 * e / (1 - e * e)


def kernel(PA, PB, guide, k0, weight, Mu, Mv, chunk=48):
    """Y[p,q] = sum over modes y_mode w_mode <f_p,e_mode><f_q,e_mode>; PA row plane, PB column plane; weight(gam, ytilde, kind) -> array"""
    U0, W, V0, H = guide; ku, kv, AcU, AsU, AcV, AsV = PA.tables(guide, Mu, Mv); _, _, BcU, BsU, BcV, BsV = PB.tables(guide, Mu, Mv)
    nA = PA.Nu * PA.Nv; nB = PB.Nu * PB.Nv; Kuu = np.zeros((PA.Nu, PA.Nv, PB.Nu, PB.Nv), complex); Kuv = Kuu.copy(); Kvu = Kuu.copy(); Kvv = Kuu.copy()
    kv2 = kv**2; en = np.where(np.arange(Mv + 1) == 0, 2., 1.)
    for m0 in range(0, Mu + 1, chunk):
        mm = np.arange(m0, min(m0 + chunk, Mu + 1)); ku_ = ku[mm][:, None]; kc2 = ku_**2 + kv2[None, :]; kc2[kc2 == 0] = 1.   # (0,0) mode does not exist: set to zero below
        gam = np.sqrt((kc2 - k0**2).astype(complex)); gam = np.where(gam.real < 0, -gam, gam); gam = np.where((gam.real == 0) & (gam.imag < 0), -gam, gam)   # evanescent: +real; propagating: +j beta
        yTE = gam * weight(gam, gam, 'TE'); yTM = (-k0**2 / gam) * weight(gam, -k0**2 / gam, 'TM')
        N2 = 4 / (W * H) / (np.where(mm == 0, 2., 1.)[:, None] * en[None, :]); c0 = N2 / kc2
        if m0 == 0: c0[0, 0] = 0.
        cuu = c0 * (kv2[None, :] * yTE + ku_**2 * yTM); cuv = c0 * ku_ * kv[None, :] * (yTM - yTE); cvv = c0 * (ku_**2 * yTE + kv2[None, :] * yTM)
        # sum over n
        Quu = (cuu[:, None, :] * AsV[None, :, :]) @ BsV.T; Quv = (cuv[:, None, :] * AsV[None, :, :]) @ BcV.T; Qvu = (cuv[:, None, :] * AcV[None, :, :]) @ BsV.T; Qvv = (cvv[:, None, :] * AcV[None, :, :]) @ BcV.T
        Kuu += np.einsum('im,km,mjl->ijkl', AcU[:, mm], BcU[:, mm], Quu); Kuv += np.einsum('im,km,mjl->ijkl', AcU[:, mm], BsU[:, mm], Quv)
        Kvu += np.einsum('im,km,mjl->ijkl', AsU[:, mm], BcU[:, mm], Qvu); Kvv += np.einsum('im,km,mjl->ijkl', AsU[:, mm], BsU[:, mm], Qvv)
    r = lambda K: K.reshape(nA, nB)
    return np.block([[r(Kuu), r(Kuv)], [r(Kvu), r(Kvv)]])


def te10(P, guide):
    """<f_q, e_TE10>, e_TE10 = -sqrt(2/(W H)) sin(pi (u-U0)/W) v^ (main guide only)"""
    U0, W, V0, H = guide; ku, kv, TcnU, TstU, TcnV, TstV = P.tables(guide, 1, 0); t = np.zeros(P.n); t[P.Nu * P.Nv:] = (-np.sqrt(2 / (W * H)) * np.outer(TstU[:, 1], TcnV[:, 0])).ravel(); return t


MAIN_GUIDE = (0., A_, 0., B_)


def cascade(d):
    """from the geometry dictionary: planes [(rect, lam)], regions [(kind, guide, length)] (first and last: port regions, length = L)"""
    a = d['family']; L = d['L']; kw = lambda w: (w[0], w[1] - w[0], w[2], w[3] - w[2])
    if a == 'P': return [(d['window'], .5)], [('big', MAIN_GUIDE, L), ('big', MAIN_GUIDE, L)]
    if a == 'K': return [(d['window'], 2 / 3), (d['window'], 2 / 3)], [('big', MAIN_GUIDE, L), ('window', kw(d['window']), d['thickness']), ('big', MAIN_GUIDE, L)]
    if a == 'R':
        w1, w2 = d['windows']; t = d['thickness']
        if t == 0: return [(w1, .5), (w2, .5)], [('big', MAIN_GUIDE, L), ('big', MAIN_GUIDE, d['spacing']), ('big', MAIN_GUIDE, L)]
        return [(w1, 2 / 3), (w1, 2 / 3), (w2, 2 / 3), (w2, 2 / 3)], [('big', MAIN_GUIDE, L), ('window', kw(w1), t), ('big', MAIN_GUIDE, d['spacing']), ('window', kw(w2), t), ('big', MAIN_GUIDE, L)]
    raise ValueError(a)


def solve(d, k0, Nb=8, M=2000, abc=True, details=False, Nmin=3):
    """S (2x2) referred to the port planes. Nb: number of basis functions along the longest aperture side
    (proportional along the other side, at least Nmin). M: number of modes along u in the main guide."""
    pl, bl = cascade(d); b10 = np.sqrt(k0**2 - (np.pi / A_)**2); D = []
    for rect, lam in pl:
        w = rect[1] - rect[0]; h = rect[3] - rect[2]; s = max(w, h); D.append(AperturePlane(rect, lam, max(Nmin, int(round(Nb * w / s))), max(Nmin, int(round(Nb * h / s)))))
    J = len(D); of = np.concatenate([[0], np.cumsum([P.n for P in D])]); n = of[-1]; Mx = np.zeros((n, n), complex)

    def mode_numbers(guide):   # same cut-off in both directions
        return max(8, int(round(M * guide[1] / A_))), max(8, int(round(M * guide[3] / A_)))
    for r, (kind, guide, ln) in enumerate(bl):
        Mu, Mv = mode_numbers(guide)
        if r == 0 or r == len(bl) - 1:
            j = 0 if r == 0 else J - 1
            if abc:
                def weight(gam, yt, tp, ln=ln):
                    G = (yt - 1j * b10) / (yt + 1j * b10); e = G * np.exp(-2 * gam * ln); return (1 - e) / (1 + e)
            else: weight = lambda gam, yt, tp: 1.
            Mx[of[j]:of[j + 1], of[j]:of[j + 1]] += kernel(D[j], D[j], guide, k0, weight, Mu, Mv)
        else:
            jA = r - 1; jB = r; Ks = kernel(D[jA], D[jA], guide, k0, lambda gam, yt, tp, ln=ln: coth(gam * ln), Mu, Mv)
            Mx[of[jA]:of[jA + 1], of[jA]:of[jA + 1]] += Ks
            if (D[jA].rect == D[jB].rect) and D[jA].lam == D[jB].lam and D[jA].Nu == D[jB].Nu: Mx[of[jB]:of[jB + 1], of[jB]:of[jB + 1]] += Ks
            else: Mx[of[jB]:of[jB + 1], of[jB]:of[jB + 1]] += kernel(D[jB], D[jB], guide, k0, lambda gam, yt, tp, ln=ln: coth(gam * ln), Mu, Mv)
            # the coupling term converges exponentially: modes with gam*ln > 40 are dropped
            Mk = int(min(M, max(30, 45 / ln / np.pi * A_ + k0))); Mu2, Mv2 = max(8, int(round(Mk * guide[1] / A_))), max(8, int(round(Mk * guide[3] / A_)))
            if kind == 'window': Mu2, Mv2 = min(Mu, max(8, int(45 / ln / np.pi * guide[1]) + 4)), min(Mv, max(8, int(45 / ln / np.pi * guide[3]) + 4))
            Km = kernel(D[jA], D[jB], guide, k0, lambda gam, yt, tp, ln=ln: csch(gam * ln), Mu2, Mv2)
            Mx[of[jA]:of[jA + 1], of[jB]:of[jB + 1]] -= Km; Mx[of[jB]:of[jB + 1], of[jA]:of[jA + 1]] -= Km.T
    L = d['L']; t1 = te10(D[0], MAIN_GUIDE); t2 = te10(D[-1], MAIN_GUIDE); R = np.zeros((n, 2), complex); A = np.exp(-1j * b10 * L)
    R[of[0]:of[1], 0] = 2j * b10 * A * t1; R[of[J - 1]:of[J], 1] = 2j * b10 * A * t2
    sc = 1 / np.sqrt(np.abs(np.diag(Mx))); C = sc[:, None] * np.linalg.solve(sc[:, None] * Mx * sc[None, :], sc[:, None] * R)
    V1 = t1 @ C[of[0]:of[1], :]; V2 = t2 @ C[of[J - 1]:of[J], :]; S = np.zeros((2, 2), complex)
    S[0, 0] = V1[0] * A - A * A; S[1, 0] = V2[0] * A; S[1, 1] = V2[1] * A - A * A; S[0, 1] = V1[1] * A
    if details: return S, dict(n=int(n), asymmetry=float(np.abs(Mx - Mx.T).max() / np.abs(Mx).max()), condition=float(np.linalg.cond(sc[:, None] * Mx * sc[None, :])))
    return S


def solve_extrapolated(d, k0, Nb=8, Ms=(1000, 2000, 4000), abc=True, Nmin=3):
    """extrapolation M -> infinity: S(M) = S_inf + (c1 + c2 ln M)/M^(2 lam) (three points, exact fit). Also returns the raw values."""
    lam = cascade(d)[0][0][1]; Sm = [solve(d, k0, Nb, M, abc, Nmin=Nmin) for M in Ms]; X = np.array([[1, M**(-2 * lam), np.log(M) * M**(-2 * lam)] for M in Ms[-3:]])
    c = np.linalg.solve(X, np.array([s.ravel() for s in Sm[-3:]])); return c[0].reshape(2, 2), Sm


if __name__ == '__main__':
    import time
    print('projection formula (closed form - Gauss-Jacobi), largest difference: nu=0:', check_projection(0.), ' nu=1:', check_projection(1.), ' nu=1/6:', check_projection(1 / 6), ' nu=7/6:', check_projection(7 / 6))
    k0 = 1.5 * np.pi; d = dict(family='P', window=[.3, .7, .1, .3], L=1.0)
    for Nb in (4, 6, 8):
        for M in (500, 1000, 2000):
            t0 = time.time(); S, info = solve(d, k0, Nb, M, details=True); print('P Nb', Nb, 'M', M, 'S11 %.6f%+.6fj S21 %.6f%+.6fj' % (S[0, 0].real, S[0, 0].imag, S[1, 0].real, S[1, 0].imag), 'power', abs(S[0, 0])**2 + abs(S[1, 0])**2, info, round(time.time() - t0, 1), flush=True)
