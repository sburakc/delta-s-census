"""Reference solution for the dielectric block family (D): block of full width and partial height, length l along x.

Method: mode matching (Galerkin). Empty guide: TE/TM modes with respect to x; block region: TE^z / TM^z (LSE / LSM)
modes of the guide layered in z. Their eigenvalues follow from the transcendental dispersion equation (transfer
matrix, scan and bisection); the overlap integrals are in closed form.
The field has a single harmonic along y (k_y = pi/a), so the problem reduces to the (x, z) plane, but the two
polarizations couple at the junctions (hybrid modes).
Unknowns: tangential E in the junction plane: E_y = sum alpha_n sin(k_n z), E_z = sum beta_n cos(k_n z), n <= M1.
The block region uses M2 = ratio*M1 modes.
Symmetry: PMC (even) and PEC (odd) wall in the middle of the block; S11 = (G_e + G_o)/2, S21 = (G_e - G_o)/2.
Time convention exp(+j w t). S refers to the port planes.
abc=True: the single-mode port condition of the finite element model is applied to the evanescent modes (same
boundary value problem).
Geometry dictionary: family 'D' {L, length, z1, z2, eps_r}; lengths in units of a, k0 in units of 1/a.
"""
import numpy as np

A_ = 1.
B_ = .45


def sinc(a):
    a = np.asarray(a, complex); k = np.abs(a) < 1e-7; b = np.where(k, 1., a); return np.where(k, 1 - a * a / 6, np.sin(b) / b)


def layer_cs(q2, d):
    """C = cos(q d), S = sin(q d)/q, q^2 real (possibly negative)"""
    q = np.sqrt(np.asarray(q2, complex)); return np.cos(q * d).real, (d * sinc(q * d)).real


def dispersion(tau, layers, k0, kind):
    """TE: psi(b); TM: (phi'/eps)(b). tau = -kappa. Also the (value, derivative) pairs at the start of every layer."""
    tau = np.asarray(tau, float)
    if kind == 'TE': f = np.zeros_like(tau); g = np.ones_like(tau)
    else: f = np.ones_like(tau); g = np.zeros_like(tau)
    start = []
    for z0, z1, ep in layers:
        start.append((f, g)); q2 = k0**2 * ep + tau; C, S = layer_cs(q2, z1 - z0)
        if kind == 'TE': f, g = f * C + g * S, -f * q2 * S + g * C
        else: f, g = f * C + g * ep * S, -f * q2 * S / ep + g * C
    return (f if kind == 'TE' else g), start


def roots(layers, k0, kind, M, step=60):
    """first M eigenvalues (increasing tau). Scan on s = sqrt(tau + k0^2 eps_max); the number of roots is checked by the asymptotic count."""
    em = max(e for _, _, e in layers); smax = (M + 3) * np.pi / B_ + k0 * np.sqrt(em); s = np.linspace(0, smax, int(smax / (np.pi / B_) * step)); tau = np.concatenate([[-k0**2 * em * (1 + 1e-9) - 1e-9], s[1:]**2 - k0**2 * em])   # first point just below the lower limit: a root exactly at the limit (uniform filling, TM_0) is not missed
    D = dispersion(tau, layers, k0, kind)[0]; i = np.nonzero(np.sign(D[:-1]) * np.sign(D[1:]) < 0)[0]; a = tau[i]; b = tau[i + 1]; fa = D[i]
    for _ in range(80):
        c = .5 * (a + b); fc = dispersion(c, layers, k0, kind)[0]; left = np.sign(fc) == np.sign(fa); a = np.where(left, c, a); fa = np.where(left, fc, fa); b = np.where(left, b, c)
    r = .5 * (a + b)
    assert len(r) >= M, (len(r), M)
    return r[:M]


class BlockModes:
    """modes of the block region and their overlap integrals with the harmonics"""
    def __init__(s, layers, k0, M2, M1):
        s.layers = layers; s.k0 = k0; kn = np.pi * np.arange(M1 + 1) / B_
        for kind in ('TE', 'TM'):
            tau = roots(layers, k0, kind, M2); _, start = dispersion(tau, layers, k0, kind); nrm = np.zeros(M2); Oc = np.zeros((M2, M1 + 1)); Os = np.zeros((M2, M1 + 1)); Ocp = np.zeros((M2, M1 + 1))
            for (z0, z1, ep), (f, g) in zip(layers, start):
                d = z1 - z0; q = np.sqrt((k0**2 * ep + tau).astype(complex)); q = np.where(np.abs(q) < 1e-9, 1e-9, q)
                al = f; be = g if kind == 'TE' else g * ep     # mode = al*c + be*s,  c = cos(q(z-z0)), s = sin(q(z-z0))/q;  derivative = -al q^2 s + be c
                # normalization: TE int psi^2, TM int phi^2/eps
                Icc = d / 2 + d / 2 * sinc(2 * q * d); Iss = np.where(np.abs(q * d) < 1e-3, d**3 / 3, (d / 2 - d / 2 * sinc(2 * q * d)) / q**2); Ics = (d * sinc(q * d))**2 / 2
                nrm += ((al**2 * Icc + 2 * al * be * Ics + be**2 * Iss).real) / (1 if kind == 'TE' else ep)
                ap = (kn[None, :] + q[:, None]) * d / 2; am = (kn[None, :] - q[:, None]) * d / 2; th = kn[None, :] * z0
                cc = (d / 2) * (np.cos(th + ap) * sinc(ap) + np.cos(th + am) * sinc(am)); cs = (d / 2) * (np.sin(th + ap) * sinc(ap) - np.sin(th + am) * sinc(am)) / q[:, None]   # int cos(kz) c, int cos(kz) s
                sc = (d / 2) * (np.sin(th + ap) * sinc(ap) + np.sin(th + am) * sinc(am)); ss = (d / 2) * (np.cos(th + am) * sinc(am) - np.cos(th + ap) * sinc(ap)) / q[:, None]   # int sin(kz) c, int sin(kz) s
                Oc += (al[:, None] * cc + be[:, None] * cs).real; Os += (al[:, None] * sc + be[:, None] * ss).real; Ocp += ((-al * q**2)[:, None] * cs + be[:, None] * cc).real
            sn = 1 / np.sqrt(nrm)[:, None]
            if kind == 'TE': s.kTE = -tau; s.Psi = (Os * sn)[:, 1:]; s.Psip = Ocp * sn      # Psi[l,n] n=1..M1 ; Psip[l,n] n=0..M1
            else: s.kTM = -tau; s.Phi = Oc * sn                                          # Phi[k,n] n=0..M1
        s.kn = kn


def gam_(k2): g = np.sqrt(np.asarray(k2, complex)); g = np.where(g.real < 0, -g, g); return np.where((g.real == 0) & (g.imag < 0), -g, g)


def solve(d, k0, M1=400, ratio=3, abc=True, Md=None, details=False):
    l = d['length']; L = d['L']; z1, z2 = d.get('z1', 0.), d['z2']; ep = d['eps_r']; ky = np.pi / A_; b10 = np.sqrt(k0**2 - ky**2)
    layers = ([(0., z1, 1.)] if z1 > 1e-12 else []) + [(z1, z2, ep)] + ([(z2, B_, 1.)] if z2 < B_ - 1e-12 else [])
    Md = Md or BlockModes(layers, k0, ratio * M1, M1); kn = Md.kn; n1 = M1; n = 2 * M1 + 1    # order of unknowns: alpha_1..alpha_M1, beta_0..beta_M1
    # operator of the empty guide (region I)
    YI = np.zeros((n, n), complex); kc2 = ky**2 + kn**2; g = gam_(kc2 - k0**2)

    def weight(gam, yt):
        if not abc: return np.ones_like(gam)
        G = (yt - 1j * b10) / (yt + 1j * b10); e = G * np.exp(-2 * gam * L); return (1 - e) / (1 + e)
    yTE = g * weight(g, g); yTM = (-k0**2 / g) * weight(g, -k0**2 / g)
    for i in range(1, M1 + 1):
        kc = kc2[i]; uTE = np.array([kn[i], -ky]) / np.sqrt(kc); uTM = np.array([ky, kn[i]]) / np.sqrt(kc); Bk = (B_ / 2) * (yTE[i] * np.outer(uTE, uTE) + yTM[i] * np.outer(uTM, uTM)); ia = i - 1; ib = n1 + i
        YI[ia, ia] += Bk[0, 0]; YI[ia, ib] += Bk[0, 1]; YI[ib, ia] += Bk[1, 0]; YI[ib, ib] += Bk[1, 1]
    YI[n1, n1] += B_ * g[0]
    gTE = gam_(ky**2 - Md.kTE); gTM = gam_(ky**2 - Md.kTM); A = np.exp(-1j * b10 * L); rhs = np.zeros(n, complex); rhs[n1] = 2 * B_ * g[0] * A; Gm = []
    for wall in ('PMC', 'PEC'):
        w = (lambda x: np.tanh(x)) if wall == 'PMC' else (lambda x: 1 / np.tanh(x)); wTE = w(gTE * l / 2); wTM = w(gTM * l / 2)
        D1 = wTE * Md.kTE / gTE; D2 = wTE / gTE; D4 = wTE / (gTE * Md.kTE); D3 = k0**2 * wTM * gTM / Md.kTM
        Y = YI.copy(); Y[:n1, :n1] += -(Md.Psi.T * D1) @ Md.Psi; X = -ky * (Md.Psi.T * D2) @ Md.Psip; Y[:n1, n1:] += X; Y[n1:, :n1] += X.T
        Y[n1:, n1:] += (Md.Phi.T * D3) @ Md.Phi - ky**2 * (Md.Psip.T * D4) @ Md.Psip
        sc = 1 / np.sqrt(np.abs(np.diag(Y))); c = sc * np.linalg.solve(sc[:, None] * Y * sc[None, :], sc * rhs); Gm.append(c[n1] * A - A * A)
    S11 = (Gm[0] + Gm[1]) / 2; S21 = (Gm[0] - Gm[1]) / 2; S = np.array([[S11, S21], [S21, S11]])
    if details: return S, dict(min_kappa_k0=float(min(np.abs(Md.kTE).min(), np.abs(Md.kTM).min()) / k0**2), G_even=Gm[0], G_odd=Gm[1])
    return S


def edge_exponent_dielectric(ep, alf=np.pi / 2):
    """edge exponent of a dielectric wedge (angle alf, relative eps): smallest positive root.
    even: tan(l(pi-alf/2)) = -eps tan(l alf/2); odd: tan(l(pi-alf/2)) = -tan(l alf/2)/eps"""
    from scipy.optimize import brentq
    f1 = lambda l: np.sin(l * (np.pi - alf / 2)) * np.cos(l * alf / 2) + ep * np.sin(l * alf / 2) * np.cos(l * (np.pi - alf / 2))
    f2 = lambda l: ep * np.sin(l * (np.pi - alf / 2)) * np.cos(l * alf / 2) + np.sin(l * alf / 2) * np.cos(l * (np.pi - alf / 2))
    r = []
    for f in (f1, f2):
        x = np.linspace(.05, 1.5, 3000); y = f(x); i = np.nonzero(y[:-1] * y[1:] < 0)[0]; r.append(brentq(f, x[i[0]], x[i[0] + 1]))
    return min(r), r


def solve_extrapolated(d, k0, Ms=(200, 400, 800), ratio=3, abc=True, exponent=None):
    """M1 -> infinity: S(M1) = S_inf + c M1^(-exponent); without exponent it is found from three points (Aitken)."""
    Sm = [solve(d, k0, M, ratio, abc) for M in Ms]; a, b, c = [s.ravel() for s in Sm[-3:]]
    if exponent is None:
        r = (b - a) / (c - b); return (c + (c - b) / (r - 1)).reshape(2, 2), Sm, np.log(np.abs(r)) / np.log(Ms[-1] / Ms[-2])
    r = (Ms[-1] / Ms[-2])**exponent; return (c + (c - b) / (r - 1)).reshape(2, 2), Sm, exponent


if __name__ == '__main__':
    import time
    print('edge exponent of a right-angled dielectric wedge: eps=2.5', edge_exponent_dielectric(2.5)[0], ' eps=4', edge_exponent_dielectric(4.)[0], ' eps=10', edge_exponent_dielectric(10.)[0], ' eps=1e6', edge_exponent_dielectric(1e6)[0], '(PEC limit 2/3)')
    k0 = 1.5 * np.pi
    # test 1: eps = 1 -> S11 = 0, S21 = exp(-j b (2L + l))
    d = dict(family='D', length=.4, z2=.2, eps_r=1.0000001, L=1.4); S = solve(d, k0, 60); b = np.sqrt(k0**2 - np.pi**2); print('eps=1 test |S11|', abs(S[0, 0]), '|S21-exp|', abs(S[1, 0] - np.exp(-1j * b * (2 * 1.4 + .4))))
    # test 2: block of full height (z2 = b) -> closed form (transmission line): Fabry-Perot
    ep = 4.; d = dict(family='D', length=.4, z2=B_, eps_r=ep, L=1.4); S = solve(d, k0, 60); b2 = np.sqrt(k0**2 * ep - np.pi**2); r = (b - b2) / (b + b2); e = np.exp(-1j * b2 * .4)
    S11 = r * (1 - e * e) / (1 - r * r * e * e); S21 = (1 - r * r) * e / (1 - r * r * e * e); ph = np.exp(-2j * b * 1.4); print('full-height test |S11-closed form|', abs(S[0, 0] - S11 * ph), '|S21-closed form|', abs(S[1, 0] - S21 * ph))
    d = dict(family='D', length=.4, z2=.2, eps_r=4., L=1.4)
    for M in (50, 100, 200, 400, 800):
        t0 = time.time(); S, info = solve(d, k0, M, details=True); print('D M1', M, 'S11 %.7f%+.7fj S21 %.7f%+.7fj' % (S[0, 0].real, S[0, 0].imag, S[1, 0].real, S[1, 0].imag), 'power', abs(S[0, 0])**2 + abs(S[1, 0])**2, 'min|kappa|/k0^2 %.3g' % info['min_kappa_k0'], round(time.time() - t0, 1), flush=True)
