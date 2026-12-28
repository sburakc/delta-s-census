"""Driver for EMerge 3.0.10 (open-source finite element program, not written by the author of the article).

Builds the EMerge model of a census structure (families P, K, R, D; units a = 1 m, b = 0.45 m, propagation along x,
TE10: E_z = sin(pi y)), runs EMerge's OWN adaptive refinement (Simulation.adaptive_mesh_refinement) and writes the
complex 2x2 S-matrix, the numbers of tetrahedra and unknowns, the time and the memory of EVERY pass to a JSON-lines file.

The source code of EMerge is NOT changed. Two run-time wrappers are attached to the objects of this process only:
  (1) sim.mw._run_adaptive_mesh  -> S and counts are written at the end of every pass (the refinement is not touched),
  (2) sim.mw.solveroutine.solve  -> solver name, number of free unknowns, solve time, optionally the residual.

Units: EMerge uses SI. a = 1 m, f = k0 c/(2 pi), c = 299792458. Air eps_r = 1.
Ports: bc.RectangularWaveguide (analytic TE10, single-mode Robin condition, gamma = j beta10) at the port planes of
code/fem/fem_adaptive.port_planes. S definition of EMerge: S_ij = int (E - delta_ij e_j).e_i^* / int e_i.e_i^* in the
port plane, the same as in our code. Time convention exp(+j w t); align_modes(ZAX) on both ports (the only change).

Recording mode (recording=True) switches off two things, neither of which changes the refinement:
  - the stopping threshold: convergence = 0, large max_steps (the adaptation does not stop early),
  - the S 'capping' post-processing: settings.mw_cap_sp_col / mw_cap_sp_single = False (raw S is written).
    The default capping can be applied afterwards with cap() exactly.
Default mode (recording=False): adaptive_mesh_refinement() is called without arguments (convergence 0.02, max_steps 6, ...).

Tested with EMerge 3.0.10 from PyPI (see requirements-emerge.txt) on macOS; 2 threads per run.
Usage: python emerge_driver.py P01 out.jsonl     (census structure, budget 250 000 unknowns, recording mode)
"""
import json
import os
import resource
import sys
import time

os.environ.setdefault('EMERGE_STD_LOGLEVEL', 'WARNING')
os.environ.setdefault('EMERGE_FILE_LOGLEVEL', 'WARNING')
import numpy as np   # noqa: E402

A_ = 1.0; B_ = 0.45; C0 = 299792458.0
DATA = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data'))


def peak_memory_gb():
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return r / 2**30 if sys.platform == 'darwin' else r / 2**20


def peak_footprint_gb():
    """macOS physical footprint (includes Metal memory shared with the GPU), largest value over the lifetime of the process;
    proc_pid_rusage(RUSAGE_INFO_V4), field lifetime_max_phys_footprint. -1 on other systems or on error."""
    try:
        import ctypes
        lib = ctypes.CDLL('/usr/lib/libproc.dylib'); buf = (ctypes.c_uint64 * 64)()
        if lib.proc_pid_rusage(os.getpid(), 4, ctypes.byref(buf)) != 0: return -1.0
        return buf[2 + 28] / 2**30
    except Exception:
        return -1.0


def port_planes(d):
    """port planes (x1, x2); same rule as fem_adaptive.port_planes"""
    a = d['family']; L = d['L']
    if a == 'P': return (-L, L)
    if a == 'K': t = d['thickness']; return (-t / 2 - L, t / 2 + L)
    if a == 'R':
        t = d['thickness']; s = d['spacing']
        xs = [-s / 2 - t, -s / 2, s / 2, s / 2 + t] if t > 0 else [-s / 2, s / 2]
        return (xs[0] - L, xs[-1] + L)
    if a == 'D': l = d['length']; return (-l / 2 - L, l / 2 + L)
    if a == 'F':   # filter: sheets of zero thickness, cavity lengths between them
        s = sum(d['cavity_lengths']); return (-s / 2 - L, s / 2 + L)
    raise ValueError(a)


def cap(S):
    """EMerge's default S post-processing (mw_cap_sp_col, mw_cap_sp_single = True): if the power of a column exceeds one, the column
    is divided by its POWER (not by its square root); then every entry with |S_ij| > 1 is divided by its magnitude."""
    S = np.array(S, complex).copy(); N = S.shape[1]
    for j in range(N): S[:, j] = S[:, j] / max(1.0, np.sum(np.abs(S[:, j]) ** 2))
    for i in range(N):
        for j in range(N): S[i, j] = S[i, j] / max(1.0, abs(S[i, j]))
    return S


class Stop(Exception):
    pass


def build(d, kk, name='structure', resolution=None, order=None, port_shift=0.0, gmsh_options=None, edge_size=None, edge_growth=2.0):
    """builds the EMerge model and the initial mesh (default settings: resolution 0.33 wavelength, mixed second order).
    port_shift > 0: port planes moved outwards (sensitivity test only). edge_size: ONLY for accuracy tests (not the default):
    initial mesh size on the singular edges. Returns (sim, info)."""
    import gmsh, emerge as em
    from emerge._emerge.selection import FaceSelection
    k0 = kk * np.pi; f = k0 * C0 / (2 * np.pi); a = d['family']
    x1, x2 = port_planes(d); x1 -= port_shift; x2 += port_shift
    sim = em.Simulation('em_' + name, loglevel=os.environ.get('EM_LOG', 'WARNING'))
    Box = em.geo.Box; Plate = em.geo.Plate; box = lambda xa, xb, y1=0., y2=A_, z1=0., z2=B_, **kw: Box(xb - xa, y2 - y1, z2 - z1, (xa, y1, z1), **kw)
    sheets = []   # (x, window): metal sheets of zero thickness
    if a == 'P': sheets = [(0.0, d['window'])]
    elif a == 'R' and d['thickness'] == 0: sheets = [(-d['spacing'] / 2, d['windows'][0]), (d['spacing'] / 2, d['windows'][1])]
    elif a == 'F':
        xl = [-sum(d['cavity_lengths']) / 2]
        for q in d['cavity_lengths']: xl.append(xl[-1] + q)
        sheets = list(zip(xl, d['windows']))
    if sheets:
        xs = [x1] + [p[0] for p in sheets] + [x2]
        for i in range(len(xs) - 1): box(xs[i], xs[i + 1], name=f'air{i}')
        for i, (xp, w) in enumerate(sheets):   # window face: splits the common face into the window and the metal frame
            Plate((xp, w[0], w[2]), (0, w[1] - w[0], 0), (0, 0, w[3] - w[2]), name=f'window{i}')
    elif a == 'K' or a == 'R':
        air = box(x1, x2, name='air')
        if a == 'K': slabs = [(-d['thickness'] / 2, d['thickness'] / 2, d['window'])]
        else: t = d['thickness']; s = d['spacing']; slabs = [(-s / 2 - t, -s / 2, d['windows'][0]), (s / 2, s / 2 + t, d['windows'][1])]
        for xa, xb, w in slabs:   # metal slab = full cross section - window tunnel; air = air - metal (outer faces are PEC by default)
            metal = em.geo.remove(box(xa, xb), box(xa - 0.05, xb + 0.05, w[0], w[1], w[2], w[3]))
            air = em.geo.remove(air, metal)
    elif a == 'D':
        l = d['length']; z1 = d.get('z1', 0.0); z2 = d['z2']
        block = box(-l / 2, l / 2, 0., A_, z1, z2, name='block'); block.set_material(em.Material(er=d['eps_r'], name='diel'))
        air = em.geo.remove(box(x1, x2, name='air'), block, remove_tool=False)
    else: raise ValueError(a)
    sim.commit_geometry()
    if order is not None: sim.mw.set_basis_space(**order)
    if resolution is not None: sim.mw.set_resolution(resolution)
    sim.mw.set_frequency(f)
    if gmsh_options:
        for k_, v_ in gmsh_options.items(): gmsh.option.setNumber(k_, v_)
    # classification of the faces (gmsh entities, centre of mass and bounding box)
    port1 = []; port2 = []; metal_sheet = []; open_ = []
    for dim, tag in gmsh.model.getEntities(2):
        bb = gmsh.model.getBoundingBox(dim, tag)
        if abs(bb[0] - bb[3]) > 1e-6: continue                                    # not in a plane x = const
        x = 0.5 * (bb[0] + bb[3])
        if abs(x - x1) < 1e-6: port1.append(tag); continue
        if abs(x - x2) < 1e-6: port2.append(tag); continue
        for xp, w in sheets:
            if abs(x - xp) < 1e-6:
                win = (abs(bb[1] - w[0]) < 1e-6 and abs(bb[4] - w[1]) < 1e-6 and abs(bb[2] - w[2]) < 1e-6 and abs(bb[5] - w[3]) < 1e-6
                       and abs(gmsh.model.occ.getMass(dim, tag) - (w[1] - w[0]) * (w[3] - w[2])) < 1e-6)
                (open_ if win else metal_sheet).append(tag)
    assert len(port1) == 1 and len(port2) == 1, (port1, port2)
    if edge_size is not None:
        # singular edge curves: window edges (x = const, not along x) or block edges, not the corners of the outer wall
        sing = []
        for dim, tag in gmsh.model.getEntities(1):
            bb = gmsh.model.getBoundingBox(dim, tag); y_in = lambda v: 1e-6 < v < A_ - 1e-6; z_in = lambda v: 1e-6 < v < B_ - 1e-6
            xk = 0.5 * (bb[0] + bb[3])
            if abs(xk - x1) < 1e-6 or abs(xk - x2) < 1e-6: continue
            if a == 'D':
                if abs(bb[0] - bb[3]) < 1e-6 and abs(bb[2] - bb[5]) < 1e-6 and z_in(bb[2]): sing.append(tag)        # along y, upper/lower edge of the block
            else:
                yy = abs(bb[1] - bb[4]) < 1e-6; zz = abs(bb[2] - bb[5]) < 1e-6
                if abs(bb[0] - bb[3]) < 1e-6 and ((zz and z_in(bb[2])) or (yy and y_in(bb[1]))): sing.append(tag)   # window edges (x const)
        mx = sim.mesher.max_size; hs = edge_size; gd = (edge_growth * mx - hs) / (edge_growth - 1)
        dt = gmsh.model.mesh.field.add('Distance'); gmsh.model.mesh.field.setNumbers(dt, 'CurvesList', sing); gmsh.model.mesh.field.setNumber(dt, 'Sampling', int(max(100, 2.0 / hs)))
        th = gmsh.model.mesh.field.add('Threshold'); gmsh.model.mesh.field.setNumber(th, 'InField', dt); gmsh.model.mesh.field.setNumber(th, 'SizeMin', hs)
        gmsh.model.mesh.field.setNumber(th, 'SizeMax', mx); gmsh.model.mesh.field.setNumber(th, 'DistMin', hs); gmsh.model.mesh.field.setNumber(th, 'DistMax', gd)
        sim.mesher.mesh_fields.append(th)
    sim.generate_mesh()
    if sheets:
        assert len(open_) == len(sheets) and len(metal_sheet) >= len(sheets), (open_, metal_sheet)
        area = sum(gmsh.model.occ.getMass(2, t) for t in metal_sheet); expected = sum(A_ * B_ - (w[1] - w[0]) * (w[3] - w[2]) for _, w in sheets)
        assert abs(area - expected) < 1e-6, (area, expected)
        sim.mw.bc.PEC(FaceSelection(metal_sheet))
    p1 = sim.mw.bc.RectangularWaveguide(FaceSelection(port1), 1); p1.align_modes(em.ZAX)
    p2 = sim.mw.bc.RectangularWaveguide(FaceSelection(port2), 2); p2.align_modes(em.ZAX)
    volume = sum(gmsh.model.occ.getMass(3, t) for _, t in gmsh.model.getEntities(3))
    info = dict(id=name, k0a_over_pi=kk, frequency_Hz=f, x1=x1, x2=x2, port_faces=[port1, port2], metal_sheet_faces=metal_sheet, open_faces=open_, volume=volume,
                n_volumes=len(gmsh.model.getEntities(3)), n_geometry_faces=len(gmsh.model.getEntities(2)), p1_dims=list(p1.dims), p2_dims=list(p2.dims),
                port_polarization=[p1._polarization, p2._polarization], resolution=sim.mw.resolution, n_tetrahedra_initial=int(sim.mesh.n_tets), edge_size=edge_size)
    return sim, info


def attach(sim, write, budget=250000, time_limit=None, residual=False, extra=None):
    """attaches the recording wrappers. write(dict): pass record. budget: total unknowns (2 per edge + 2 per face, mixed second order);
    Stop is raised before a mesh above the budget is solved. residual=True: ||b - A x|| / ||b|| on the free unknowns is also written."""
    mw = sim.mw; state = dict(t0=time.time(), solve={}, passes=0)
    orig_solve = mw.solveroutine.solve

    def solve(A, b, solve_ids, *a_, **k_):
        t = time.time(); x, report = orig_solve(A, b, solve_ids, *a_, **k_)
        state['solve'] = dict(solver=str(report.solver), unknowns=int(report.ndof), unknowns_free=int(report.ndof_solve), nnz=int(report.nnz_solve), solver_time_s=round(time.time() - t, 3))
        if residual:
            from scipy.sparse import csc_matrix
            As = csc_matrix(A)[solve_ids, :][:, solve_ids]; bb = b.reshape(b.shape[0], -1)[solve_ids, :]; xx = x[solve_ids, :]
            state['solve']['residual'] = float(np.max(np.linalg.norm(As @ xx - bb, axis=0) / np.linalg.norm(bb, axis=0)))
        return x, report
    mw.solveroutine.solve = solve
    orig_pass = mw._run_adaptive_mesh

    def one_pass(step, sf, *a_, **k_):
        m = sim.mesh; ds_ = mw.dofset.set3d; nd_before = int(ds_.n_edge_dofs) * int(m.n_edges) + int(ds_.n_face_dofs) * int(m.n_tris)   # mixed second order: 2 per edge + 2 per face
        if nd_before > budget or (time_limit is not None and time.time() - state['t0'] > time_limit):
            raise Stop(f'limit: unknowns={nd_before} budget={budget} time_s={time.time() - state["t0"]:.0f}')
        t = time.time(); data, ids = orig_pass(step, sf, *a_, **k_); S = np.array(data.scalar[-1].Sp, complex)
        rec = dict(**{'pass': int(step)}, n_tetrahedra=int(m.n_tets), n_edges=int(m.n_edges), n_triangles=int(m.n_tris), n_nodes=int(m.n_nodes), **state['solve'],
                   S=[[float(z.real), float(z.imag)] for z in S.ravel()], column_power=[float(np.sum(np.abs(S[:, j]) ** 2)) for j in range(2)],
                   pass_time_s=round(time.time() - t, 3), total_time_s=round(time.time() - state['t0'], 2), peak_memory_GB=round(peak_memory_gb(), 3), peak_footprint_GB=round(peak_footprint_gb(), 3))
        if extra: rec.update(extra(sim, data))
        state['passes'] = step; write(rec)
        return data, ids
    mw._run_adaptive_mesh = one_pass
    return state


def adapt(d, kk, out, name='structure', recording=True, budget=250000, time_limit=None, max_steps=60, nthreads=None, residual=False, solver=None, amr=None, **build_kw):
    """builds the model, runs EMerge's adaptation and APPENDS the passes to out (JSON lines). Returns the list of pass records.
    recording=True : convergence = 0, max_steps = max_steps, S capping off (raw S). Other refinement settings are the defaults.
    recording=False: default call adaptive_mesh_refinement() (convergence 0.02, min_refined_passes 1, growth 0.3, max_steps 6).
    solver: None = EMerge's own choice; 'cpu' = SPARTA double precision CPU; 'superlu' / 'aasds' / 'umfpack'.
    amr: extra keyword arguments for adaptive_mesh_refinement (sensitivity tests only)."""
    import emerge as em
    if nthreads: em.set_threads(int(nthreads))
    sim, info = build(d, kk, name, **build_kw)
    if recording: sim.settings.mw_cap_sp_col = False; sim.settings.mw_cap_sp_single = False
    if solver == 'cpu': sim.set_solver(em.solvers.Sparta).set_options('CPU')
    elif solver == 'superlu': sim.set_solver(em.SolverSuperLU)
    elif solver == 'umfpack': sim.set_solver(em.SolverUMFPACK)
    elif solver == 'aasds': sim.set_solver(em.solvers.AASDS)
    R = []; f_ = open(out, 'a')

    def write(k):
        k = dict(id=name, **k); R.append(k); f_.write(json.dumps(k) + '\n'); f_.flush()
    f_.write(json.dumps(dict(info, is_header=True, recording_mode=recording, geometry=d, solver=solver, nthreads=nthreads, amr=amr, setup_kwargs={k: v for k, v in build_kw.items()},
                             timestamp=time.strftime('%Y-%m-%d %H:%M:%S'))) + '\n'); f_.flush()
    state = attach(sim, write, budget=budget, time_limit=time_limit, residual=residual)
    kw = dict(amr or {})
    if recording: kw.update(convergence=0.0, max_steps=max_steps)
    try:
        sim.adaptive_mesh_refinement(**kw); end = 'adaptation ended by itself'
    except Stop as e:
        end = str(e)
    f_.write(json.dumps(dict(id=name, end=end, number_of_passes=len(R), total_time_s=round(time.time() - state['t0'], 1), peak_memory_GB=round(peak_memory_gb(), 3), peak_footprint_GB=round(peak_footprint_gb(), 3))) + '\n'); f_.close()
    return R


if __name__ == '__main__':
    # census structure: python emerge_driver.py P01 out.jsonl [budget]
    name, out = sys.argv[1], sys.argv[2]; budget = int(sys.argv[3]) if len(sys.argv) > 3 else 250000
    S = json.load(open(os.path.join(DATA, 'census', 'structures.json')))
    y = next(s for fam in S.values() for s in fam['structures'] if s['id'] == name)
    R = adapt(y['geometry'], y['k0a_over_pi'], out, name=name, recording=True, budget=budget, nthreads=2)
    print(name, 'passes', len(R), 'unknowns', R[-1]['unknowns'], flush=True)
