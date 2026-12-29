"""Periodic electronic energies for a D pair, through the united-atom limit."""

import numpy as np

from . import qe

RADII = (
    0.0,
    1e-8,
    1e-5,
    0.001,
    0.01,
    0.025,
    0.05,
    0.075,
    0.10,
    0.125,
    0.15,
    0.175,
    0.20,
    0.25,
    0.30,
    0.35,
    0.40,
)

# Radial and Lebedev points per host, spectator hydrogen and active center.
BASE_GRID = ((36, 194), (24, 110), (60, 302))
FINE_GRID = ((50, 302), (34, 194), (78, 434))
# Multiples of PySCF's 56-point AO blocks preserve the evaluation boundaries.
_AO_BLOCK = 96 * 56


def _shells(spec, ratio):
    return [[ell, [float(q), 1.0]] for ell, n, start in spec for q in start * ratio ** np.arange(n)]


def setup(task, *, extension=None):
    """Fixed basis and host pseudopotentials for a constrained periodic path."""
    from pyscf.pbc import df, gto

    name, c, s, pair, multiplicity = task
    a = c.atoms
    i, j = pair
    center = (a.positions[i] + a.positions[j]) / 2
    vec = a.positions[j] - a.positions[i]
    axis = vec / np.linalg.norm(vec)
    # He is a bare Z=2 basis center. Only spectators use GTH pseudopotentials.
    atoms = [(x.symbol, x.position) for x in a if x.index not in pair] + [("He", center)]
    host = atoms[0][0]
    metal = []
    for shell in gto.basis.load("gth-dzvp-molopt-sr", host):
        if shell[0] < 3:
            metal.append([shell[0], *[p for p in shell[1:] if p[0] > 0.07]])
    active = _shells([(0, 11, 0.20), (1, 2, 0.40), (2, 5, 0.6)], 3.35)
    if extension == "basis":
        active += _shells([(4, 2, 2.0)], 4.0)
    elif extension == "radial":
        active += _shells([(0, 7, 0.36), (1, 4, 0.73), (2, 5, 1.1), (3, 3, 1.6)], 3.35)
    elif extension is not None:
        raise ValueError("unknown midpoint basis extension")
    basis = {host: metal, "H": "gth-szv-molopt-sr", "He": active}
    pseudo = {host: "gth-pbe", "H": "gth-pbe"}
    cell = gto.M(
        a=a.cell.array,
        atom=atoms,
        basis=basis,
        pseudo=pseudo,
        unit="A",
        precision=1e-7,
        verbose=0,
        ke_cutoff=70,
        max_memory=2200,
        spin=len(a) % 2,
    )
    if cell.nelectron != sum(qe.ELECTRONS[x.symbol] for x in a):
        raise ValueError("Unexpected GTH electron count")
    aux = {
        host: _shells([(0, 8, 0.21), (1, 6, 0.23), (2, 5, 0.26), (3, 3, 0.36), (4, 2, 0.55)], 2.9),
        "H": _shells([(0, 6, 0.22), (1, 3, 0.3), (2, 2, 0.4)], 3.2),
        "He": _shells([(0, 15, 0.20), (1, 6, 0.35), (2, 9, 0.28), (3, 4, 0.6), (4, 6, 0.7)], 2.65),
    }
    fit = df.GDF(cell)
    fit.auxbasis = aux
    fit.mesh = cell.cutoff_to_mesh(15.0)
    return cell, axis, fit


def _fitted(fit):
    fit.build(j_only=True)
    blocks = []
    for chunk, imag, sign in fit.sr_loop():
        if sign != 1 or np.any(imag):
            raise ArithmeticError("expected real positive-metric 3D Gamma-point factors")
        blocks.append(chunk)
    return np.vstack(blocks)


def sources(cell, coords):
    """Unit charges without moving any orbital basis functions.

    The symbol bypasses spectator hydrogen pseudopotentials. The physical
    charges in _atm are all +1, and no basis shell is assigned to a source.
    """
    from pyscf import gto as molgto

    src = cell.copy(deep=False)
    src._atom = [("He", c) for c in coords]
    src._atm = np.tile(cell._atm[-1], (len(coords), 1))
    src._atm[:, molgto.CHARGE_OF] = 1
    src._atm[:, molgto.PTR_COORD] = len(cell._env) + 3 * np.arange(len(coords))
    src._env = np.r_[cell._env, coords.ravel()]
    return src


def changes(cell, axis, radii):
    """Matrices for separating the bare double charge into two unit charges.

    Use short-range analytic integrals and the reciprocal-space long range
    of the same Coulomb operator. The source difference has zero total
    charge, so its G=0 constant vanishes. PySCF 2.15.0 internal interfaces
    are checked against explicit two-source matrices in reference_check.
    """
    from pyscf import lib
    from pyscf.pbc import tools
    from pyscf.pbc.df import aft, rsdf_builder

    builder = rsdf_builder._RSNucBuilder(cell)
    builder.fft_dd_block = False
    builder.build(omega=0.32)
    c = cell.atom_coords()[-1]
    dr = np.asarray(radii)[:, None] * axis[None, :] / lib.param.BOHR / 2
    pos = np.vstack([c, c - dr, c + dr])
    src = sources(cell, pos)
    aux = aft._fake_nuc(src, with_pseudo=False)
    n = len(dr)
    vals = builder.gen_int3c_kernel("int3c2e", "s2", None, j_only=True, auxcell=aux)()[0][0]
    # In the electron Hamiltonian the initial attraction carries a minus sign.
    sr = 2 * vals[:, 0] - vals[:, 1 : n + 1].T - vals[:, n + 1 :].T
    g, base, w = cell.get_Gv_weights(builder.mesh)
    gx = lib.cartesian_prod([np.arange(len(v)) for v in base])
    # 2 - 2 cos(G · dr) avoids cancellation near coalescence.
    field = (
        (4 * np.sin(dr @ g.T / 2) ** 2 * np.exp(-1j * c @ g.T))
        * w
        * tools.get_coulG(cell, mesh=builder.mesh, Gv=g, omega=builder.omega)
    )
    ker = builder.supmol_ft.gen_ft_kernel("s2", return_complex=False, kpts=builder.kpts)
    for lo in range(0, len(g), 384):
        s = slice(lo, lo + 384)
        a, b = ker(g[s], gx[s], base, np.zeros(3))[:, 0]
        sr += field[:, s].real @ a + field[:, s].imag @ b
    return lib.unpack_tril(sr)


def split(cell, axis, r):
    from pyscf import lib

    delta = r * axis / (2 * lib.param.BOHR)
    coord = cell.atom_coords()[-1]
    add = sources(cell, np.array([coord + delta, coord - delta]))
    add._atm = np.vstack([cell._atm, add._atm])
    # Turn the fixed midpoint into a ghost with its original basis.
    add._atm[-3, 0] = 0
    add._atom = cell._atom + [("He", coord + delta), ("He", coord - delta)]
    return add


def hamiltonians(cell, axis, fit, radii=RADII):
    ovlp = cell.pbc_intor("int1e_ovlp", hermi=1, kpts=np.zeros(3))
    t = cell.pbc_intor("int1e_kin", hermi=1, kpts=np.zeros(3))
    h = t + fit.get_pp(np.zeros(3))
    dh = changes(cell, axis, radii)
    return ovlp, h, dh


def ion_energy(cell, axis, r):
    """Periodic Ewald energy, excluding only the central pair's 1/r in atomic units."""
    from pyscf import lib
    from scipy.special import erf, erfc

    if not np.isfinite(r) or r < 0:
        raise ValueError("expected a finite nonnegative D-D separation")
    eta, cut = cell.get_ewald_params(precision=1e-12)
    L = cell.get_lattice_Ls(rcut=cut)
    x = cell.atom_coords()
    rad = r / lib.param.BOHR
    p = axis * rad / 2
    x = np.vstack([x[:-1], x[-1] - p, x[-1] + p])
    z = np.r_[cell.atom_charges()[:-1], 1.0, 1.0]
    d = np.linalg.norm(L[:, None, None, :] + x[None, :, None, :] - x[None, None, :, :], axis=-1)
    # Remove the diagonal and the two copies of the central pair before division.
    i0 = np.argmin(np.linalg.norm(L, axis=1))
    np.fill_diagonal(d[i0], np.inf)
    d[i0, -2, -1] = d[i0, -1, -2] = np.inf
    real = 0.5 * np.einsum("i,j,Lij->", z, z, erfc(eta * d) / d)
    real -= erf(eta * rad) / rad if rad else 2 * eta / np.sqrt(np.pi)
    g = cell.get_Gv(mesh=cell.cutoff_to_mesh(2 * eta**2 * 42))[1:]
    g2 = np.einsum("ij,ij->i", g, g)
    rho = z @ np.exp(-1j * x @ g.T)
    reciprocal = 2 * np.pi / cell.vol * np.sum(abs(rho) ** 2 * np.exp(-g2 / (4 * eta**2)) / g2)
    return (
        real
        + reciprocal
        - eta / np.sqrt(np.pi) * (z @ z)
        - np.pi * z.sum() ** 2 / (2 * eta**2 * cell.vol)
    )


def _fill(e, n, kbt):
    from scipy.optimize import brentq
    from scipy.special import expit, xlogy

    # A half-filled orbital is permitted for the odd electron count of PdD075.
    mid = int(n // 2)

    def occ(mu):
        return expit((mu - e) / kbt)

    mu = brentq(
        lambda m: 2 * occ(m).sum() - n, e[mid - 1] - 60 * kbt, e[mid] + 60 * kbt, xtol=1e-14
    )
    p = occ(mu)
    entropy = -2 * (xlogy(p, p) + xlogy(1 - p, 1 - p)).sum()
    return 2 * p, entropy, mu


def _real_ao(cell, coords, kpoint):
    from pyscf.pbc import dft

    ao = dft.numint.eval_ao(cell, coords, deriv=1, kpt=kpoint)
    if np.iscomplexobj(ao):
        if np.max(np.abs(ao.imag)) > 1e-8:
            raise ArithmeticError("non-real orbitals")
        return ao.real.copy()
    return ao


class Electronic:
    """Spin-restricted finite-temperature PBE with a single real Bloch point.

    The periodic Coulomb factors and real-space orbital values are cached
    along one path. All occupations, densities and fields are recomputed.
    """

    def __init__(self, cell, overlap, factors, *, fine=False, kpoint=None, quadrature=None):
        from pyscf.dft import numint
        from pyscf.pbc import dft

        self.cell = cell
        self.n = cell.nelectron
        self.kbt = 0.2 / qe.HA_EV
        self.j = factors
        s, u = np.linalg.eigh(overlap)
        self.min_overlap = s[0]
        if self.min_overlap <= 1e-7:
            raise ArithmeticError("near-dependent periodic basis")
        self.x = u / np.sqrt(s)
        self.lower = np.tril_indices(len(s))
        self.weights = np.where(self.lower[0] == self.lower[1], 1.0, 2.0)
        kpt = np.zeros(3) if kpoint is None else kpoint
        tiled = quadrature is not None and np.array_equal(kpt, np.zeros(3))
        grid_cell = cell
        if tiled:
            # PySCF partitions its image-by-point Becke weights using this
            # target, subject to keeping the points of a single atom together.
            grid_cell = cell.copy(deep=False)
            grid_cell.max_memory = min(cell.max_memory, 128)
        grids = dft.gen_grid.BeckeGrids(grid_cell)
        host = cell.atom_symbol(0)
        if quadrature is None:
            quadrature = FINE_GRID if fine else BASE_GRID
        grids.atom_grid = dict(zip((host, "H", "He"), quadrature, strict=True))
        grids.prune = None
        grids.build()
        if np.min(grids.weights) < -1e-17:
            raise ValueError("choose a positive-weight angular rule")
        keep = grids.weights > 1e-17
        self.w = np.ascontiguousarray(grids.weights[keep])
        self.grids = grids
        coords = grids.coords[keep]
        if tiled:
            # Match the contiguous orbital axis in AO @ dm. Store both the
            # values and gradients once, without a full complex workspace.
            self.ao = np.empty((4, len(coords), len(s)))
            for start in range(0, len(coords), _AO_BLOCK):
                block = slice(start, start + _AO_BLOCK)
                self.ao[:, block] = _real_ao(cell, coords[block], kpt)
        else:
            self.ao = _real_ao(cell, coords, kpt)
        self.ni = numint.NumInt()

    def field(self, dm):
        """Return Hartree + PBE matrix, energies, quadrature count."""
        from pyscf import lib
        from pyscf.dft import numint

        # Density fitting stores each symmetric product only once.
        packed = dm[self.lower] * self.weights
        density = self.j @ packed
        vj = lib.unpack_tril(self.j.T @ density)
        rho = np.einsum("ani,ni->an", self.ao, self.ao[0] @ dm)
        rho[1:] *= 2
        eps, v = self.ni.eval_xc_eff("PBE", rho, deriv=1, xctype="GGA")[:2]
        # The gradient hits both orbitals. Symmetrize after weighting.
        v[0] *= 0.5
        xc = self.ao[0].T @ numint._scale_ao(self.ao, v * self.w)
        return vj + xc + xc.T, 0.5 * (density @ density), self.w @ (rho[0] * eps), self.w @ rho[0]

    def solve(self, h, guess=None, *, tol=3.0e-7, verbose=False):
        from scipy.linalg import eigh

        # Solve in the orthonormal basis. DIIS extrapolates the potential
        # using the full field residual, including the occupation response.
        x = self.x
        v = np.zeros_like(h) if guess is None else guess.copy()
        history = []
        for it in range(100):
            e, c = eigh(x.T @ (h + v) @ x, driver="evd", check_finite=False)
            num, entropy, mu = _fill(e, self.n, self.kbt)
            coeff = x @ c
            dm = (coeff * num) @ coeff.T
            new, j, xc, ngrid = self.field(dm)
            one = np.einsum("ij,ji->", dm, h)
            energy = one + j + xc - self.kbt * entropy
            diff = new - v
            err = (x.T @ diff @ x).ravel()
            norm = np.linalg.norm(err)
            if verbose:
                print(it, energy, norm, ngrid, flush=True)
            if norm < tol:
                if not np.isfinite(energy) or abs(num.sum() - self.n) > 1.0e-8:
                    raise ArithmeticError("bad occupation or free energy")
                return dict(
                    electronic_free_ha=energy,
                    one_body_ha=one,
                    hartree_ha=j,
                    xc_ha=xc,
                    entropy_kb=entropy,
                    mu_ha=mu,
                    electrons=num.sum(),
                    quadrature_e=ngrid,
                    iterations=it + 1,
                    residual_ha=norm,
                ), new
            mix = 0.34 if it < 45 else 0.15
            if it in [45, 75]:
                history = []
            history.append((err, v + mix * diff))
            history = history[-10:]
            residuals = np.array([a for a, b in history])
            gram = residuals @ residuals.T
            gram += 1.0e-13 * max(1.0e-20, gram.trace()) * np.eye(len(history))
            weights = np.linalg.solve(gram, np.ones(len(history)))
            weights /= weights.sum()
            v = sum(w * b for w, (a, b) in zip(weights, history, strict=True))
        raise ArithmeticError(f"SCF unconverged: {norm:g}")


def path(
    task,
    matrices,
    factors,
    *,
    radii=RADII,
    extension=None,
    fine=False,
    progress=None,
    corner=False,
    quadrature=None,
    seeds=None,
    fields=None,
):
    """Solve a path, optionally continuing the SCF fields between quadratures.

    seeds and fields map physical separation to a converged Hartree + XC matrix.
    A previous grid supplies initial guesses only. Rebuild every electronic field
    and enforce the original convergence test on the requested quadrature.
    """
    import pyscf
    from pyscf import lib
    from pyscf.dft import libxc

    name, c, strain, pair, multiplicity = task
    cell, axis, fit = setup(task, extension=extension)
    overlap, h, delta = matrices
    kpt = cell.get_abs_kpts(np.full(3, 0.5)) if corner else None
    el = Electronic(cell, overlap, factors, fine=fine, kpoint=kpt, quadrature=quadrature)
    if progress:
        progress("orbitals", len(el.w), el.min_overlap)
    points = []
    guess = None
    correction = 0.0
    for r, dv in zip(radii, delta, strict=True):
        old = None if seeds is None else seeds.get(r)
        if old is None:
            row, guess = el.solve(h + dv, guess)
        else:
            # The effect of changing the integration rule varies smoothly
            # along the path. Transfer its latest value to the next knot.
            try:
                row, guess = el.solve(h + dv, old + correction)
            except ArithmeticError:
                row, guess = el.solve(h + dv, guess)
            correction = guess - old
        if fields is not None:
            fields[r] = guess
        ion = ion_energy(cell, axis, r)
        finite = row["electronic_free_ha"] + ion
        points.append(dict(r_a=r, finite_ha=finite, regular_ion_ha=ion, **row))
        if progress:
            progress(
                r,
                row["iterations"],
                round((finite - points[0]["finite_ha"]) * qe.HA_EV, 6),
                row["quadrature_e"],
            )
    return dict(
        material=c.name,
        strain=strain,
        pair=list(pair),
        multiplicity=multiplicity,
        reference_a=c.atoms.get_distance(*pair),
        pyscf=pyscf.__version__,
        libxc=libxc.__version__,
        bohr_a=lib.param.BOHR,
        temperature_ev=0.2,
        xc="PBE",
        grid_size=len(el.w),
        kpoint="corner" if corner else "Gamma",
        extended=extension is not None,
        fine=fine,
        nao=cell.nao,
        fit_rank=factors.shape[0],
        min_overlap=el.min_overlap,
        points=points,
    )


def corner_control(task, progress=None):
    """Repeat three knots at the zone corner with separate nuclear integrals for each."""
    from pyscf.pbc import df

    cell, axis, fit = setup(task)
    kpt = cell.get_abs_kpts(np.full(3, 0.5))
    fit.kpts = kpt[None, :]
    fit.build(j_only=True)
    blocks = []
    for a, b, sign in fit.sr_loop((kpt, kpt)):
        if sign != 1 or np.max(abs(b)) > 1e-7:
            raise ArithmeticError("non-real density fitting tensor")
        blocks.append(a)
    if progress:
        progress("corner fit", len(blocks))
    ov = cell.pbc_intor("int1e_ovlp", hermi=1, kpts=kpt)
    kin = cell.pbc_intor("int1e_kin", hermi=1, kpts=kpt)
    radii = (0.0, 0.1, 0.2)
    mats = []
    for r in radii:
        source = cell if r == 0.0 else split(cell, axis, r)
        h = kin + df.GDF(source).get_pp(kpt)
        if max(np.max(abs(h.imag)), np.max(abs(ov.imag))) > 1.0e-6:
            raise ArithmeticError("zone corner should be real")
        mats.append(h.real.copy())
        if progress:
            progress("corner Hamiltonian", r)
    matrices = (ov.real, mats[0], np.array(mats) - mats[0])
    return path(task, matrices, np.vstack(blocks), radii=radii, corner=True, progress=progress)


REVERSE_RADII = (0.2, 0.1875, 0.1625, 0.1375, 0.1125, 0.0875, 0.0625, 0.0375, 0.0175, 0.0055, 0.0)
CONTROL_RADII = (0.0, 0.001, 0.01, 0.05, 0.10, 0.15, 0.20, 0.30, 0.40)


def reference_check(task, matrices, factors, *, r=0.20):
    """Use two explicit sources and native PySCF operators at the matching point."""
    from pyscf import lib
    from pyscf.pbc import df, dft
    from scipy.linalg import eigh

    cell, axis, fit = setup(task)
    overlap, h, dh = matrices
    kpt = np.zeros(3)
    separated = split(cell, axis, r)
    nn = separated.ewald() - lib.param.BOHR / r
    native = cell.pbc_intor("int1e_kin", hermi=1, kpts=kpt) + df.GDF(separated).get_pp(kpt)
    fast = h + dh[RADII.index(r)]
    model = Electronic(cell, overlap, factors)
    row, v = model.solve(fast)
    e, c = eigh(model.x.T @ (native + v) @ model.x, driver="evd")
    occ, s, mu = _fill(e, cell.nelectron, model.kbt)
    coeff = model.x @ c
    dm = (coeff * occ) @ coeff.T
    veff, ej, exc, n = model.field(dm)
    # Native XC operator integrates on the same cell and Becke prescription.
    ne, exc_ref, vxc = dft.numint.NumInt().nr_rks(cell, model.grids, "PBE", dm)
    # Unpack the full 3-index tensor for a separate direct contraction.
    raw = lib.unpack_tril(factors)
    projection = np.einsum("pij,ij->p", raw, dm)
    jmat = np.einsum("p,pij->ij", projection, raw)
    total = np.sum(dm * (native + jmat * 0.5)) + exc_ref - s * model.kbt + nn
    return dict(
        material=task[1].name,
        strain=task[2],
        pair=list(task[3]),
        r_a=r,
        max_hamiltonian_difference_ha=float(abs(fast - native).max()),
        max_veff_difference_ha=float(abs(veff - jmat - vxc).max()),
        ewald_difference_ha=nn - ion_energy(cell, axis, r),
        xc_difference_ha=exc - exc_ref,
        quadrature_difference_e=n - ne,
        native_finite_ha=total,
        batched_finite_ha=row["electronic_free_ha"] + ion_energy(cell, axis, r),
    )


def _produce(args):
    from pathlib import Path

    from threadpoolctl import threadpool_limits

    from . import study

    task, mode, out = args
    name = task[0]
    if mode == "periodic":
        dest = Path(out) / "periodic" / (name + ".json")
    elif mode == "native":
        dest = Path(out) / "checks" / "native.json"
    else:
        dest = Path(out) / "checks" / (mode + "-" + name + ".json")
    with threadpool_limits(limits=1):
        if mode == "corner":
            data = corner_control(task)
        else:
            extension = mode if mode in ("basis", "radial") else None
            radii = RADII if mode in ("periodic", "native") else CONTROL_RADII
            cell, axis, fit = setup(task, extension=extension)
            if mode == "reverse":
                radii = REVERSE_RADII
            factors = _fitted(fit)
            matrices = hamiltonians(cell, axis, fit, radii)
            if mode == "native":
                data = reference_check(task, matrices, factors)
            else:
                data = path(
                    task, matrices, factors, radii=radii, extension=extension, fine=mode == "grid"
                )
    dest.parent.mkdir(parents=True, exist_ok=True)
    temp = dest.with_suffix(".tmp")
    study.save_json(temp, data)
    temp.replace(dest)
    return str(dest)


def selections(mode):
    """Produce names for the 39 primary geometries and independent numerical controls."""
    from . import approach

    for t in approach.paths():
        name, c, strain, *_ = t
        if mode == "periodic" or (
            strain == 0
            and (
                (mode in ("grid", "basis", "radial", "reverse") and c.name in ("TiD2", "PdD075"))
                or (mode == "native" and c.name == "PdD075")
                or (mode == "corner" and c.name == "PdD")
            )
        ):
            yield t


def main(argv=None):
    import argparse
    from concurrent.futures import ProcessPoolExecutor, as_completed
    from pathlib import Path

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument(
        "--mode",
        choices=("periodic", "grid", "basis", "radial", "corner", "native", "reverse"),
        default="periodic",
    )
    parser.add_argument("--name", help="exact geometry name from --list")
    parser.add_argument(
        "--list", action="store_true", help="show the selected paths without running DFT"
    )
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args(argv)
    jobs = [
        (t, args.mode, args.out)
        for t in selections(args.mode)
        if args.name is None or args.name == t[0]
    ]
    if not jobs or args.jobs < 1:
        parser.error("select an existing geometry and at least one worker")
    if args.list:
        for task, _, _ in jobs:
            print(task[0])
    elif args.jobs == 1:
        for task in jobs:
            print(_produce(task), flush=True)
    else:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            for result in as_completed(pool.submit(_produce, j) for j in jobs):
                print(result.result(), flush=True)


if __name__ == "__main__":
    main()
