"""Reuse the exterior quantum trajectories across coupled nuclear calculations."""

import argparse
import hashlib
import json
import math
from dataclasses import asdict, dataclass
from functools import lru_cache, partial
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np
import scipy
from threadpoolctl import threadpool_limits

from . import coupled, dynamics, exterior, inner, nonlinear, nuclear, pair, study, tensor_replay

RADIUS = 40.0
FIELDS = tensor_replay.WORK_FIELDS


@lru_cache(maxsize=1)
def _version():
    """Invalidate cached trajectories when their calculation or units change."""
    h = hashlib.sha256(f"1:{np.__version__}:{scipy.__version__}".encode())
    for module in (inner, nonlinear, pair, exterior, dynamics, nuclear, study):
        h.update(Path(module.__file__).read_bytes())
    return h.hexdigest()


def _key(record, variant, mesh):
    identity = (_version(), record, variant, asdict(mesh), asdict(study.Plan()), RADIUS, FIELDS)
    data = json.dumps(identity, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(data.encode()).hexdigest()


@dataclass
class Trajectory:
    """All nuclear-independent inputs required for one mesh and potential."""

    energies_ev: np.ndarray
    transfer: np.ndarray
    norm_error: float
    match_min: float
    density: np.ndarray
    work: np.ndarray
    radius = RADIUS

    def observe(self, phase):
        i = study.Plan().phases_deg.index(phase)
        return self.density[i], dict(zip(FIELDS, self.work[i].tolist(), strict=True))

    def validate(self, mesh):
        plan = study.Plan()
        n = mesh.levels
        m = len(plan.phases_deg)
        for x, shape, dt in (
            (self.energies_ev, (n,), np.float64),
            (self.transfer, (3, n), np.float64),
            (self.density, (m, n, n), np.complex128),
            (self.work, (m, len(FIELDS)), np.float64),
        ):
            if x.shape != shape or x.dtype != dt or not np.isfinite(x).all():
                raise ValueError("invalid trajectory arrays")
        if not (
            np.all(np.diff(self.energies_ev) > 0)
            and 0 <= self.norm_error <= 1e-6
            and 1e-7 <= self.match_min <= 1
        ):
            raise ValueError("invalid spectrum")
        gap = self.energies_ev[1] - self.energies_ev[0]
        steps = mesh.steps_for_gap(gap)
        for phase in plan.phases_deg:
            drive = nuclear._drive(plan, steps, phase)
            d, info = self.observe(phase)
            cycles = 2 * drive.cycles + drive.gap + drive.ringdown
            duration = cycles * 2 * math.pi * dynamics.HBAR / ((1 + drive.detuning) * gap)
            t = duration * 1e-15
            if not (
                math.isclose(info["duration_fs"], duration, rel_tol=1e-12)
                and info["positive_work_ev"] >= info["net_work_ev"] > 0
                and abs(np.trace(d) / t - 1) < 1e-9
                and np.max(abs(d - d.conj().T)) < 1e-10 * t
                and np.linalg.eigvalsh(d)[0] >= -1e-10 * t
            ):
                raise ValueError("invalid duration, work or integrated density")
        return self

    def save(self, path):
        path.parent.mkdir(parents=True, exist_ok=True)
        with NamedTemporaryFile(dir=path.parent, delete=False) as f:
            tmp = Path(f.name)
            try:
                np.savez(
                    f,
                    key=path.stem,
                    energies_ev=self.energies_ev,
                    transfer=self.transfer,
                    norm_error=self.norm_error,
                    match_min=self.match_min,
                    density=self.density,
                    work=self.work,
                )
            except BaseException:
                tmp.unlink()
                raise
        tmp.replace(path)

    @classmethod
    def load(cls, path, mesh):
        with np.load(path, allow_pickle=False) as f:
            if f["key"].item() != path.stem:
                raise ValueError("trajectory fingerprint mismatch")
            return cls(
                f["energies_ev"],
                f["transfer"],
                float(f["norm_error"].item()),
                float(f["match_min"].item()),
                f["density"],
                f["work"],
            ).validate(mesh)


def _calculate(record, variant, mesh):
    surface = inner.Surface(record, variant)
    spectrum, norm, match = nonlinear.spectrum(surface, mesh)
    transfer = np.array(exterior.transport(spectrum, surface, RADIUS))
    energies = spectrum.energies_ev
    plan = study.Plan()
    steps = mesh.steps_for_gap(energies[1] - energies[0])
    density = np.empty((len(plan.phases_deg), mesh.levels, mesh.levels), complex)
    work = []
    for i, phase in enumerate(plan.phases_deg):
        drive = nuclear._drive(plan, steps, phase)
        trace = dynamics.propagate(spectrum, drive, integrated_density=density[i])
        info = trace.summary()
        work.append([info[k] for k in FIELDS])
    return Trajectory(energies, transfer, norm, match, density, np.array(work)).validate(mesh)


def _trajectory(cache, record, variant, mesh):
    path = cache / (_key(record, variant, mesh) + ".npz")
    if path.is_file():
        return Trajectory.load(path, mesh)
    state = _calculate(record, variant, mesh)
    state.save(path)
    return state


@lru_cache(maxsize=128)
def _load(path, stamp):
    return coupled.load(path)


def _job(args, *, cache):
    record, variant, singlet, files, mesh = args
    if singlet is not None:
        raise ValueError("paired nuclear archives required")
    with threadpool_limits(limits=1):
        singlets, quintets = {}, {}
        for path in files:
            st = path.stat()
            pair = _load(path.resolve(), (st.st_ino, st.st_size, st.st_mtime_ns))
            if any(b.radius != RADIUS for b in pair):
                raise ValueError("expected nuclear surfaces at 40 fm")
            singlets[path.stem], quintets[path.stem] = pair
        state = _trajectory(cache, record, variant, mesh)
        return tensor_replay.run_case(record, variant, singlets, quintets, mesh, trajectory=state)


def rerun(source, outer, scattering, out, jobs=1, *, cache, refine=False, verify=False):
    cache = Path(cache)
    if cache.resolve() in {Path(p).resolve() for p in (source, outer, scattering, out)}:
        raise ValueError("use a separate cache directory")
    _load.cache_clear()
    return tensor_replay.rerun(
        source,
        outer,
        scattering,
        out,
        jobs,
        singlet=None,
        refine=refine,
        verify=verify,
        _runner=partial(_job, cache=cache),
    )


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    tensor_replay.add_arguments(p, paired=True)
    p.set_defaults(
        scattering=Path("results/continuum/expanded/scattering"),
        out=Path("run/continuum/expanded"),
    )
    p.add_argument("--cache", type=Path, default=Path("run/continuum/exteriors"))
    args = p.parse_args(argv)
    print(json.dumps(rerun(**vars(args)), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
