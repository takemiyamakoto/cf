"""Free-space S factors from the four-body transfer calculation at the energy of Fig. 4."""

import argparse
from pathlib import Path

import numpy as np
from scipy.integrate import quad_vec
from threadpoolctl import threadpool_limits

from . import four_body as fb
from . import study, tensor, tensor_basis


def entrance(radius, energy):
    """Outgoing dd S-wave slope and exp(2πη) times its imaginary part.

    Rotate the Tricomi integral for W_{−iη,1/2}(−2ikr). Evaluate its logarithmic
    derivative with a second moment and the penetrability via the Wronskian.
    """
    k = np.sqrt(energy / fb.KAPPA[0])
    eta = fb.CHARGE[0] / (2 * fb.KAPPA[0] * k)
    y = 2 * k * radius

    def integrand(u):
        z = y + 1j * u
        return np.exp(-u + 1j * eta * np.log(1j * u / z)) * np.array([1.0, 1 / z])

    (j, j1), error = quad_vec(integrand, 0, np.inf, epsabs=1.0e-12, epsrel=1.0e-12)
    if error > abs(j) * 1.0e-8:
        raise ArithmeticError("Coulomb quadrature failed")
    real = (1j * k * (1 - 2 * eta * j1 / j)).real
    x = 2 * np.pi * eta
    scaled = k * x / (-np.expm1(-x) * abs(j) ** 2)
    return real + 1j * scaled * np.exp(-x), scaled


def factors(radius, energy, L, beta, spin):
    """Unpolarized keV b contribution, with the identical incident beam factor."""
    out, scaled = entrance(radius, energy)
    return (10 * 8 * np.pi * fb.KAPPA[0] * (2 * spin + 1) / 9) * scaled * beta / abs(out - L) ** 2


def benchmark(model, singlet):
    p = tensor.Problem.build(model)
    # 1 keV center of mass is the low-energy end of Arai et al. Fig 4.
    result = []
    for energy in [1.0e-6, 100.0e-6, 1.0e-3]:
        a, b, _ = singlet.react(energy)
        j0 = factors(singlet.radius, energy, a, b, 0)
        (L, beta, _), _ = p.solve(energy)
        j2 = factors(p.radius, energy, L[0], beta[0], 2)
        result.append(
            dict(
                energy_kev=1.0e3 * energy,
                j0_p_kev_b=j0[0],
                j0_n_kev_b=j0[1],
                **{k + "_kev_b": v for k, v in zip(tensor.BRANCHES, j2, strict=True)},
                sp_kev_b=j0[0] + j2[::2].sum(),
                sn_kev_b=j0[1] + j2[1::2].sum(),
            )
        )
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--singlet", type=Path, default=Path("results/nuclear/scattering/primary.npz")
    )
    parser.add_argument("--out", type=Path, default=Path("run/tensor/scattering/beam.csv"))
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args(argv)
    with threadpool_limits(limits=1):
        model = tensor_basis.space(*fb.MODELS["primary"], cutoffs=(1.29624,), jobs=args.jobs)
        result = benchmark(model, fb.load(args.singlet))
    args.out.parent.mkdir(exist_ok=True, parents=True)
    study.save_csv(args.out, result)


if __name__ == "__main__":
    main()
