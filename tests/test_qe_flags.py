"""The numerical checks must still detect real exceptions on an exact BLAS build."""

import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
FLAGS = ["invalid", "divide_by_zero", "overflow", "underflow"]


@pytest.fixture(scope="module")
def check(tmp_path_factory):
    compiler = shutil.which("cc")
    if not compiler:
        pytest.skip("C compiler unavailable")
    directory = tmp_path_factory.mktemp("qe_flags")
    driver = directory / "driver.c"
    driver.write_text(
        """
        #include <fenv.h>
        #include <stdlib.h>
        static int threads;
        int openblas_get_num_threads(void) { return threads; }
        const char *openblas_get_config(void) { return "OpenBLAS test double"; }
        void cf_blas_start_(void);
        void cf_blas_check_(void);
        int main(int argc, char **argv) {
            int flags[] = {FE_INEXACT, FE_INVALID, FE_DIVBYZERO, FE_OVERFLOW, FE_UNDERFLOW};
            if (argc < 3 || feclearexcept(FE_ALL_EXCEPT)) return 2;
            threads = atoi(argv[1]);
            cf_blas_start_();
            for (int i = 2; i < argc; ++i)
                if (feraiseexcept(flags[atoi(argv[i])])) return 3;
            cf_blas_check_();
            return fetestexcept(FE_INEXACT) ? 0 : 4;
        }
        """
    )
    exe = directory / "check"
    subprocess.run(
        [compiler, "-std=c11", "-O2", driver, ROOT / "examples/qe_flags.c", "-lm", "-o", exe],
        check=True,
    )
    return exe


def raised(check, *flags):
    codes = [str(1 + FLAGS.index(flag)) for flag in flags]
    status = subprocess.run([check, "1", *codes], capture_output=True, text=True)
    assert all(f"{flag}={int(flag in flags)}" in status.stderr for flag in FLAGS)
    return status.returncode


@pytest.mark.parametrize("flag", FLAGS[:3])
def test_failure_visible(check, flag):
    assert raised(check, flag) == 79
    assert raised(check, flag, "underflow") == 79


def test_underflow_recorded_without_stopping(check):
    assert raised(check, "underflow") == 0


def test_inexact_preserved_and_parallel_launch_rejected(check):
    result = subprocess.run([check, "1", "0"], capture_output=True, text=True, check=True)
    assert all(f"{flag}=0" in result.stderr for flag in FLAGS)
    assert subprocess.run([check, "2", "0"], capture_output=True).returncode == 78
