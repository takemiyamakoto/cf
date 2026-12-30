/* Called from the standalone pwscf entry point in the serial macOS build.
 * Read sticky status, including initialization. Never change the FP environment.
 * Report all four flags. Invalid operations, division by zero and overflow stop
 * the run. Underflow only means that a tiny result was rounded, so it is logged
 * and the queue's convergence and finiteness checks still decide.
 */
#include <fenv.h>
#include <stdio.h>
#include <stdlib.h>

#pragma STDC FENV_ACCESS ON
extern int openblas_get_num_threads(void);
extern const char *openblas_get_config(void);

void cf_blas_start_(void) {
    const int n = openblas_get_num_threads();
    fprintf(stderr, "CF BLAS threads=%d %s\n", n, openblas_get_config());
    if (n != 1) {
        fputs("Expected OMP_NUM_THREADS=1 and OPENBLAS_NUM_THREADS=1\n", stderr);
        exit(78);
    }
}

void cf_blas_check_(void) {
    const int fatal = FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW;
    const int flags = fetestexcept(fatal | FE_UNDERFLOW);
    fprintf(stderr, "CF FP invalid=%d divide_by_zero=%d overflow=%d underflow=%d\n",
            !!(flags & FE_INVALID), !!(flags & FE_DIVBYZERO),
            !!(flags & FE_OVERFLOW), !!(flags & FE_UNDERFLOW));
    if (flags & fatal) exit(79);
}
