/* Check the floating-point environment around exact real and complex products.
 * Use the LP64 Fortran BLAS ABI. Link one BLAS implementation per executable.
 * Each result must equal the inner dimension with a zero imaginary component.
 */
#include <complex.h>
#include <fenv.h>
#include <stdio.h>

#pragma STDC FENV_ACCESS ON

#define DECLARE(name, type) \
extern void name(const char *, const char *, const int *, const int *, const int *, \
                 const type *, const type *, const int *, const type *, const int *, \
                 const type *, type *, const int *)
DECLARE(dgemm_, double);
DECLARE(zgemm_, double complex);

static double a[4096], b[4096], c[4096];
static double complex x[4096], y[4096], z[4096];

static int report(const char *op, int n, int flags, int errors) {
    printf("%s,%d,%d,%d,%d,%d,%d,%d\n", op, n, errors,
           !!(flags & FE_INVALID), !!(flags & FE_DIVBYZERO), !!(flags & FE_OVERFLOW),
           !!(flags & FE_UNDERFLOW), !!(flags & FE_INEXACT));
    return errors || (flags & (FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW | FE_UNDERFLOW));
}

int main(void) {
    int failed = 0;
    const double one = 1, zero = 0;
    const double complex cone = 1, czero = 0;
    const int dims[] = {1, 16, 64};
    puts("operation,n,wrong_entries,invalid,divide_by_zero,overflow,underflow,inexact");
    for (int k = 0; k < 3; ++k) {
        int n = dims[k];
        for (int i = 0; i < n * n; ++i) {
            a[i] = b[i] = 1;
            x[i] = y[i] = 1;
            c[i] = z[i] = 0;
        }
        if (feclearexcept(FE_ALL_EXCEPT)) return 2;
        dgemm_("N", "N", &n, &n, &n, &one, a, &n, b, &n, &zero, c, &n);
        int flags = fetestexcept(FE_ALL_EXCEPT), errors = 0;
        for (int i = 0; i < n * n; ++i) errors += c[i] != n;
        failed |= report("dgemm", n, flags, errors);
        if (feclearexcept(FE_ALL_EXCEPT)) return 2;
        zgemm_("N", "N", &n, &n, &n, &cone, x, &n, y, &n, &czero, z, &n);
        flags = fetestexcept(FE_ALL_EXCEPT);
        errors = 0;
        for (int i = 0; i < n * n; ++i) errors += z[i] != n;
        failed |= report("zgemm", n, flags, errors);
    }
    return !!failed;
}
