// Two-word residuals for refinement of (H - E N) Y = S^T.
// Compile without reassociation or implicit contraction. Explicit std::fma
// recovers the product rounding error on systems where long double is binary64.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <thread>
#include <vector>

namespace {
static_assert(std::numeric_limits<double>::is_iec559 &&
              std::numeric_limits<double>::digits == 53);
struct Pair {
    double hi, lo;
};

inline Pair two_sum(double x, double y) {
    double z = x + y;
    double v = z - x;
    return {z, (x - (z - v)) + (y - v)};
}

inline Pair two_product(double x, double y) {
    double z = x * y;
    return {z, std::fma(x, y, -z)};
}

inline Pair shifted(double h, double n, double energy) {
    Pair p = two_product(n, energy);
    Pair s = two_sum(-h, p.hi);
    return two_sum(s.hi, s.lo + p.lo);
}

inline Pair accumulate(Pair sum, Pair a, double x, double dx) {
    Pair p = two_product(a.hi, x);
    Pair s = two_sum(sum.hi, p.hi);
    double low = p.lo + (a.lo * x + a.hi * dx);
    return two_sum(s.hi, s.lo + (sum.lo + low));
}

struct Residual {
    int rows, cols, m, jobs;
    double energy;
    const double *h, *n, *x, *dx, *rhs;
    double *hi, *lo, *norm;

    template<int width>
    void block(size_t i, int offset) const {
        Pair sum[width];
        const size_t index = i * m + offset;
        for (int k = 0; k < width; ++k)
            sum[k] = {rhs[index + k], 0.0};
        double row_sum = 0;
        for (size_t j = 0; j < static_cast<size_t>(cols); ++j) {
            const size_t pos = i * cols + j;
            Pair a = shifted(h[pos], n[pos], energy);
            row_sum += std::abs(a.hi);
            for (int k = 0; k < width; ++k) {
                const size_t p = j * m + offset + k;
                sum[k] = accumulate(sum[k], a, x[p], dx[p]);
            }
        }
        for (int k = 0; k < width; ++k) {
            hi[index + k] = sum[k].hi;
            lo[index + k] = sum[k].lo;
        }
        norm[i] = row_sum;
    }

    void operator()(int lane) const {
        // Wide RHS panels occur in the intrinsic rotations. Reuse adjacent
        // columns across rows before moving to the next cache panel. Each
        // dot product retains the original order and two-word arithmetic.
        if (m >= 64) {
            const int end = m - m % 8;
            for (int start = 0; start < end; start += 32) {
                const int stop = std::min(end, start + 32);
                for (int i = lane; i < rows; i += jobs)
                    for (int col = start; col < stop; col += 8)
                        block<8>(i, col);
            }
            for (int i = lane; i < rows; i += jobs)
                for (int col = end; col < m; ++col)
                    block<1>(i, col);
            return;
        }
        for (int i = lane; i < rows; i += jobs) {
            int start = 0;
            for (; start + 5 <= m; start += 5)
                block<5>(i, start);
            switch (m - start) {
                case 4: block<4>(i, start); break;
                case 3: block<3>(i, start); break;
                case 2: block<2>(i, start); break;
                case 1: block<1>(i, start); break;
            }
        }
    }
};
} // namespace

extern "C" int residual(int rows, int cols, int m, int jobs, double energy,
                         const double *h, const double *n, const double *x, const double *dx,
                         const double *rhs, double *hi, double *lo, double *norm) {
    Residual work{rows, cols, m, jobs, energy, h, n, x, dx, rhs, hi, lo, norm};
    std::vector<std::thread> workers;
    int status = 0;
    try {
        workers.reserve(jobs - 1);
        for (int lane = 1; lane < jobs; ++lane)
            workers.emplace_back(work, lane);
        work(0);
    } catch (...) {
        status = -1;
    }
    for (auto& worker : workers)
        worker.join();
    return status;
}
