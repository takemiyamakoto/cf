// Two-word arithmetic for analytic matrix elements. All transfers between
// high and low words require strict floating point evaluation.
#include <cmath>
#include <limits>
namespace {
static_assert(std::numeric_limits<double>::is_iec559 &&
              std::numeric_limits<double>::digits == 53);
struct Wide {
    double hi, lo;
    constexpr Wide(double h=0, double l=0):hi(h),lo(l) {}
};
inline Wide normalize(double h, double l) {
    const double v=h+l;
    return {v,l-(v-h)};
}
inline Wide operator-(Wide a) { return {-a.hi,-a.lo}; }
inline Wide operator+(Wide a, Wide b) {
    const double v=a.hi+b.hi, h=v-a.hi;
    const double e=(a.hi-(v-h))+(b.hi-h);
    return normalize(v,e+(a.lo+b.lo));
}
inline Wide operator-(Wide a, Wide b) { return a+(-b); }
inline Wide operator*(Wide a, Wide b) {
    const double v=a.hi*b.hi;
    const double e=std::fma(a.hi,b.hi,-v);
    return normalize(v,std::fma(a.hi,b.lo,std::fma(a.lo,b.hi,e)));
}
inline Wide operator/(Wide a, Wide b) {
    const double v=a.hi/b.hi;
    return normalize(v,(std::fma(-v,b.hi,a.hi)+std::fma(-v,b.lo,a.lo))/b.hi);
}
inline Wide root(Wide a) {
    const double v=std::sqrt(a.hi);
    return normalize(v,(std::fma(-v,v,a.hi)+a.lo)/(2*v));
}
inline Wide& operator+=(Wide& a, Wide b) { return a=a+b; }
inline Wide& operator*=(Wide& a, Wide b) { return a=a*b; }
}
