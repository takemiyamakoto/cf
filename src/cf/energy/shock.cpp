// Gas shells of fixed mass inside a collapsing bubble, and the water around them.
//
// Gas: Lagrangian shells, von Neumann-Richtmyer shock viscosity with a slope limiter, the
// measured push of packed molecules, implicit heat conduction and implicit friction from
// kinetic theory. Deuterium may break into atoms and ionize (Saha), and the plasma then conducts heat
// and rubs as Spitzer found. Water: finite volumes on a mesh that shrinks with the wall, HLL
// fluxes, Tait equation of state. See docs/cavitation.md.
#include <algorithm>
#include <cmath>
#include <vector>

using std::max;
using std::min;
using std::vector;

namespace {
const double PI = 3.14159265358979323846;

double ball(double r) { return 4.0 / 3.0 * PI * r * r * r; }

double minmod(double a, double b) {
    if (a * b <= 0) return 0;
    return std::fabs(a) < std::fabs(b) ? a : b;
}

// Symmetric tridiagonal system: diagonal d, off-diagonal e (coupling i and i + 1).
void solve(vector<double>& d, vector<double>& e, vector<double>& x, int n) {
    for (int i = 1; i < n; i++) {
        double w = e[i - 1] / d[i - 1];
        d[i] -= w * e[i - 1];
        x[i] -= w * x[i - 1];
    }
    x[n - 1] /= d[n - 1];
    for (int i = n - 2; i >= 0; i--) x[i] = (x[i] - e[i] * x[i + 1]) / d[i];
}

const double BREAK = 52870, IONIZE = 157840, VIBRATE = 4480, ROTATE = 43.8;  // K
const double K = 1.380649e-23, H = 6.62607015e-34, ME = 9.1093837e-31, MD = 3.3435838e-27;

struct Gas {
    double p, e, ions;  // pressure, energy per molecule over k, ions per atom
};

// share that solves x^2 / (1 - x) = a
double split(double a) { return a > 1e8 ? 1 : 2 * a / (a + std::sqrt(a * a + 4 * a)); }

// Deuterium with volume per molecule w at temperature t.
Gas deuterium(double t, double w) {
    double vib = VIBRATE / std::expm1(VIBRATE / t);
    if (t < 1500) return {K * t / w, 2.5 * t + vib, 0};
    static const double heavy = std::pow(MD / 2, 1.5), light = std::pow(ME, 1.5);
    double cube = 2 * PI * K * t / (H * H);
    cube *= std::sqrt(cube);
    double pairs = cube * heavy * 4 * 2 * ROTATE / t * -std::expm1(-VIBRATE / t);
    double x = split(pairs * std::exp(-BREAK / t) * w / 4);
    double y = split(cube * light * std::exp(-IONIZE / t) * w / (2 * x + 1e-300));
    double count = 1 + x + 2 * x * y;
    double e = (1 - x) * (2.5 * t + vib) + x * (3 * t + BREAK) + 2 * x * y * (1.5 * t + IONIZE);
    return {count * K * t / w, e, x * y};
}

// Packed cold molecules (Vinet curve): zero-pressure volume, stiffness and its slope.
struct Pack {
    double v0, k0, eta;
    double p, e, bulk;  // pressure, energy per molecule, resistance to squeezing

    void at(double v) {
        p = e = bulk = 0;
        if (v >= v0) return;
        double x = std::cbrt(v / v0), y = 1 - x, grow = std::exp(eta * y);
        p = 3 * k0 * y / (x * x) * grow;
        e = 9 * k0 * v0 / (eta * eta) * (1 + (eta * y - 1) * grow);
        bulk = k0 * grow * (1 / x + 2 * y / (x * x) + eta * y / x);
    }
};
}  // namespace

extern "C" {

// Everything the caller sets. The order matches the ctypes structure in shock.py.
struct Setup {
    int shells, cells, history, snapshots;
    double cv;            // heat capacity per molecule over k
    double k;             // Boltzmann constant
    double mass;          // mean mass of one molecule
    double pack_v, pack_k, pack_slope;  // Vinet curve of packed molecules, pack_v 0 for none
    double cross;         // collision cross section, 0 for no conduction or friction
    double wall_t;        // temperature of the water surface
    double far_p;         // pressure far away
    double rho0, stiff, power;  // Tait: p = stiff ((rho / rho0)^power - 1) + 1 bar
    double stretch;       // outer edge of the water mesh over the wall radius
    double quadratic, linear;  // shock viscosity
    double cfl;
    double end;           // latest time
    double rebound;       // stop when the wall is this far above its smallest radius
    double table_low, table_step;  // ln T grid of the ln reactivity table
    int table;
    int piston;           // 1: the wall moves at the fixed speed wall_u, without water
    double wall_u;
    int plasma;           // 1: deuterium breaks up and ionizes
};

// r[shells + 1], u[shells + 1], t[shells], n[shells] molecules, d[shells] deuterons per
// molecule. rho[cells], v[cells] hold the water. Each snapshot holds distance, temperature,
// density and free path of every shell. best is the one at the hottest moment. Returns the
// number of steps, or < 0.
long run(const Setup* s, double* r, double* u, double* t, const double* n, const double* d,
         double* rho, double* v, const double* lograte, const double* when, double* snap,
         double* best, double* hist, double* yield, double* top, double* out) {
    const int N = s->shells, M = s->cells;
    const double gamma = max(1 + 1 / s->cv, s->plasma ? 5.0 / 3 : 1.0), bar = 1e5;
    vector<double> vol(N), p(N), all(N), bulk(N), q(N, 0.0), nk(N), node(N + 1), slope(N), rc(N);
    vector<double> a(N + 1), b(N + 1), x(N + 1), mu(N), full(N, 0.0), path(N, 0.0), strain(N), e(N), ions(N, 0.0), cap(N);
    const bool plasma = s->plasma;
    vector<double> g(M + 1), cp(M), cq(M), c(M), sp(M), sq(M), fm(M + 1), fp(M + 1);
    Pack pack{s->pack_v, s->pack_k, 1.5 * (s->pack_slope - 1), 0, 0, 0};
    double energy0 = 0;
    // p moves with the heat of the gas. all adds the push of packed molecules.
    for (int i = 0; i < N; i++) {
        nk[i] = n[i] * s->k;
        vol[i] = ball(r[i + 1]) - ball(r[i]);
        p[i] = nk[i] * t[i] / vol[i];
        e[i] = plasma ? deuterium(t[i], vol[i] / n[i]).e : s->cv * t[i];
        pack.at(vol[i] / n[i]);
        all[i] = p[i] + pack.p;
        bulk[i] = pack.bulk;
        energy0 += nk[i] * e[i] + n[i] * pack.e;
        cap[i] = s->cv;
        yield[i] = 0;
        top[i] = t[i];
    }
    node[0] = 0.5 * n[0] * s->mass;
    for (int j = 1; j < N; j++) node[j] = 0.5 * (n[j - 1] + n[j]) * s->mass;
    for (int j = 0; j <= M; j++) g[j] = std::exp(std::log(s->stretch) * j / max(M, 1));
    auto tait = [&](double x) { return s->stiff * (std::pow(x / s->rho0, s->power) - 1) + bar; };

    auto coulomb = [](double t, double electrons) {
        double debye = 69.0 * std::sqrt(t / electrons);
        double y = 12 * PI * electrons * debye * debye * debye;
        return max(1.0, 0.5 * std::log(1 + y * y));
    };

    double time = 0, dt = 0, smallest = r[N], work = 0, fused = 0, beyond = 0, hottest = 0;
    double hottest_time = 0, fastest = 0, busiest = 0, solid = 0;
    for (int j = 1; j < N; j++) energy0 += 0.5 * node[j] * u[j] * u[j];
    energy0 += 0.25 * n[N - 1] * s->mass * u[N] * u[N];
    auto keep = [&](double* to) {
        for (int i = 0; i < N; i++) {
            to[i] = rc[i];
            to[N + i] = t[i];
            to[2 * N + i] = n[i] / vol[i];
            to[3 * N + i] = path[i];
        }
    };
    long step = 0;
    int shot = 0, kept = 0;
    double next_keep = 0;
    for (; time < s->end; step++) {
        if (step > 20000000L) return -1;
        // Time step from sound, shock viscosity and volume change.
        double limit = 1e300;
        for (int i = 0; i < N; i++) {
            double dr = r[i + 1] - r[i];
            double cs = std::sqrt((gamma * p[i] + bulk[i]) / (n[i] * s->mass / vol[i]));
            double du = std::fabs(u[i + 1] - u[i]);
            limit = min(limit, dr / (cs * (1 + 2 * s->linear) + 4 * s->quadratic * du + 1e-300));
            double swept = 4 * PI * (r[i + 1] * r[i + 1] * u[i + 1] - r[i] * r[i] * u[i]);
            limit = min(limit, 0.25 * vol[i] / (std::fabs(swept) + 1e-300));
        }
        if (!s->piston) {
            for (int i = 0; i < M; i++) {
                double pressure = tait(rho[i]);
                cp[i] = pressure;
                c[i] = std::sqrt(max(s->power * (pressure - bar + s->stiff) / rho[i], 1.0));
                double relative = std::fabs(v[i] - u[N] * g[i]) + c[i];
                limit = min(limit, r[N] * (g[i + 1] - g[i]) / relative);
            }
        }
        double fresh = s->cfl * limit;
        fresh = min(fresh, 0.005 * r[N] / (std::fabs(u[N]) + 1e-300));
        double before = dt;
        dt = step ? min(fresh, 1.05 * dt) : 0.01 * fresh;
        double push = 0.5 * (before + dt);

        // Water: pressure and r^2 v are smooth, so rebuild those at the cell faces.
        double wall = u[N], outside = r[N];
        if (!s->piston) {
            for (int i = 0; i < M; i++) {
                double m = 0.5 * (g[i] + g[i + 1]);
                cq[i] = v[i] * m * m;
            }
            for (int i = 0; i < M; i++) {
                double lp = i ? cp[i] - cp[i - 1] : cp[1] - cp[0];
                double rp = i < M - 1 ? cp[i + 1] - cp[i] : lp;
                double lq = i ? cq[i] - cq[i - 1] : cq[1] - cq[0];
                double rq = i < M - 1 ? cq[i + 1] - cq[i] : lq;
                sp[i] = 0.5 * minmod(lp, rp);
                sq[i] = 0.5 * minmod(lq, rq);
            }
            double gas = all[N - 1] + q[N - 1], pw = cp[0] - sp[0];
            double z = rho[0] * c[0];
            wall = cq[0] - sq[0] + (gas - pw) / z;
            fm[0] = 0;
            fp[0] = gas;
            for (int j = 1; j <= M; j++) {
                double w = wall * g[j], e = g[j] * g[j];
                double pl = cp[j - 1] + sp[j - 1], ul = (cq[j - 1] + sq[j - 1]) / e;
                double pr = j < M ? cp[j] - sp[j] : s->far_p;
                double ur = j < M ? (cq[j] - sq[j]) / e : ul;
                // Density at the face from the sound speed, dp = c^2 d rho.
                int i = min(j, M - 1);
                double cl = c[j - 1], cr = c[i];
                double dl = rho[j - 1] + (pl - cp[j - 1]) / (cl * cl);
                double dr = rho[i] + (pr - cp[i]) / (cr * cr);
                double low = min(ul - cl, ur - cr) - w, high = max(ul + cl, ur + cr) - w;
                double ml = dl * (ul - w), mr = dr * (ur - w);
                double il = ml * ul + pl, ir = mr * ur + pr;
                if (low >= 0) {
                    fm[j] = ml;
                    fp[j] = il;
                } else if (high <= 0) {
                    fm[j] = mr;
                    fp[j] = ir;
                } else {
                    fm[j] = (high * ml - low * mr + low * high * (dr - dl)) / (high - low);
                    fp[j] = (high * il - low * ir + low * high * (dr * ur - dl * ul)) /
                            (high - low);
                }
            }
        }

        // Gas: pressure moves the shell edges.
        for (int j = 1; j < N; j++) {
            double area = 4 * PI * r[j] * r[j];
            u[j] += push * area * (all[j - 1] + q[j - 1] - all[j] - q[j]) / node[j];
        }
        u[N] = wall;
        // Friction, implicit. Its force is the slope of the power it burns, so all of it heats.
        double scale = 1.2 / (3 * std::sqrt(2.0) * max(s->cross, 1e-300));
        bool real = s->cross > 0;
        if (real) {
            for (int j = 0; j <= N; j++) {
                a[j] = node[j];
                b[j] = 0;
                x[j] = node[j] * u[j];
            }
            for (int i = 0; i < N; i++) {
                double speed = std::sqrt(8 * s->k * t[i] / (PI * s->mass));
                mu[i] = 0.7 * scale * speed * s->mass;
                full[i] = mu[i];
                double dr = r[i + 1] - r[i], m = 0.5 * (r[i] + r[i + 1]);
                if (ions[i] > 1e-6) {
                    double hot = t[i] * t[i] * std::sqrt(t[i]);
                    mu[i] += ions[i] * 3.1e-16 * hot / coulomb(t[i], ions[i] * 2 * n[i] / vol[i]);
                    full[i] = mu[i];
                    // Particles cannot carry more momentum than their pressure.
                    double pull = std::fabs((u[i + 1] - u[i]) / dr - 0.5 * (u[i] + u[i + 1]) / m);
                    mu[i] /= 1 + 4.0 / 3.0 * mu[i] * pull / p[i];
                }
                double left = -1 / dr - 0.5 / m, right = 1 / dr - 0.5 / m;
                double w = push * 4.0 / 3.0 * mu[i] * vol[i];
                a[i] += w * left * left;
                b[i] += w * left * right;
                a[i + 1] += w * right * right;
            }
            // The center rests and the wall speed is given.
            x[N - 1] -= b[N - 1] * u[N];
            vector<double> dd(a.begin() + 1, a.begin() + N), ee(b.begin() + 1, b.begin() + N);
            vector<double> xx(x.begin() + 1, x.begin() + N);
            solve(dd, ee, xx, N - 1);
            for (int j = 1; j < N; j++) u[j] = xx[j - 1];
        }
        for (int i = 0; i < N; i++) {
            double dr = r[i + 1] - r[i], m = 0.5 * (r[i] + r[i + 1]);
            strain[i] = (u[i + 1] - u[i]) / dr - 0.5 * (u[i] + u[i + 1]) / m;
        }
        work += dt * 4 * PI * r[N] * r[N] * u[N] * (all[N - 1] + q[N - 1]);
        for (int j = 1; j <= N; j++) {
            r[j] += dt * u[j];
            if (r[j] <= r[j - 1]) return -2;
        }
        time += dt;

        for (int i = 0; i < N; i++) {
            double fresh_v = ball(r[i + 1]) - ball(r[i]), change = fresh_v - vol[i];
            double heat = real ? dt * 4.0 / 3.0 * mu[i] * strain[i] * strain[i] * vol[i] : 0;
            double w0 = vol[i] / n[i], w1 = fresh_v / n[i];
            double gain = (heat - q[i] * change) / nk[i];
            // Exact squeeze without heat loss, then the heat from the shock and friction.
            double cold = cap[i];
            double guess = t[i] * std::pow(w0 / w1, p[i] * w0 / (s->k * t[i]) / cold);
            if (!plasma) {
                t[i] = guess + gain / cold;
                e[i] = s->cv * t[i];
            } else {
                double want = e[i] + gain, part = 0.5 * change / nk[i];
                double x0 = max(guess + gain / cold, 1.0);
                double rise = 1;
                Gas one = deuterium(x0, w1);
                for (int tries = 0; tries < 30; tries++) {
                    if (tries % 6 == 0) {
                        Gas two = deuterium(1.001 * x0, w1);
                        cap[i] = (two.e - one.e) / (0.001 * x0);
                        rise = cap[i] + part * (two.p - one.p) / (0.001 * x0);
                    }
                    double miss = one.e - want + part * (p[i] + one.p);
                    double next = min(max(x0 - miss / rise, 0.5 * x0), 2 * x0);
                    bool done = std::fabs(next - x0) < 1e-7 * x0;
                    x0 = next;
                    one = deuterium(x0, w1);
                    if (done) break;
                }
                t[i] = x0;
                e[i] = one.e;
            }
            if (!(t[i] > 0)) return -4;
            vol[i] = fresh_v;
            rc[i] = 0.5 * (r[i] + r[i + 1]);
        }
        if (real) {
            auto conduct = [&](int i) {
                double value = 3.5 * s->k * scale * std::sqrt(8 * s->k * t[i] / (PI * s->mass));
                if (ions[i] > 1e-6) {
                    double electrons = 2 * ions[i] * n[i] / vol[i];
                    double hot = t[i] * t[i] * std::sqrt(t[i]);
                    double free = ions[i] * 1.84e-10 * hot / coulomb(t[i], electrons);
                    // Electrons cannot carry heat faster than a tenth of their own flow.
                    int l = max(i - 1, 0), h = min(i + 1, N - 1);
                    double steep = std::fabs(t[h] - t[l]) / (rc[h] - rc[l]);
                    double most = 0.1 * electrons * s->k * t[i] * std::sqrt(s->k * t[i] / ME);
                    value += free / (1 + free * steep / most);
                }
                return value;
            };
            double k0 = conduct(0);
            for (int i = 0; i < N; i++) {
                a[i] = cap[i] * nk[i];
                b[i] = 0;
                x[i] = a[i] * t[i];
            }
            for (int i = 0; i < N - 1; i++) {
                double k1 = conduct(i + 1), area = 4 * PI * r[i + 1] * r[i + 1];
                double w = dt * area /
                           ((r[i + 1] - rc[i]) / k0 + (rc[i + 1] - r[i + 1]) / k1);
                a[i] += w;
                a[i + 1] += w;
                b[i] = -w;
                k0 = k1;
            }
            double w = dt * 4 * PI * r[N] * r[N] * k0 / (r[N] - rc[N - 1]);
            a[N - 1] += w;
            x[N - 1] += w * s->wall_t;
            solve(a, b, x, N);
            work += w * (x[N - 1] - s->wall_t);
            for (int i = 0; i < N; i++) {
                e[i] += cap[i] * (x[i] - t[i]);
                t[i] = x[i];
            }
        }

        // Pressure and shock viscosity, which the limiter switches off in smooth flow.
        for (int i = 0; i < N; i++) {
            if (plasma) {
                // Give the shell exactly the heat it received.
                double w = vol[i] / n[i];
                Gas g0 = deuterium(t[i], w);
                t[i] += (e[i] - g0.e) / cap[i];
                if (!(t[i] > 0)) return -5;
                g0 = deuterium(t[i], w);
                p[i] = g0.p;
                ions[i] = g0.ions;
            } else {
                p[i] = nk[i] * t[i] / vol[i];
            }
            pack.at(vol[i] / n[i]);
            all[i] = p[i] + pack.p;
            bulk[i] = pack.bulk;
            slope[i] = (u[i + 1] - u[i]) / (r[i + 1] - r[i]);
        }
        for (int i = 0; i < N; i++) {
            double du = u[i + 1] - u[i];
            q[i] = 0;
            if (du >= 0) continue;
            double left = i ? slope[i - 1] / slope[i] : 1;
            double right = i < N - 1 ? slope[i + 1] / slope[i] : 1;
            double smooth = max(0.0, min(min(0.5 * (left + right), 1.0), min(2 * left, 2 * right)));
            double density = n[i] * s->mass / vol[i];
            double cs = std::sqrt((gamma * p[i] + bulk[i]) / density);
            q[i] = density * ((1 - smooth * smooth) * s->quadratic * du * du -
                              (1 - smooth) * s->linear * cs * du);
        }

        // Finish the water on the moved mesh.
        if (!s->piston) {
            for (int i = 0; i < M; i++) {
                double r0 = outside * g[i], r1 = outside * g[i + 1];
                double R0 = r[N] * g[i], R1 = r[N] * g[i + 1];
                double inner = 4 * PI * (r0 * r0 + r0 * R0 + R0 * R0) / 3;
                double outer = 4 * PI * (r1 * r1 + r1 * R1 + R1 * R1) / 3;
                double v0 = ball(r1) - ball(r0), v1 = ball(R1) - ball(R0);
                double m = rho[i] * v0 - dt * (outer * fm[i + 1] - inner * fm[i]);
                double k = rho[i] * v[i] * v0 -
                           dt * (outer * fp[i + 1] - inner * fp[i] - cp[i] * (outer - inner));
                rho[i] = m / v1;
                v[i] = k / m;
            }
        }

        // Fusion.
        double mean = 0, many = 0, peak = 0, before_fusing = fused;
        for (int i = 0; i < N; i++) {
            top[i] = max(top[i], t[i]);
            peak = max(peak, t[i]);
            mean += n[i] * t[i];
            many += n[i];
            // Mean free path from the full friction, for neutral gas and plasma alike. Shells
            // closer to the center than this are too small to be treated as a fluid.
            if (real) path[i] = full[i] / p[i] * std::sqrt(PI * s->k * t[i] / (2 * s->mass));
            if (r[i + 1] >= path[i]) solid = max(solid, t[i]);
            if (t[i] < 3000) continue;  // below 1e-110 m^3/s
            double y = (std::log(t[i]) - s->table_low) / s->table_step;
            int j = min(int(y), s->table - 2);
            double rate = std::exp(lograte[j] + (y - j) * (lograte[j + 1] - lograte[j]));
            double count = n[i] * d[i];
            double made = 0.5 * count * count / vol[i] * rate * dt;
            yield[i] += made;
            fused += made;
            if (r[i + 1] < path[i]) beyond += made;
        }
        if (peak > hottest) {
            hottest = peak;
            keep(best);
            hottest_time = time;
        }
        fastest = max(fastest, -u[N]);
        smallest = min(smallest, r[N]);
        if (kept < s->history && time >= next_keep) {
            double* h = hist + 5 * kept++;
            h[0] = time;
            h[1] = r[N];
            h[2] = t[0];
            h[3] = mean / many;
            h[4] = fused;
            next_keep = time + 0.002 * r[N] / (std::fabs(u[N]) + 300);
        }
        while (shot < s->snapshots && time >= when[shot]) {
            keep(snap + 4 * N * shot);
            shot++;
        }
        // Stop once the bubble grows again and fusion has died down.
        double pace = (fused - before_fusing) / dt;
        busiest = max(busiest, pace);
        if (!s->piston && r[N] > s->rebound * smallest && pace < 1e-3 * busiest) break;
    }
    double energy = 0;
    for (int i = 0; i < N; i++) {
        pack.at(vol[i] / n[i]);
        energy += nk[i] * e[i] + n[i] * pack.e;
    }
    for (int j = 1; j < N; j++) energy += 0.5 * node[j] * u[j] * u[j];
    energy += 0.25 * n[N - 1] * s->mass * u[N] * u[N];
    double values[] = {time,    smallest, hottest, hottest_time, fused,
                       beyond,  fastest,  energy,  energy0,      work,
                       double(kept), solid};
    std::copy(values, values + 12, out);
    return step;
}
}
