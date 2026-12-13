// Accuracy and soundness gate for the face-face root finder (sccd_rootfinder_ff.hpp).
//
//  1. The rounding bound: corner values of F against a double-double evaluation
//     on random patches of random magnitude must lie within the derived
//     10 eps M_d (the search pads by 12 eps M_d).
//  2. Planted roots: random patches and motions with a contact placed at a
//     random (tau*, s1, t1, s2, t2); the search must report a contact no later
//     than tau*, and not much earlier.
//  3. The two events vertex-face and edge-edge miss on curved faces, built so
//     that the answer is known: an edge whose middle passes through a saddle
//     while its ends stay clear (edge-face), and two saddles whose interiors meet
//     at a point (face-face). Both first contacts are tangential, so they are
//     found through the witness distance, at the time the gap closes to it. A
//     transversal vertex-first hit is found as a root and classified.
//  4. Separated and parallel patches report nothing.
//  5. Scale: a similar scene has the same time of impact.
//  6. The static query: the saddles at a small overlap intersect, at a small
//     gap they do not.
//  7. The host narrow phase over arrays, per pair and earliest.

#include "sccd_narrowphase_ff.hpp"
#include "sccd_rootfinder_ff.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

using namespace sccd;
using ff::TC;

namespace {

    int failures = 0;

#define CHECK(cond, ...)                                     \
    do {                                                     \
        if (!(cond)) {                                       \
            ++failures;                                      \
            std::printf("FAIL %s:%d: ", __FILE__, __LINE__); \
            std::printf(__VA_ARGS__);                        \
            std::printf("\n");                               \
        }                                                    \
    } while (0)

    constexpr int kDepth = 128;
    std::vector<ff::Domain> g_stack(ff::kQueueCap);

    // ---------------------------------------------------------------- double-double

    struct DD {
        double hi, lo;
    };
    DD two_sum(double a, double b) {
        const double s = a + b;
        const double bb = s - a;
        return {s, (a - (s - bb)) + (b - bb)};
    }
    DD two_prod(double a, double b) {
        const double p = a * b;
        return {p, std::fma(a, b, -p)};
    }
    DD add(DD a, DD b) {
        DD s = two_sum(a.hi, b.hi);
        s.lo += a.lo + b.lo;
        return two_sum(s.hi, s.lo);
    }
    DD mul(DD a, DD b) {
        DD p = two_prod(a.hi, b.hi);
        p.lo += a.hi * b.lo + a.lo * b.hi;
        return two_sum(p.hi, p.lo);
    }
    DD neg(DD a) { return {-a.hi, -a.lo}; }
    DD lerp(DD a, DD b, DD w) {  // (1 - w) a + w b
        const DD one{1.0, 0.0};
        return add(mul(add(one, neg(w)), a), mul(w, b));
    }

    DD exact_point(const TC x[2][4][3], double tau, double s, double t, int d) {
        DD p[4];
        for (int k = 0; k < 4; ++k) p[k] = lerp({x[0][k][d], 0}, {x[1][k][d], 0}, {tau, 0});
        const DD q0 = lerp(p[0], p[1], {s, 0});
        const DD q1 = lerp(p[2], p[3], {s, 0});
        return lerp(q0, q1, {t, 0});
    }

    // ---------------------------------------------------------------- helpers

    void bilinear(const TC x[2][4][3], double tau, double s, double t, double X[3]) {
        TC p[4][3];
        ff::frame_at(x, tau, p);
        ff::eval_frame(p, s, t, X);
    }

    bool solve(ff::Query& q, double tol, double& t, ff::Domain& box, double ms = 0.0) {
        ff::prepare(q, tol, ms, 1.0);
        return ff::find_root(q, kDepth, 1.0, g_stack.data(), t, box);
    }

    // A random patch: a perturbed square of side h around c, at both ends of a
    // random motion of size m.
    void random_patch(std::mt19937& rng, double h, double m, const double c[3], TC x[2][4][3]) {
        std::uniform_real_distribution<double> u(-1, 1);
        for (int k = 0; k < 4; ++k) {
            const double base[3] = {c[0] + h * ((k & 1) ? 0.5 : -0.5) + 0.3 * h * u(rng),
                                    c[1] + h * ((k & 2) ? 0.5 : -0.5) + 0.3 * h * u(rng),
                                    c[2] + 0.4 * h * u(rng)};
            for (int d = 0; d < 3; ++d) {
                x[0][k][d] = base[d];
                x[1][k][d] = base[d] + m * u(rng);
            }
        }
    }

    // ---------------------------------------------------------------- 1. rounding bound

    void test_rounding_bound() {
        std::mt19937 rng(7);
        std::uniform_real_distribution<double> u(-1, 1), lg(-6, 6), p01(0, 1);
        double worst = 0;
        for (int it = 0; it < 20000; ++it) {
            const double scale = std::pow(10.0, lg(rng));
            const double offset = scale * std::pow(10.0, 3 * u(rng));
            TC a[2][4][3], b[2][4][3];
            for (int e = 0; e < 2; ++e)
                for (int k = 0; k < 4; ++k)
                    for (int d = 0; d < 3; ++d) {
                        a[e][k][d] = offset + scale * u(rng);
                        b[e][k][d] = offset + scale * u(rng);
                    }
            // Random parameters, and the corners 0 and 1 the search really uses.
            double par[5];
            for (int k = 0; k < 5; ++k) {
                const double r = p01(rng);
                par[k] = r < 0.1 ? 0.0 : (r < 0.2 ? 1.0 : p01(rng));
            }
            double XA[3], XB[3];
            bilinear(a, par[0], par[1], par[2], XA);
            bilinear(b, par[0], par[3], par[4], XB);
            for (int d = 0; d < 3; ++d) {
                double M = 0;
                for (int e = 0; e < 2; ++e)
                    for (int k = 0; k < 4; ++k) M = std::fmax(M, std::fmax(std::fabs(a[e][k][d]), std::fabs(b[e][k][d])));
                const DD ea = exact_point(a, par[0], par[1], par[2], d);
                const DD eb = exact_point(b, par[0], par[3], par[4], d);
                const DD ex = add(ea, neg(eb));
                const double computed = XA[d] - XB[d];
                const double err = std::fabs((computed - ex.hi) - ex.lo);
                const double ratio = err / (DBL_EPSILON * M);
                worst = std::fmax(worst, ratio);
                CHECK(ratio <= 10.0, "rounding error %.3g eps M exceeds the derived 10 eps M", ratio);
            }
        }
        std::printf("rounding bound: worst %.3f eps M (derived 10, padded 12)\n", worst);
    }

    // ---------------------------------------------------------------- 2. planted roots

    // A query with a contact at (tau, s1, t1, s2, t2): B has a random shape at
    // tau, translated so that its point (s2, t2) is A's point (s1, t1), and
    // approaches along -z fast enough that at the start of the step it is well
    // clear of A (two patches already intersecting at the start never reach
    // the search: the solver's commit check keeps them apart). The true first
    // contact is at tau or earlier.
    double planted(std::mt19937& rng, ff::Query& q) {
        std::uniform_real_distribution<double> p01(0, 1), u(-1, 1);
        const double ca[3] = {0, 0, 0};
        const double cb[3] = {0.3 * u(rng), 0.3 * u(rng), 0.0};
        random_patch(rng, 1.0, 0.3, ca, q.a);
        TC star[2][4][3];
        random_patch(rng, 1.0, 0.0, cb, star);
        const double tau = 0.2 + 0.75 * p01(rng);
        const double s1 = p01(rng), t1 = p01(rng), s2 = p01(rng), t2 = p01(rng);
        double XA[3], XB[3];
        bilinear(q.a, tau, s1, t1, XA);
        bilinear(star, 0.0, s2, t2, XB);
        const double speed = 8.0;
        for (int k = 0; k < 4; ++k) {
            // Each node: through its place at tau, with its own small velocity
            // on top of the approach.
            const double w[3] = {0.2 * u(rng), 0.2 * u(rng), -speed + 0.2 * u(rng)};
            for (int d = 0; d < 3; ++d) {
                const double at = star[0][k][d] + XA[d] - XB[d];
                q.b[0][k][d] = at - tau * w[d];
                q.b[1][k][d] = at + (1 - tau) * w[d];
            }
        }
        return tau;
    }

    void test_planted_roots() {
        std::mt19937 rng(11);
        const double tol = 1e-6, ms = 1e-3;
        int n = 0, early = 0, exhausted = 0;
        double worst_early = 0, worst_ms = 0, total_ms = 0, worst_gap = 0;
        for (int it = 0; it < 2000; ++it) {
            ff::Query q;
            const double tau = planted(rng, q);
            double t = 1;
            ff::Domain box;
            const auto t0 = std::chrono::steady_clock::now();
            const bool found = solve(q, tol, t, box, ms);
            const double el = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
            worst_ms = std::fmax(worst_ms, el);
            total_ms += el;
            ++n;
            CHECK(found, "planted root at tau %.6f not found", tau);
            if (!found) continue;
            // The rounding of the construction moves the root by ~eps.
            CHECK(t <= tau + 1e-12, "late: %.9f after the planted %.9f", t, tau);
            if (t < tau - 1e-3) ++early;
            worst_early = std::fmax(worst_early, tau - t);
            if (box.flags & ff::kExhausted) {
                ++exhausted;
                continue;
            }
            // A root to tol, or a witness within ms: the faces really are that
            // close at the reported time (the box's earliest instant, at its
            // parameter centre).
            double x[5] = {box.lo[0]}, F[3];
            for (int k = 1; k < 5; ++k) x[k] = 0.5 * (box.lo[k] + box.hi[k]);
            ff::eval_F(q, x, F);
            const double gap = std::sqrt(F[0] * F[0] + F[1] * F[1] + F[2] * F[2]);
            worst_gap = std::fmax(worst_gap, gap);
            CHECK(gap <= ((box.flags & ff::kRoot) ? 4 * tol : ms), "planted: reported at %.9f (flags %d) with a gap %.3g",
                  t, box.flags, gap);
        }
        std::printf("planted roots: %d queries, %d first contacts before the planted one (worst %.3g), "
                    "%d out of work, worst gap %.3g, %.3f ms mean, %.3f ms worst\n",
                    n, early, worst_early, exhausted, worst_gap, total_ms / n, worst_ms);
        CHECK(exhausted <= n / 20, "planted: %d of %d queries ran out of work", exhausted, n);
    }

    // ---------------------------------------------------------------- 3. curved events

    // Patch over (u, v) in [-1, 1]^2 with x, y affine in (u, v) and z = uv + z0:
    // the four corners interpolate it exactly.
    void saddle(const double xu[2], const double xv[2], double z0, double z1, TC x[2][4][3]) {
        for (int k = 0; k < 4; ++k) {
            const double uu = (k & 1) ? 1 : -1;
            const double vv = (k & 2) ? 1 : -1;
            for (int e = 0; e < 2; ++e) {
                x[e][k][0] = xu[0] * uu + xv[0] * vv;
                x[e][k][1] = xu[1] * uu + xv[1] * vv;
                x[e][k][2] = uu * vv + (e ? z1 : z0);
            }
        }
    }

    void test_face_face_event() {
        // A: z = 2x^2 - y^2 = (sqrt2 x - y)(sqrt2 x + y), static.
        // B: z = 0.5x^2 - 3y^2 + c(tau), c from -0.05 to +0.05.
        // A - B = 1.5x^2 + 2y^2 - c: they first meet at the origin, inside both,
        // at tau = 0.5, and then cut each other along an ellipse no edge crosses.
        const double r2 = std::sqrt(2.0), r3 = std::sqrt(3.0);
        ff::Query q;
        // u = sqrt2 x - y, v = sqrt2 x + y  ->  x = (u + v) / (2 sqrt2), y = (v - u) / 2
        const double au[2] = {1 / (2 * r2), -0.5}, av[2] = {1 / (2 * r2), 0.5};
        saddle(au, av, 0.0, 0.0, q.a);
        // u = x/sqrt2 - sqrt3 y, v = x/sqrt2 + sqrt3 y  ->  x = (u + v)/sqrt2, y = (v - u)/(2 sqrt3)
        const double bu[2] = {1 / r2, -1 / (2 * r3)}, bv[2] = {1 / r2, 1 / (2 * r3)};
        saddle(bu, bv, -0.05, 0.05, q.b);

        // The gap at the origin is 0.05 - 0.1 tau: within ms = 1e-2 from 0.4.
        // (These saddles curve as much as they are wide; a smaller ms costs
        // ~ curvature L^2 / ms boxes, and would need a larger queue.)
        const double ms = 1e-2;
        double t = 1;
        ff::Domain box;
        const auto c0 = std::chrono::steady_clock::now();
        const bool found = solve(q, 1e-8, t, box, ms);
        const double us = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - c0).count();
        CHECK(found, "face-face: the saddles' contact was not found");
        CHECK(t <= 0.5 && t > 0.39, "face-face: time %.9f, expected after the gap reaches ms (0.4), before 0.5", t);
        CHECK(box.flags & ff::kWitness, "face-face: accepted by %d, expected a witness", box.flags);
        ff::Feature fa, fb;
        int ia, ib;
        ff::unpack_class(ff::contact_class(q, box), fa, ia, fb, ib);
        CHECK(fa == ff::FACE && fb == ff::FACE, "face-face: named %d/%d, expected face/face", fa, fb);
        std::printf("face-face event: t = %.9f (gap within %.0e), %.1f us\n", t, ms, us);

        // The vertices and edges never come near: the closest corner of either
        // patch stays well clear of the other.
        double clear = 1e30;
        for (int k = 0; k < 4; ++k) {
            for (int e = 0; e < 2; ++e) {
                const double x = q.a[e][k][0], y = q.a[e][k][1], z = q.a[e][k][2];
                clear = std::fmin(clear, std::fabs(z - (0.5 * x * x - 3 * y * y + (e ? 0.05 : -0.05))));
            }
        }
        CHECK(clear > 0.1, "face-face scene: A's corners come within %.3g of B", clear);

        // Static: overlapping at c = +0.01 they intersect, at c = -0.01 they do not.
        for (int sgn = -1; sgn <= 1; sgn += 2) {
            ff::Query s;
            saddle(au, av, 0.0, 0.0, s.a);
            saddle(bu, bv, 0.01 * sgn, 0.01 * sgn, s.b);
            ff::prepare(s, 1e-8, 0.0, 0.0);
            ff::Domain sb;
            const ff::Intersection r = ff::find_intersection(s, kDepth, g_stack.data(), sb);
            CHECK(r == (sgn > 0 ? ff::kIntersects : ff::kClear), "static saddles at c = %+.2f: result %d", 0.01 * sgn, r);
        }
    }

    void test_edge_face_event() {
        // B: the saddle z = c x y over [-1, 1]^2, static. Along y = -x it is
        // z = -c x^2, highest (0) at the centre.
        // A: a vertical quad whose bottom edge runs along y = -x for |x| <= 0.9
        // at height h(tau) = 0.5 - tau: the edge's middle meets B at tau = 0.5,
        // its ends (where B is at -0.81 c) never do, and it stays inside B's
        // footprint, so no edge of B is crossed.
        const double c = 1.0;
        ff::Query q;
        const double xu[2] = {1, 0}, xv[2] = {0, 1};
        saddle(xu, xv, 0.0, 0.0, q.b);
        for (int k = 0; k < 4; ++k) q.b[0][k][2] *= c, q.b[1][k][2] *= c;
        for (int e = 0; e < 2; ++e) {
            const double h = e ? -0.5 : 0.5;
            const double ends[2][2] = {{-0.9, 0.9}, {0.9, -0.9}};
            for (int k = 0; k < 4; ++k) {
                const int along = k & 1;  // s
                const int up = (k >> 1) & 1;  // t
                q.a[e][k][0] = ends[along][0];
                q.a[e][k][1] = ends[along][1];
                q.a[e][k][2] = h + up * 1.0;
            }
        }
        const double ms = 1e-3;
        double t = 1;
        ff::Domain box;
        const bool found = solve(q, 1e-8, t, box, ms);
        CHECK(found, "edge-face: the edge's contact was not found");
        CHECK(t <= 0.5 && t > 0.499 - 1e-4, "edge-face: time %.9f, expected after the gap reaches ms (0.499), before 0.5",
              t);
        CHECK(box.flags & ff::kWitness, "edge-face: accepted by %d, expected a witness", box.flags);
        ff::Feature fa, fb;
        int ia, ib;
        ff::unpack_class(ff::contact_class(q, box), fa, ia, fb, ib);
        CHECK(fa == ff::EDGE && ia == 0 && fb == ff::FACE, "edge-face: named %d (%d) / %d, expected A's edge 0 / face",
              fa, ia, fb);
        std::printf("edge-face event: t = %.9f\n", t);
    }

    void test_vertex_first() {
        // A flat square tilted about its diagonal falls onto a flat square: its
        // corner 0 hits B's interior first, transversally, at tau = 0.5.
        ff::Query q;
        for (int e = 0; e < 2; ++e) {
            const double drop = e ? -0.5 : 0.5;
            for (int k = 0; k < 4; ++k) {
                const double s = (k & 1) ? 1 : 0, t = (k & 2) ? 1 : 0;
                q.a[e][k][0] = -0.3 + 0.6 * s;
                q.a[e][k][1] = -0.3 + 0.6 * t;
                q.a[e][k][2] = drop + 0.2 * (s + t);
                q.b[e][k][0] = -1 + 2 * s;
                q.b[e][k][1] = -1 + 2 * t;
                q.b[e][k][2] = 0;
            }
        }
        double t = 1;
        ff::Domain box;
        const bool found = solve(q, 1e-8, t, box, 0.0);
        CHECK(found && t <= 0.5 && t > 0.5 - 1e-6, "vertex-first: time %.12f, expected 0.5", t);
        CHECK(box.flags & ff::kRoot, "vertex-first: accepted by %d, expected a root", box.flags);
        ff::Feature fa, fb;
        int ia, ib;
        ff::unpack_class(ff::contact_class(q, box), fa, ia, fb, ib);
        CHECK(fa == ff::VERTEX && ia == 0 && fb == ff::FACE, "vertex-first: named %d (%d) / %d, expected A's vertex 0 / face",
              fa, ia, fb);
        // The same with a witness distance: found earlier, named the same.
        const bool found2 = solve(q, 1e-8, t, box, 1e-3);
        ff::unpack_class(ff::contact_class(q, box), fa, ia, fb, ib);
        CHECK(found2 && t <= 0.5 && t > 0.499 - 1e-4 && fa == ff::VERTEX && ia == 0 && fb == ff::FACE,
              "vertex-first with a witness: t %.9f, named %d (%d) / %d", t, fa, ia, fb);
    }

    // ------------------------------------------------- 3b. starting within ms

    // Two parallel squares 1e-3 apart, ten times closer than the witness
    // distance. A fixed witness would report 0 whatever the motion; the
    // relative one (half the start distance) reports nothing when they part,
    // and the time the gap halves when they close.
    void test_close_start() {
        for (const double closing : {-0.5e-3, 2e-3}) {  // gap at the end: 1.5e-3, then -1e-3 (contact at 0.5)
            ff::Query q;
            for (int e = 0; e < 2; ++e) {
                for (int k = 0; k < 4; ++k) {
                    const double s = (k & 1) ? 1 : 0, t = (k & 2) ? 1 : 0;
                    q.a[e][k][0] = -0.5 + s;
                    q.a[e][k][1] = -0.5 + t;
                    q.a[e][k][2] = 1e-3 - (e ? closing : 0.0);
                    q.b[e][k][0] = -0.6 + 1.2 * s;
                    q.b[e][k][1] = -0.6 + 1.2 * t;
                    q.b[e][k][2] = 0;
                }
            }
            double t = 1;
            ff::Domain box;
            const bool found = solve(q, 1e-8, t, box, 1e-2);
            if (closing < 0) {
                CHECK(!found, "parting from 1e-3: reported %.9f, expected no contact", t);
            } else {
                // Contact at 0.5, the gap halved at 0.25: the time is between (the witness
                // only accepts boxes the search could not exclude).
                CHECK(found && t > 0.2 && t <= 0.5, "closing from 1e-3: reported %.9f, expected in (0.2, 0.5]", t);
            }
            std::printf("  start 1e-3 apart, %s: %s %.6f\n", closing < 0 ? "parting" : "closing", found ? "contact" : "none", t);
        }
    }

    // ---------------------------------------------------------------- 4. no contact

    void test_no_contact() {
        std::mt19937 rng(3);
        std::uniform_real_distribution<double> p01(0, 1);
        int false_hits = 0;
        for (int it = 0; it < 500; ++it) {
            ff::Query q;
            const double ca[3] = {0, 0, 0}, cb[3] = {0, 0, 2.0};
            random_patch(rng, 1.0, 0.1, ca, q.a);
            random_patch(rng, 1.0, 0.1, cb, q.b);
            double t = 1;
            ff::Domain box;
            false_hits += solve(q, 1e-6, t, box);
        }
        CHECK(false_hits == 0, "separated patches: %d reported contacts", false_hits);

        // Parallel, tilted, at a small gap, sliding: the case a contact solve
        // makes most of. It must be rejected, and quickly.
        const double gap = 4e-3;
        const double n[3] = {1 / std::sqrt(3.0), 1 / std::sqrt(3.0), 1 / std::sqrt(3.0)};
        const double e1[3] = {1 / std::sqrt(2.0), -1 / std::sqrt(2.0), 0};
        const double e2[3] = {n[1] * e1[2] - n[2] * e1[1], n[2] * e1[0] - n[0] * e1[2], n[0] * e1[1] - n[1] * e1[0]};
        ff::Query q;
        for (int k = 0; k < 4; ++k) {
            const double s = (k & 1) ? 0.5 : -0.5, t = (k & 2) ? 0.5 : -0.5;
            for (int e = 0; e < 2; ++e)
                for (int d = 0; d < 3; ++d) {
                    q.a[e][k][d] = s * e1[d] + t * e2[d];
                    q.b[e][k][d] = (s + 0.3 + 0.2 * e) * e1[d] + (t - 0.2) * e2[d] + gap * n[d];
                }
        }
        double t = 1;
        ff::Domain box;
        const auto t0 = std::chrono::steady_clock::now();
        const bool hit = solve(q, 1e-6, t, box);
        const double us = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count();
        CHECK(!hit, "parallel faces at a gap: reported a contact at %.6f", t);
        std::printf("parallel faces at a gap: %s in %.1f us\n", hit ? "HIT" : "clear", us);
    }

    // ---------------------------------------------------------------- 5. scale

    void test_scale() {
        std::mt19937 rng(5);
        int bad = 0;
        for (int it = 0; it < 200; ++it) {
            ff::Query q0;
            const double tau = planted(rng, q0);
            double ref = -1;
            for (double sc : {1.0, 1e-3, 1e3}) {
                ff::Query q = q0;
                for (int e = 0; e < 2; ++e)
                    for (int k = 0; k < 4; ++k)
                        for (int d = 0; d < 3; ++d) q.a[e][k][d] *= sc, q.b[e][k][d] *= sc;
                double t = 1;
                ff::Domain box;
                const bool f = solve(q, 1e-6 * sc, t, box);
                if (!f || t > tau + 1e-9) ++bad;
                if (sc == 1.0) ref = t;
                else if (std::fabs(t - ref) > 1e-6) ++bad;
            }
        }
        CHECK(bad == 0, "scale: %d queries changed with the scene's size", bad);
    }

    // ---------------------------------------------------------------- 7. arrays

    void test_narrow_phase_arrays() {
        // Two quads per patch above, as node arrays: the saddles (contact at 0.5)
        // and a separated copy.
        const double r2 = std::sqrt(2.0), r3 = std::sqrt(3.0);
        const double au[2] = {1 / (2 * r2), -0.5}, av[2] = {1 / (2 * r2), 0.5};
        const double bu[2] = {1 / r2, -1 / (2 * r3)}, bv[2] = {1 / r2, 1 / (2 * r3)};
        TC A[2][4][3], B[2][4][3];
        saddle(au, av, 0.0, 0.0, A);
        saddle(bu, bv, -0.05, 0.05, B);

        const int nn = 16;
        std::vector<double> x0[3], x1[3];
        for (int d = 0; d < 3; ++d) x0[d].resize(nn), x1[d].resize(nn);
        for (int k = 0; k < 4; ++k)
            for (int d = 0; d < 3; ++d) {
                x0[d][k] = A[0][k][d], x1[d][k] = A[1][k][d];
                x0[d][4 + k] = B[0][k][d], x1[d][4 + k] = B[1][k][d];
                x0[d][8 + k] = A[0][k][d] + (d == 2 ? 10 : 0), x1[d][8 + k] = A[1][k][d] + (d == 2 ? 10 : 0);
                x0[d][12 + k] = B[0][k][d] + (d == 2 ? 13 : 0), x1[d][12 + k] = B[1][k][d] + (d == 2 ? 13 : 0);
            }
        double* p0[3] = {x0[0].data(), x0[1].data(), x0[2].data()};
        double* p1[3] = {x1[0].data(), x1[1].data(), x1[2].data()};
        std::vector<int> q[4];
        for (int k = 0; k < 4; ++k) q[k] = {k, 4 + k, 8 + k, 12 + k};
        int* quads[4] = {q[0].data(), q[1].data(), q[2].data(), q[3].data()};
        const int fa[2] = {0, 2}, fb[2] = {1, 3};
        double toi[2];
        uint8_t mask[2];
        const double ms = 1e-2;
        narrow_phase_ff<double, int>(2, fa, fb, p0, p1, 1, quads, 1.0, toi, mask, kDepth, 1e-8, ms, ToiOutput::PerPair);
        CHECK(toi[0] <= 0.5 && toi[0] > 0.39, "arrays: pair 0 at %.9f", toi[0]);
        CHECK(toi[1] == 1.0 && mask[1] == ff::kNoContact, "arrays: pair 1 at %.9f", toi[1]);
        CHECK(mask[0] == ff::pack_class(ff::FACE, 0, ff::FACE, 0), "arrays: pair 0 class %02x, expected face/face", mask[0]);
        double earliest = 0;
        narrow_phase_ff<double, int>(2, fa, fb, p0, p1, 1, quads, 1.0, &earliest, nullptr, kDepth, 1e-8, ms);
        CHECK(earliest == toi[0], "arrays: earliest %.9f vs per pair %.9f", earliest, toi[0]);

        // Static at the start of the step: neither pair intersects; at its end, pair 0 does.
        uint8_t hit[2];
        ptrdiff_t unknown = -1;
        const ptrdiff_t at_start = narrow_phase_ff_static<double, int>(2, fa, fb, p0, 1, quads, hit, kDepth, 1e-8, &unknown);
        CHECK(at_start == 0 && unknown == 0, "static at the start: %td intersections, %td undecided", at_start, unknown);
        const ptrdiff_t at_end = narrow_phase_ff_static<double, int>(2, fa, fb, p1, 1, quads, hit, kDepth, 1e-8, &unknown);
        CHECK(at_end == 1 && hit[0] == ff::kIntersects && unknown == 0, "static at the end: %td intersections, pair 0 %d",
              at_end, hit[0]);

        // float storage: the time is rounded down.
        std::vector<float> f0[3], f1[3];
        for (int d = 0; d < 3; ++d) {
            f0[d].assign(x0[d].begin(), x0[d].end());
            f1[d].assign(x1[d].begin(), x1[d].end());
        }
        float* g0[3] = {f0[0].data(), f0[1].data(), f0[2].data()};
        float* g1[3] = {f1[0].data(), f1[1].data(), f1[2].data()};
        float ftoi[2];
        narrow_phase_ff<float, int>(2, fa, fb, g0, g1, 1, quads, 1.0f, ftoi, mask, kDepth, 1e-8f, 1e-2f,
                                    ToiOutput::PerPair);
        CHECK(ftoi[0] <= 0.5f && ftoi[0] > 0.39f && ftoi[1] == 1.0f, "float arrays: %.9f %.9f", ftoi[0], ftoi[1]);
    }

}  // namespace

int main() {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    test_rounding_bound();
    test_planted_roots();
    test_face_face_event();
    test_edge_face_event();
    test_vertex_first();
    test_close_start();
    test_no_contact();
    test_scale();
    test_narrow_phase_arrays();
    if (failures) {
        std::printf("%d failures\n", failures);
        return EXIT_FAILURE;
    }
    std::printf("all passed\n");
    return EXIT_SUCCESS;
}
