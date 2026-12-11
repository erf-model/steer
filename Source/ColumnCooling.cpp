#include "ColumnCooling.H"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace steer {

CoolingSearch find_cooling_rate (const std::function<CoolingTry(double)>& L_of_rate, double target_L, double rtol,
                                 int max_tries, double rate0, double rate_min, double rate_max)
{
    CoolingSearch s;
    char msg[384];
    // The ends of the bracket: lo has L too long (f > 0, cool more), hi too short (f < 0) or a collapse.
    bool have_lo = false, have_hi = false, hi_collapsed = false;
    bool lo_unstable = false;   // lo is a neutral or unstable column (L = inf or < 0): f = +inf
    double lo_x = 0, lo_f = 0, hi_x = 0, hi_f = 0;
    double lo_f_raw = 0;   // lo's f before any Illinois halving
    int side = 0;   // the end that moved last: +1 lo, -1 hi (Illinois)
    double x = std::log(-rate0);
    const double x_min = std::log(rate_min), x_max = std::log(rate_max);
    for (int it = 0; it < max_tries; ++it) {
        const double rate = -std::exp(x);
        const double s_x = x;   // this try's ln(-rate)
        const CoolingTry t = L_of_rate(rate);
        s.tries = it + 1;
        s.rate = rate;
        s.L = t.collapsed ? 0.0 : t.L;
        if (t.collapsed) {
            have_hi = true; hi_collapsed = true; hi_x = x; hi_f = 0; side = -1;
        } else {
            if (!(t.L > 0 && std::isfinite(t.L))) {
                // A neutral or unstable column (the surface not yet cooler than the air): cool more.
                if (t.L != t.L) {
                    std::snprintf(msg, sizeof(msg), "the column at a cooling rate of %.4g K/h gave no Obukhov length", rate);
                    s.message = msg;
                    return s;
                }
                have_lo = true; lo_unstable = true; lo_x = x; lo_f = 0; lo_f_raw = 0; side = 1;
            }
        }
        if (!t.collapsed && t.L > 0 && std::isfinite(t.L)) {
            const double f = std::log(t.L / target_L);
            if (std::abs(t.L / target_L - 1.0) < rtol) {
                s.ok = true;
                return s;
            }
            if (f > 0) {
                if (side == 1 && have_hi && !hi_collapsed) { hi_f *= 0.5; }
                have_lo = true; lo_unstable = false; lo_x = x; lo_f = f; lo_f_raw = f; side = 1;
            } else {
                if (side == -1 && have_lo) { lo_f *= 0.5; }
                have_hi = true; hi_collapsed = false; hi_x = x; hi_f = f; side = -1;
            }
        }
        if (!have_lo) {          // too short or collapsed everywhere so far: cool less
            x -= std::max(hi_collapsed ? 0.0 : std::abs(hi_f), std::log(2.0));
        } else if (!have_hi) {   // too long (or not stable) everywhere so far: cool more
            x += lo_unstable ? std::log(2.0) : std::min(std::max(lo_f, std::log(1.25)), std::log(2.0));
        } else if (lo_unstable) {   // not stable at lo: bisect (no length to interpolate)
            if (hi_collapsed && hi_x - lo_x < 1.0e-3) {
                std::snprintf(msg, sizeof(msg), "the column goes from not stable at %.4g K/h to no Monin-Obukhov solution at "
                              "%.4g K/h: no cooling rate gives a stable column; a stronger wind", -std::exp(lo_x), -std::exp(hi_x));
                s.message = msg;
                return s;
            }
            x = 0.5 * (lo_x + hi_x);
        } else if (hi_collapsed) {
            // The bracket has closed on the collapse with L still too long: the requested length is more stable than
            // the column reaches.
            if (hi_x - lo_x < 1.0e-3) {
                std::snprintf(msg, sizeof(msg), "L = %g m is more stable than this column reaches: its smallest L is about %g m, "
                              "at %.4g K/h, beyond which the surface has no Monin-Obukhov solution; a larger L or a stronger wind",
                              target_L, target_L * std::exp(lo_f_raw), -std::exp(lo_x));
                s.message = msg;
                return s;
            }
            x = 0.5 * (lo_x + hi_x);
        } else {
            x = lo_x - lo_f * (hi_x - lo_x) / (hi_f - lo_f);
        }
        if (!(x >= x_min && x <= x_max)) {
            // Past a limit of the range: try the limit itself once, unless this try was it.
            const double x_lim = x < x_min ? x_min : x_max;
            if (std::abs(s_x - x_lim) > 1.0e-12) {
                x = x_lim;
            } else {
                std::snprintf(msg, sizeof(msg), "L = %g m needs a cooling rate outside %g to %g K/h (the try at %.4g K/h gave %s)",
                              target_L, rate_min, rate_max, rate,
                              t.collapsed ? "a collapse" : (std::to_string(t.L) + " m").c_str());
                s.message = msg;
                return s;
            }
        }
    }
    std::snprintf(msg, sizeof(msg), "no cooling rate in %d tries gives L = %g m within %g %% (the last try %.4g K/h gave %s)",
                  max_tries, target_L, 100 * rtol, s.rate, s.L != 0 ? (std::to_string(s.L) + " m").c_str() : "a collapse");
    s.message = msg;
    return s;
}

} // namespace steer
