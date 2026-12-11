#ifndef STEER_COLUMNCOOLING_H_
#define STEER_COLUMNCOOLING_H_

// The surface cooling rate of the time-marching column (init.column_stability = surface_cooling, ColumnGuess.H)
// whose held column ends at a requested Obukhov length (init.column_mol, init.column_finish = hold_theta), after
// amrTerrain's molLengthFromCoolingRate.
//
// L falls as the cooling strengthens, steeply near the collapse of the stable layer, and past it the column has no
// Monin-Obukhov solution at its surface. The search works in x = ln(-rate) (rate in K/h, negative) and
// f = ln(L / L_t). It starts at -0.25 K/h (GABLS1's rate). Until both signs of f are seen it steps x up (L too long:
// cool more) by f, at least ln 1.25 and at most ln 2, or down (L too short, or a collapse: cool less) by |f|, at
// least ln 2. With a bracket it takes regula falsi steps (the Illinois variant: when the same end moves twice in a row
// the other end's f is halved), which stay inside the bracket; where the short end is a collapse (f unknown) it
// bisects in x, and fails, naming the smallest L reached, once that bracket is narrower than 1e-3 in x (the requested
// length is more stable than the column reaches before it collapses). It stops when |L / L_t - 1| < rtol; the last try is the accepted one (the caller's column state is
// that try's). It fails, with a message, when a try is not stable (L not finite and > 0, not a collapse), when x
// leaves [ln rate_min, ln rate_max], or after max_tries tries.

#include <functional>
#include <string>

namespace steer {

//! One try of the search: the held column's Obukhov length for a rate, or a collapse (no Monin-Obukhov solution at
//! the surface during the march or the steady finish: the cooling is too strong for the wind).
struct CoolingTry
{
    bool collapsed{false};
    double L{0};   //!< m; > 0 stable
};

struct CoolingSearch
{
    bool ok{false};
    double rate{0};   //!< K/h of the last try
    double L{0};      //!< m, the last try's (0 after a collapse)
    int tries{0};
    std::string message;   //!< why it failed (empty when ok)
};

CoolingSearch find_cooling_rate (const std::function<CoolingTry(double)>& L_of_rate, double target_L, double rtol = 0.02,
                                 int max_tries = 25, double rate0 = -0.25, double rate_min = 1.0e-3, double rate_max = 10.0);

} // namespace steer

#endif
