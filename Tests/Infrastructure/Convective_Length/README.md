# Convective_Length

## Purpose
`turb.convective` (`Source/ConvectiveLength.H`, `docs/turbulence_model.rst`) in a run: the level builds the length cap
and the production of k from the depth map and the ground's heat flux, the closure uses them, and the option's needs
(a ground with a heat flux, a held θ, gravity) abort naming the mode. The closed forms at each cell are unit tests
(`ConvectiveLength.*`).

## Files
| File | Role |
|---|---|
| `inputs_convective_length` | Periodic column, 8 x 8 x 16 cells in four boxes, two sequenced levels, 25 iterations a level, with the recommended setting's `turb.nut_relax = 0.5` and a 30 m length cap (no upwind blend: a 25-iteration periodic column does not need it). The option, the held θ, the surface and gravity are given on the command line. |
| `zi.xyq` | The layer's depth (`x y zi`, m) at the 64 column centres: 250 + 10 i + 5 j, so 250 m to 355 m. |

## Data and acknowledgements
No external data: the depth map and the heat flux (0.1 K m/s) are made up for the test.

## How to run
```bash
ctest --test-dir <build> -R convective --output-on-failure
```

## Expected Results
With g = 9.81 m/s², θ0 = 300 K and q = 0.1 K m/s, the production at the first cell centre (12.5 m) of the deepest
column is (g/θ0) q (1 − 1.2 × 12.5/355) = 0.003132 m²/s³: `convective_length_balance` matches
`added production of k up to 0.00313` and `zi 250 to 355 m` in the log. `convective_length_fraction` matches
`length cap 45 to 63.9 m` (0.18 × 250 and 0.18 × 355). `convective_length_changes_the_run` compares the plotfiles of
the runs with and without the option and fails on purpose: they differ. Each `abort_*` test matches its message.

## CTest
`convective_length_clean`, `convective_length_none`, `convective_length_balance`, `convective_length_fraction`,
`convective_length_changes_the_run` (fails on purpose), `abort_convective_needs_heat_flux`,
`abort_convective_needs_frozen_theta`, `abort_convective_needs_gravity`; the input checks on another deck:
`abort_convective_value`, `abort_convective_needs_map`, `abort_convective_fraction_range`.
