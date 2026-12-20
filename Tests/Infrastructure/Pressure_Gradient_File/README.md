# Pressure_Gradient_File

## Purpose
`forcing.pressure_gradient_file` (`Source/PressureGradientField.H`, `docs/inputs.rst`) in a run: a file that holds
one force in every cell gives the plotfile of the constant force `forcing.pressure_gradient` to the last bit, the log
names the file and its range, and a file of another mesh, a missing file and the option's refusals abort naming the
key. The values at each cell and face are unit tests (`PressureGradientField.*`,
`Residual.PressureGradientFieldIsTheConstantForceWhenUniform`).

## Files
| File | Role |
|---|---|
| `inputs_pressure_gradient_file` | Periodic column, 8 x 8 x 16 cells in four boxes, 25 iterations with the recommended setting's `turb.nut_relax = 0.5` and a 30 m length cap (no upwind blend: a 25-iteration periodic column does not need it). The force is given on the command line. |
| `make_pressure_gradient_file.py` | Writes a file with one force in every cell. It also shows the file's layout. |

## Data and acknowledgements
No external data: the force is made up for the test.

## How to run
```bash
ctest --test-dir <build> -R pressure_gradient_file --output-on-failure
```

## Expected Results
`pressure_gradient_file_matches_constant` finds no difference between the two plotfiles (fcompare's tolerances are
zero). `pressure_gradient_file_run` logs `forcing.pressure_gradient_file = pg.bin: F_x 0.0001225 to 0.0001225`.
Each `abort_*` test matches its message.

## CTest
`pressure_gradient_file_clean`, `pressure_gradient_file_make`, `pressure_gradient_file_constant`,
`pressure_gradient_file_run`, `pressure_gradient_file_matches_constant`, `abort_pressure_gradient_file_shape`,
`abort_pressure_gradient_file_missing`, `abort_pressure_gradient_file_hierarchy`,
`abort_pressure_gradient_file_column_guess`, `abort_pressure_gradient_file_column_inflow`,
`abort_pressure_gradient_file_nests`, `abort_pressure_gradient_file_buildings`,
`abort_pressure_gradient_file_abl_drive`, `abort_pressure_gradient_file_immersed`.
