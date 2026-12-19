# Wind Models

Wind models represent turbine aerodynamics, drivetrain dynamics, and control.

## Conventions

The `tspeed`, `speed`, and `speedref` signals carry turbine, generator, and
reference speed deviations from rated speed. The corresponding per-unit speeds
are $1+\omega_\mathrm{t}$, $1+\omega$, and $1+\omega^\mathrm{ref}$.
Positive mechanical power drives the shaft. Positive electrical power supplies
the network. Power signals use the system base. Pitch is in degrees.
`windspeed` is in m/s.

## Types

- [Aerodynamics](Aerodynamics/README.md): Wind speed, turbine speed, and pitch
- [WTGARA](WTGARA/README.md): Pitch-based aerodynamics
- [WTGPTB](WTGPTB/README.md): Pitch control
- [WTGTA](WTGTA/README.md): Two-mass drivetrain
- [WTGTB](WTGTB/README.md): Drivetrain emulation
- [WTGTRQA](WTGTRQA/README.md): Torque control

## Configurations

Component                                           | Type 3  | Type 4           | Wind-speed input (either type)
----------------------------------------------------|---------|------------------|-------------------------------
[Converter](../Converter/README.md)                 | REGCB   | REGCB            | REGCB
[Electrical control](../Controller/REECE/README.md) | REECE   | REECE            | REECE
[Plant control](../Controller/REPCE/README.md)      | REPCE   | REPCE            | REPCE
Aerodynamics                                        | WTGARA  | None             | Aerodynamics
Pitch control                                       | WTGPTB  | None             | WTGPTB
Drivetrain                                          | WTGTA   | WTGTB (optional) | WTGTA
Torque control                                      | WTGTRQA | None             | WTGTRQA

WTGTRQA supplies the REECE power reference when present. Otherwise REPCE
supplies it directly. Enable the REECE speed multiplier only with WTGTB.
