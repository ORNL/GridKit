# Wind Models

Wind models represent turbine aerodynamics, drivetrain dynamics, and control.

## Conventions

The `tspeed`, `speed`, and `speedref` signals carry turbine, generator, and
reference speed deviations from rated speed. The corresponding per-unit speeds
are $1+\omega_\mathrm{t}$, $1+\omega$, and $1+\omega^\mathrm{ref}$.
Positive mechanical power drives the shaft. Positive electrical power supplies
the network. Power signals use the system base. Pitch is in degrees.

## Types

- [WTGARA](WTGARA/README.md): Aerodynamics
- [WTGPTB](WTGPTB/README.md): Pitch control
- [WTGTA](WTGTA/README.md): Two-mass drivetrain
- [WTGTB](WTGTB/README.md): Drivetrain emulation
- [WTGTRQA](WTGTRQA/README.md): Torque control

## Configurations

Component          | Type 3  | Type 4
-------------------|---------|-----------------
[Converter](../Converter/README.md) | REGCB | REGCB
[Electrical control](../Controller/REECE/README.md) | REECE | REECE
[Plant control](../Controller/REPCE/README.md) | REPCE | REPCE
Aerodynamics       | WTGARA  | None
Pitch control      | WTGPTB  | None
Drivetrain         | WTGTA   | WTGTB (optional)
Torque control     | WTGTRQA | None

For Type 3, WTGTRQA supplies the power reference to REECE. For Type 4,
REPCE supplies it directly. Enable the REECE speed multiplier only for
Type 4 with drivetrain emulation.
