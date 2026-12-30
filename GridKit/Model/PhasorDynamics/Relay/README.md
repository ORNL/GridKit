# Relay Models

Relays measure network quantities and issue breaker commands.

## Types

- [DefiniteTimeRelay](DefiniteTimeRelay/README.md): Definite-time relay with optional lockout
- [DISTRELAY](DISTRELAY/README.md): Distance relay
- [GP1](GP1/README.md): Generator protection
- [GP2](GP2/README.md): Generator protection with an alarm-only option
- [GP3](GP3/README.md): Generator protection with loss-of-field and volts-per-hertz elements
- [InverseTimeRelay](InverseTimeRelay/README.md): Inverse-time overcurrent relay with lockout
- [LHFRT](LHFRT/README.md): Low and high frequency ride-through
- [LHVRT](LHVRT/README.md): Low and high voltage ride-through
- [LOCTI](LOCTI/README.md): Inverse-time overcurrent relay with a time table
- [LSDT1](LSDT1/README.md): Underfrequency load shedding, three stages
- [LSDT2](LSDT2/README.md): Undervoltage load shedding, three stages
- [LSDT9](LSDT9/README.md): Underfrequency load shedding, nine stages
- [OOSLEN](OOSLEN/README.md): Out-of-step relay
- [TIOCRS](TIOCRS/README.md): Inverse-time overcurrent relay with standard curves
- [TLIN1](TLIN1/README.md): Definite-time underfrequency or undervoltage relay

## Elements

ID[^device-numbers] | Short Name | Long Name                | Model
--------------------|------------|--------------------------|------------------
27                  | UV         | Undervoltage             | DefiniteTimeRelay
50                  | OC         | Overcurrent              | DefiniteTimeRelay
51                  | TOC        | Inverse-time overcurrent | InverseTimeRelay
59                  | OV         | Overvoltage              | DefiniteTimeRelay
81O                 | OF         | Overfrequency            | DefiniteTimeRelay
81U                 | UF         | Underfrequency           | DefiniteTimeRelay

[^device-numbers]: [IEEE Std C37.2-2022, *IEEE Standard for Electrical Power System Device Function Numbers, Acronyms, and Contact Designations*](https://standards.ieee.org/ieee/C37.2/6043/).
