# Grid Dynamics case format specification

Adam Birchfield, Texas A&M University, 2/28/2025
Version 0.2

## Overview

This document describes a data format for grid dynamics cases intended to
be used in the SciDAC-OE project "Next-Generation Grid Simulations". The
format is designed first for implementation as UTF-8 encoded JSON but may
also be encoded as [MessagePack](https://msgpack.org).

### Goals

-   Simplicity both of user understanding and of software
    implementation.

-   Flexible to handle various kinds of power system dynamics models
    including phasor dynamics (PD), electromagnetic transients (EMT)
    and hybrid models of the two.

-   Conformity, as much as possible, to the style and formulations of
    commercial software formats.

-   Extensible to be able to add many different kinds of nodes and
    device classes.

-   Self-describing, by explicitly labeling parameters.

-   Backward compatibility. Newer software should always be able to read
    older files. When possible, also have forward compatibility where
    older software can read newer files as long as they do not contain
    newly added or modified devices.

## Format

The root object contains `header`, `params`, `buses`, and `devices`, and may
also contain `signals`, `monitors` and `subsystems`. `header` contains
information about the case, `params` contains system-wide parameters, `buses`
is an array of electrical buses, and `devices` is an array of system devices.

### Header

Contained in the `header` key is an object with the following items:

   Name              | Value
 --------------------|-------------------------------------------------------
  `format_version`   | Number `0.2`
  `format_revision`  | Integer `0`
  `case_name`        | A string containing the name of the case
  `case_date_time`   | Optional string in the ISO 8601 format indicating a datetime associated with the case. Including a time is optional, but if one is specified, it is recommended that a UTC offset be included.
  `case_description` | A string with more specific description of what is modeled in the case
  `case_comments`    | A string with additional notes as needed

### System Parameters

Contained in the `params` key is an object with the following items:

  Name        | Value
  ------------|-------------------------------------------------------
  `freq_base` | A floating point value indicating the system frequency base in hertz (Hz). This is commonly 60 Hz
  `va_base`   | A floating point value indicating the system power base in volt-amperes (VA). This is commonly 100e6 VA

### Monitors

Contained in the `monitors` key is an array of objects, each of which describes
an output for monitored variables (those listed in the `mon` field of a
[bus](#buses) or [device](#devices). The following fields are supported:

  Name               | Description
  -------------------|------------------------------------------------------
  `file_name`        | Optional string indicating output file name. If omitted, `stdout` is used.
  `format`           | One of { "CSV", "JSON", "YAML" } (case-insensitive)
  `delim`            | Optional string specifying delimiter to use for CSV output (default is `","`).

__NOTE__: If `monitors` entry is omitted entirely, you will get the default CSV
output to `stdout`. If you wish to change the console output format, use an
entry here without the `file_name` field. For example:
```json
  "monitors": [ { "format": "YAML" } ]
```

### Buses

Contained in the `buses` key is an array of objects, each of which represent
a bus and has the following fields:

  Name               | Description
  -------------------|------------------------------------------------------
  `number`           | Unique non-negative integer identifying the bus
  `class`            | A string indicating the class of node. See the table below for more information
  `name`             | String containing the name of the node. This may be empty or non-unique. Only ASCII letters, digits, spaces, `_`, `.` and `-` are allowed
  `params`           | Object mapping bus parameter names to values. Supported parameter: `kv`, the bus voltage base in kV.
  `mon`              | Optional array of variables to monitor. See the bus classes below.
  `extension`        | Optional field containing an object with implementation-defined keys

#### Bus classes

As of the current version and revision, the following bus classes are
specified:

  Bus class          | Description                                                | Monitor variables
  -------------------|------------------------------------------------------------|-------------------------
  `Bus`              | Positive-sequence, AC phasor domain bus                    | `Vr`, `Vi`, `Vm`, `Va`
  `BusInfinite`      | Positive-sequence, AC phasor domain bus with fixed voltage | `Vr`, `Vi`, `Vm`, `Va`

Set initial bus voltages in the [state file](STATE.md#bus).
Without a state file, these buses start at `Vr = 1.0`, `Vi = 0.0`.

### Signals

Contained in the `signals` key is an array of objects, each of which represent
a signal and has the following fields:

  Name               | Description
  -------------------|------------------------------------------------------
  `signal_id`        | Unique non-negative integer identifying the signal
  `name`             | String containing the name or description of the signal. This may be empty or non-unique

All interactions with signals are handled by `devices`, which reference signals via `signal_id`

### Devices

Contained in the `devices` section is an array of objects, each of which
represent a device and has the following fields:

  Name              | Description
  ------------------|------------------------------------------------------
  `class`           | A string indicating the class of device. See the table below for more information
  `ports`           | An object mapping the device's port names to associated bus numbers or signal IDs
  `id`              | A string disambiguating the device from others of the same `class`. It must be unique per `class` across the whole hierarchy, since lookups and events (e.g. branch outages) find devices by `class` and `id`. Only ASCII letters, digits, spaces, `_`, `.` and `-` are allowed
  `params`          | An object mapping initialization parameters to Boolean or numerical values
  `mon`             | Optional field, which is an array specifying variables to record in an output channel
  `extension`       | Optional field containing an object with implementation-defined keys

For more information, see the detailed documentation for each device class containing equations, electrical bus configuration, and signal inlets/outlets specifications.

#### Device classes

As of the current version and revision, the following device classes
are specified:

  Device class | Description
  -------------|------------
  [Branch](Branch/README.md) | algebraic pi model for a line or off-nominal transformer branch
  [LoadZ](Load/LoadZ/README.md) | Constant-impedance load model
  [LoadZIP](Load/LoadZIP/README.md) | ZIP load model
  [Cim5](Load/CIM5/README.md) | the CIM5 induction motor load model
  [Dlight](Load/DLIGHT/README.md) | the DLIGHT discharge lighting load model
  [Extl](Load/EXTL/README.md) | the EXTL load restoration model
  [Ieel](Load/IEEL/README.md) | the IEEL exponential load model
  [Ldfr](Load/LDFR/README.md) | the LDFR frequency-dependent load model
  [Wscc](Load/WSCC/README.md) | the WSCC voltage- and frequency-dependent load model
  [Genrou](SynchronousMachine/GENROU/README.md) | 6th order machine model
  [Gensal](SynchronousMachine/GENSAL/README.md) | 5th order salient-pole machine model
  [GenClassical](SynchronousMachine/GenClassical/README.md) | the classical machine model
  [GenPwFluxDecay](SynchronousMachine/GENPWFluxDecay/README.md) | the GENPWFluxDecay one-axis machine model
  [GenPwTwoAxis](SynchronousMachine/GENPWTwoAxis/README.md) | the GENPWTwoAxis two-axis machine model
  [Genqec](SynchronousMachine/GENQEC/README.md) | the GENQEC machine model with saturated inductances
  [Genroe](SynchronousMachine/GENROE/README.md) | the GENROE round-rotor machine model with exponential saturation
  [Gensae](SynchronousMachine/GENSAE/README.md) | the GENSAE salient-pole machine model with exponential saturation
  [Gentpf](SynchronousMachine/GENTPF/README.md) | the GENTPF machine model with saturated inductances
  [Gentpj](SynchronousMachine/GENTPJ/README.md) | the GENTPJ machine model with saturated inductances and current-dependent saturation
  [Gentra](SynchronousMachine/GENTRA/README.md) | the GENTRA salient-pole machine model without amortisseur windings
  [Regca](Converter/REGCA/README.md) | WECC REGCA renewable generator/converter model
  [Cbest](Converter/CBEST/README.md) | the CBEST battery energy storage model
  [Cimtr3](Converter/CIMTR3/README.md) | the CIMTR3 induction generator model
  [Cstatt](Converter/CSTATT/README.md) | the CSTATT static condenser model
  [Csvgn1](Converter/CSVGN1/README.md) | the CSVGN1 static shunt compensator model
  [Pv1g](Converter/PV1G/README.md) | the PV1G photovoltaic converter model
  [Pvd1](Converter/PVD1/README.md) | the PVD1 distributed photovoltaic model
  [Regcc](Converter/REGCC/README.md) | the REGC_C generator/converter model
  [Regfma1](Converter/REGFMA1/README.md) | the REGFM_A1 droop-controlled grid-forming inverter model
  [Regfmb1](Converter/REGFMB1/README.md) | the REGFM_B1 virtual-synchronous-machine grid-forming inverter model
  [Svcwsc](Converter/SVCWSC/README.md) | the SVCWSC static var compensator model
  [Wt2g1](Converter/WT2G1/README.md) | the WT2G1 wound-rotor induction generator model
  [Wt3g1](Converter/WT3G1/README.md) | the WT3G1 wind turbine converter model
  [Wt4g1](Converter/WT4G1/README.md) | the WT4G1 wind turbine converter model
  [Reecb](Controller/REECB/README.md) | WECC REECB renewable electrical-control model
  [Wtgta](Governor/WTGTA/README.md) | the WTGTA wind-turbine drive-train model
  [Wtgara](Controller/WTGARA/README.md) | the WTGARA wind-turbine aerodynamic model
  [Wtgtrqa](Controller/WTGTRQA/README.md) | the WTGTRQA wind-turbine torque-control model
  [Wtgpta](Controller/WTGPTA/README.md) | the WTGPTA wind-turbine pitch-control model
  [Wt2e1](Controller/WT2E1/README.md) | the WT2E1 rotor-resistance control model
  [Wt12t1](Governor/WT12T1/README.md) | the WT12T1 wind-turbine drive-train model
  [Wt12a1](Controller/WT12A1/README.md) | the WT12A1 wind-turbine aerodynamic model
  [Wt3e1](Controller/WT3E1/README.md) | the WT3E1 wind-turbine electrical-control model
  [Wt3t1](Governor/WT3T1/README.md) | the WT3T1 wind-turbine drive-train model
  [Wt3p1](Controller/WT3P1/README.md) | the WT3P1 wind-turbine pitch-control model
  [Pv1e](Controller/PV1E/README.md) | the PV1E photovoltaic electrical-control model
  [Reecc](Controller/REECC/README.md) | the REEC_C battery electrical-control model
  [Wt4e1](Controller/WT4E1/README.md) | the WT4E1 wind-turbine electrical-control model
  [Repca](Controller/REPCA/README.md) | the REPCA renewable plant-control model
  [Lcfb1](Controller/LCFB1/README.md) | the LCFB1 turbine load controller model
  [Var2](Controller/VAR2/README.md) | the VAR2 var controller model
  [GastPti](Governor/GASTPTI/README.md) | the GASTPTI gas turbine-governor model
  [Tgov1](Governor/Tgov1/README.md) | the TGOV1 governor model
  [Hygov](Governor/HYGOV/README.md) | the HYGOV hydro turbine-governor model
  [Gastge](Governor/GASTGE/README.md) | the GAST_GE gas turbine-governor model
  [Gpwscc](Governor/GPWSCC/README.md) | the GPWSCC PID hydro governor model
  [Hyg3](Governor/HYG3/README.md) | the HYG3 PID and double-derivative hydro governor model
  [Hygovr](Governor/HYGOVR/README.md) | the HYGOVR lead-lag hydro governor model
  [Ieeeg3](Governor/IEEEG3/README.md) | the IEEEG3 hydro turbine-governor model
  [Ieesgo](Governor/IEESGO/README.md) | the IEESGO steam turbine-governor model
  [Isogov1](Governor/ISOGOV1/README.md) | the ISOGOV1 isochronous steam turbine-governor model
  [Pidgov](Governor/PIDGOV/README.md) | the PIDGOV hydro turbine-governor model
  [Turczt](Governor/TURCZT/README.md) | the TURCZT Czech steam and hydro turbine-governor model
  [Ucbgt](Governor/UCBGT/README.md) | the UCBGT CIGRE 238 gas turbine-governor model
  [Urgs3t](Governor/URGS3T/README.md) | the URGS3T gas turbine-governor model
  [W2301](Governor/W2301/README.md) | the W2301 Woodward 2301 governor and turbine model
  [Wehgov](Governor/WEHGOV/README.md) | the WEHGOV Woodward electric hydro governor model
  [Wpidhy](Governor/WPIDHY/README.md) | the WPIDHY Woodward PID hydro governor model
  [Wshydd](Governor/WSHYDD/README.md) | the WSHYDD double-derivative hydro governor model
  [Wsieg1](Governor/WSIEG1/README.md) | the WSIEG1 steam turbine-governor model
  [Ieeet1](Exciter/IEEET1/README.md) | the IEEET1 exciter model
  [Esdc1a](Exciter/ESDC1A/README.md) | the ESDC1A exciter model
  [SexsPti](Exciter/SEXS-PTI/README.md) | the SEXS-PTI simplified exciter model
  [Emac1t](Exciter/EMAC1T/README.md) | the EMAC1T exciter model
  [Esac1a](Exciter/ESAC1A/README.md) | the ESAC1A exciter model
  [Esac2a](Exciter/ESAC2A/README.md) | the ESAC2A exciter model
  [Esac3a](Exciter/ESAC3A/README.md) | the ESAC3A exciter model
  [Esac4a](Exciter/ESAC4A/README.md) | the ESAC4A exciter model
  [Esac5a](Exciter/ESAC5A/README.md) | the ESAC5A exciter model
  [Esac7b](Exciter/ESAC7B/README.md) | the ESAC7B exciter model
  [Esac8b](Exciter/ESAC8B/README.md) | the ESAC8B exciter model
  [Esdc3a](Exciter/ESDC3A/README.md) | the ESDC3A exciter model
  [Esdc4b](Exciter/ESDC4B/README.md) | the ESDC4B exciter model
  [Esst1a](Exciter/ESST1A/README.md) | the ESST1A exciter model
  [Esst2a](Exciter/ESST2A/README.md) | the ESST2A exciter model
  [Esst3a](Exciter/ESST3A/README.md) | the ESST3A exciter model
  [Esst5b](Exciter/ESST5B/README.md) | the ESST5B exciter model
  [Esst6b](Exciter/ESST6B/README.md) | the ESST6B exciter model
  [Esst7b](Exciter/ESST7B/README.md) | the ESST7B exciter model
  [Ex2000](Exciter/EX2000/README.md) | the EX2000 exciter model
  [Exbas](Exciter/EXBAS/README.md) | the EXBAS exciter model
  [Exbbc](Exciter/EXBBC/README.md) | the EXBBC exciter model
  [Exeli](Exciter/EXELI/README.md) | the EXELI exciter model
  [Exst2](Exciter/EXST2/README.md) | the EXST2 exciter model
  [Exst3](Exciter/EXST3/README.md) | the EXST3 exciter model
  [Ieeet3](Exciter/IEEET3/README.md) | the IEEET3 exciter model
  [Ivoex](Exciter/IVOEX/README.md) | the IVOEX exciter model
  [Rexs](Exciter/REXS/README.md) | the REXS exciter model
  [Texs](Exciter/TEXS/README.md) | the TEXS exciter model
  [Urst5t](Exciter/URST5T/README.md) | the URST5T exciter model
  [Ieeest](Stabilizer/IEEEST/README.md) | the IEEEST stabilizer model
  [Iee2st](Stabilizer/IEE2ST/README.md) | the IEE2ST dual-input stabilizer model
  [Maxex2](Controller/MAXEX2/README.md) | the MAXEX2 over-excitation limiter model
  [Mnlex1](Controller/MNLEX1/README.md) | the MNLEX1 minimum-excitation limiter model
  [Oel3c](Controller/OEL3C/README.md) | the OEL3C over-excitation limiter model
  [Pss2a](Stabilizer/PSS2A/README.md) | the PSS2A dual-input stabilizer model
  [Pss3b](Stabilizer/PSS3B/README.md) | the PSS3B dual-input stabilizer model
  [Pss4b](Stabilizer/PSS4B/README.md) | the PSS4B multi-band stabilizer model
  [Pss5c](Stabilizer/PSS5C/README.md) | the PSS5C multi-band stabilizer model
  [Psssh](Stabilizer/PSSSH/README.md) | the PSSSH H-infinity stabilizer model
  [St2cut](Stabilizer/ST2CUT/README.md) | the ST2CUT dual-input stabilizer model
  [Stab2a](Stabilizer/STAB2A/README.md) | the STAB2A power-sensitive stabilizer model
  [Stab4](Stabilizer/STAB4/README.md) | the STAB4 power-sensitive stabilizer model
  [Stbsvc](Stabilizer/STBSVC/README.md) | the STBSVC static-var-compensator stabilizer model
  [Uel1](Controller/UEL1/README.md) | the UEL1 under-excitation limiter model
  [Uel2](Controller/UEL2/README.md) | the UEL2 under-excitation limiter model
  [ConstantSignalSource](SignalSource/README.md) | Constant complex signal source

### Subsystems

Contained in the optional `subsystems` key is an array of objects, each of
which describes a hierarchical subsystem with its own `buses` and `devices`,
and optional `signals` and `subsystems`. Subsystems use the root's `params`.
Each subsystem also requires:

Key | Description
-- | --
`id` | Subsystem ID (non-empty string), unique across the whole hierarchy
`level` | Hierarchy level (integer): the root system is level 0 (implied, not given in the file), its subsystems level 1, their subsystems level 2, and so on

The `level` must match the depth of the subsystem. It is redundant in this
hierarchical layout, but makes the hierarchy explicit, so that a flat layout
can be supported later.
That flat layout will also need a `subsystem` tag (the ID of the containing
subsystem) on buses, devices and signals; this tag is not supported yet.

The input must already be partitioned:

-   A system with subsystems contains only buses and subsystems: its
    `devices` array must be empty.
-   Devices may use buses of their own system and of its ancestors, but not
    of sibling subsystems.
-   Devices may only use signals of their own system.
-   Bus numbers and signal IDs must be unique across the whole hierarchy.

## Example File for a 2-Bus System

```json
{
   "header": {
       "format_version": 0.2,
       "format_revision": 0,
       "case_name": "Two-bus test case 1",
       "case_description": "A two-bus test case for demonstrating the dynamics format",
       "case_comments": "This case is set up to monitor the voltage at both buses and the machine angle and speed"
   },
   "params": {
       "freq_base": 60.0,
       "va_base": 100e6
   },
   "buses": [
       { "number": 1, "class": "Bus", "name": "Bus 1", "params": {"kv": 115.0}, "mon": ["Vr", "Vi"] },
       { "number": 2, "class": "BusInfinite", "name": "Bus 2", "params": {"kv": 115.0} }
   ],
   "signals": [
       { "signal_id": 1, "name": "Machine Speed Deviation"},
       { "signal_id": 2, "name": "Mechanical Power"},
       { "signal_id": 3, "name": "Excitation Field"}
   ],
   "devices": [
       { "class": "Branch", "ports": {"bus1":1, "bus2":2}, "id": "BR1", "params": {"R":0.0, "X":0.1, "G":0.0, "B":0.0} },
       { "class": "Genrou", "ports": {"bus":1, "speed": 1, "pmech":2, "efd":3}, "id": "DV1", "params": {"H":3.0, "D":0.0, "Ra":0.0, "Tdop":7.0, "Tdopp":0.04, "Tqopp":0.05, "Tqop":0.75, "Xd":2.1, "Xdp":0.2, "Xdpp":0.18, "Xq":0.5, "Xqp": 0.0, "Xqpp":0.18, "Xl":0.15, "S10":0.0, "S12":0.0}, "mon": ["delta", "omega"] },
       { "class": "Tgov1", "ports": {"speed": 1, "pmech":2}, "id": "DV2", "params": {"Trate":100.0, "R":0.05, "T1":0.5,"T2":2.5, "T3":7.5, "Pvmax":1, "Pvmin":0, "Dt":0}},
       { "class": "Ieeet1", "ports": {"bus":1, "speed": 1, "efd":3}, "id": "DV3", "params": {"Tr":0.0, "Ka":50.0, "Ta":0.04, "Ke":-0.06, "Te":0.6, "Kf":0.09, "Tf":1.46, "Vrmin":-1, "Vrmax":1, "E1":2.8, "E2":3.373, "Se1":0.04, "Se2":0.33, "Ispdlim":0}}
   ]
}
```

## Appendix: Output file format

There could be multiple output file formats, but the simplest output
file format is a comma-separated text file table. The first row is a
list of headers for the monitor channels. Then each subsequent row
represents a time point and gives the value for each channel. The first
channel is always "Time [s]". The second channel is always "Solver
Status", an integer where 0 is success, positive integers are warnings
and negative integers are terminal errors. Then the other channels come
from any buses or devices which have the `mon` property specified, with
one channel for each item in the `mon` array.
The channels must be in the order they appear in the input file. In the
example above, 4 channels are identified: "Vr" and "Vi" for Bus 1 and
"delta" and "omega" for the GENROU device at Bus 1. A sample output file
might look like this:

```
Time [s], Solver Status, Bus 1 (1) Vr, Bus 1 (1) Vi, GENROU Bus 1 (1-1) delta, GENROU Bus 1 (1-1) omega

0, 0, 0.994988, 0.099997, 0.553983, 0
0.00416667, 0, 0.994988, 0.099999, 0.553983, 6.84E-09
0.00833333, 0, 0.994988, 0.0999991, 0.553983, 1.32E-08
0.0125, 0, 0.994988, 0.0999992, 0.553984, 1.92E-08
0.0166667, 0, 0.994988, .0999992, 0.553984, 2.49E-08
0.0208333, 0, 0.994988, 0.0999993, 0.553984, 3.02E-08
0.025, 0, 0.994988, 0.0999993, 0.553984, 3.51E-08
```
