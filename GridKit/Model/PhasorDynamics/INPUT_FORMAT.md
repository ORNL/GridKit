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
  [Bpainductionmotori](Load/BPAINDUCTIONMOTORI/README.md) | the BPA INDUCTION MOTOR I load model
  [Bpatypela](Load/BPATYPELA/README.md) | the BPA type LA load model
  [Bpatypelb](Load/BPATYPELB/README.md) | the BPA type LB load model
  [Cim5](Load/CIM5/README.md) | the CIM5 induction motor load model
  [Cim5ptr](Load/CIM5PTR/README.md) | the CIM5_PTR induction motor load model
  [Cim6](Load/CIM6/README.md) | the CIM6 induction motor load model
  [Cimtr2](Load/CIMTR2/README.md) | the CIMTR2 induction motor model
  [Cimw](Load/CIMW/README.md) | the CIMW induction motor load model
  [Cmld](Load/CMLD/README.md) | the CMLD composite load model
  [Cmpldw](Load/CMPLDW/README.md) | the CMPLDW composite load model
  [Cmpldwnf](Load/CMPLDWNF/README.md) | the CMPLDWNF composite load model
  [Dlight](Load/DLIGHT/README.md) | the DLIGHT discharge lighting load model
  [Extl](Load/EXTL/README.md) | the EXTL load restoration model
  [Ieel](Load/IEEL/README.md) | the IEEL exponential load model
  [Indmot1p](Load/INDMOT1P/README.md) | the INDMOT1P single-phase induction motor load model
  [Indmot1pptr](Load/INDMOT1PPTR/README.md) | the INDMOT1P_PTR single-phase induction motor load model
  [Indmot3pa](Load/INDMOT3PA/README.md) | the INDMOT3P_A induction motor load model
  [Ld1pac](Load/LD1PAC/README.md) | the LD1PAC single-phase air-conditioner load model
  [Ldelec](Load/LDELEC/README.md) | the LDELEC electronic load model
  [Ldev1](Load/LDEV1/README.md) | the LDEV1 power electronic load model
  [Ldfr](Load/LDFR/README.md) | the LDFR frequency-dependent load model
  [Ldvfda](Load/LDVFDA/README.md) | the LDVFD_A variable-frequency drive load model
  [Motor1](Load/MOTOR1/README.md) | the MOTOR1 induction motor model
  [Motorc](Load/MOTORC/README.md) | the MOTORC single-phase induction motor load model
  [Motorcmp](Load/MOTORCMP/README.md) | the MOTORCMP induction motor load model
  [Motorw](Load/MOTORW/README.md) | the MOTORW induction motor load model
  [Motorx](Load/MOTORX/README.md) | the MOTORX induction motor load model
  [Perc1](Load/PERC1/README.md) | the PERC1 power electronic load model
  [Perc2](Load/PERC2/README.md) | the PERC2 power electronic load model
  [Wscc](Load/WSCC/README.md) | the WSCC voltage- and frequency-dependent load model
  [Genrou](SynchronousMachine/GENROU/README.md) | 6th order machine model
  [Gensal](SynchronousMachine/GENSAL/README.md) | 5th order salient-pole machine model
  [GenClassical](SynchronousMachine/GenClassical/README.md) | the classical machine model
  [GenPwFluxDecay](SynchronousMachine/GENPWFluxDecay/README.md) | the GENPWFluxDecay one-axis machine model
  [GenPwTwoAxis](SynchronousMachine/GENPWTwoAxis/README.md) | the GENPWTwoAxis two-axis machine model
  [Genqec](SynchronousMachine/GENQEC/README.md) | the GENQEC machine model with saturated inductances
  [Genqej](SynchronousMachine/GENQEJ/README.md) | the GENQEJ machine model with saturated inductances and current-dependent saturation
  [Genroe](SynchronousMachine/GENROE/README.md) | the GENROE round-rotor machine model with exponential saturation
  [Gensae](SynchronousMachine/GENSAE/README.md) | the GENSAE salient-pole machine model with exponential saturation
  [Gentpf](SynchronousMachine/GENTPF/README.md) | the GENTPF machine model with saturated inductances
  [Gentpj](SynchronousMachine/GENTPJ/README.md) | the GENTPJ machine model with saturated inductances and current-dependent saturation
  [Gentra](SynchronousMachine/GENTRA/README.md) | the GENTRA salient-pole machine model without amortisseur windings
  [Regca](Converter/REGCA/README.md) | WECC REGCA renewable generator/converter model
  [Cbest](Converter/CBEST/README.md) | the CBEST battery energy storage model
  [Chsvct](Converter/CHSVCT/README.md) | the CHSVCT static var system model
  [Cimtr1](Converter/CIMTR1/README.md) | the CIMTR1 induction generator model
  [Cimtr3](Converter/CIMTR3/README.md) | the CIMTR3 induction generator model
  [Cstatt](Converter/CSTATT/README.md) | the CSTATT static condenser model
  [Csvgn1](Converter/CSVGN1/README.md) | the CSVGN1 static shunt compensator model
  [Csvgn3](Converter/CSVGN3/README.md) | the CSVGN3 static shunt compensator model
  [Csvgn5](Converter/CSVGN5/README.md) | the CSVGN5 static var compensator model
  [Csvgn6](Converter/CSVGN6/README.md) | the CSVGN6 static var compensator model
  [Dera](Converter/DERA/README.md) | the DER_A distributed-energy-resource model
  [Dgpv](Converter/DGPV/README.md) | the DGPV distributed photovoltaic model
  [Genind](Converter/GENIND/README.md) | the GENIND induction generator model
  [Genwri](Converter/GENWRI/README.md) | the GENWRI wound-rotor induction generator model
  [Gewtg](Converter/GEWTG/README.md) | the GEWTG wind turbine converter model
  [Pv1g](Converter/PV1G/README.md) | the PV1G photovoltaic converter model
  [Pvd1](Converter/PVD1/README.md) | the PVD1 distributed photovoltaic model
  [Regcb](Converter/REGCB/README.md) | the REGC_B generator/converter model
  [Regcc](Converter/REGCC/README.md) | the REGC_C generator/converter model
  [Regfma1](Converter/REGFMA1/README.md) | the REGFM_A1 droop-controlled grid-forming inverter model
  [Regfmb1](Converter/REGFMB1/README.md) | the REGFM_B1 virtual-synchronous-machine grid-forming inverter model
  [Regfmc1](Converter/REGFMC1/README.md) | the REGFM_C1 hybrid grid-forming inverter model
  [Stcon](Converter/STCON/README.md) | the STCON static synchronous condenser model
  [Svcwsc](Converter/SVCWSC/README.md) | the SVCWSC static var compensator model
  [Svsmo1](Converter/SVSMO1/README.md) | the SVSMO1 generic static var system model
  [Svsmo3](Converter/SVSMO3/README.md) | the SVSMO3 generic STATCOM model
  [Vhvdc1](Converter/VHVDC1/README.md) | the VHVDC1 VSC DC line model
  [Vhvdc2](Converter/VHVDC2/README.md) | the VHVDC2 VSC DC line model with separate AC and DC bases
  [Vscdct](Converter/VSCDCT/README.md) | the VSCDCT VSC DC line model
  [Vwscc](Converter/VWSCC/README.md) | the VWSCC static var device model
  [Wt1g](Converter/WT1G/README.md) | the WT1G induction generator model
  [Wt1g1](Converter/WT1G1/README.md) | the WT1G1 induction generator model
  [Wt2g](Converter/WT2G/README.md) | the WT2G wound-rotor induction generator model
  [Wt2g1](Converter/WT2G1/README.md) | the WT2G1 wound-rotor induction generator model
  [Wt3g](Converter/WT3G/README.md) | the WT3G wind turbine converter model
  [Wt3g1](Converter/WT3G1/README.md) | the WT3G1 wind turbine converter model
  [Wt3g2](Converter/WT3G2/README.md) | the WT3G2 wind turbine converter model
  [Wt4g](Converter/WT4G/README.md) | the WT4G wind turbine converter model
  [Wt4g1](Converter/WT4G1/README.md) | the WT4G1 wind turbine converter model
  [Reecb](Controller/REECB/README.md) | WECC REECB renewable electrical-control model
  [Wtdta1](Governor/WTDTA1/README.md) | the WTDTA1 wind-turbine drive-train model
  [Wtgta](Governor/WTGTA/README.md) | the WTGTA wind-turbine drive-train model
  [Wtgtb](Governor/WTGTB/README.md) | the WTGTB wind-turbine drive-train model
  [Wtgara](Controller/WTGARA/README.md) | the WTGARA wind-turbine aerodynamic model
  [Wtgtrqa](Controller/WTGTRQA/README.md) | the WTGTRQA wind-turbine torque-control model
  [Wtgpta](Controller/WTGPTA/README.md) | the WTGPTA wind-turbine pitch-control model
  [Wtgptb](Controller/WTGPTB/README.md) | the WTGPTB wind-turbine pitch-control model
  [Wt2e](Controller/WT2E/README.md) | the WT2E rotor-resistance control model
  [Wt2e1](Controller/WT2E1/README.md) | the WT2E1 rotor-resistance control model
  [Wt1t](Governor/WT1T/README.md) | the WT1T wind-turbine drive-train model
  [Wt12t1](Governor/WT12T1/README.md) | the WT12T1 wind-turbine drive-train model
  [Wt2p](Controller/WT2P/README.md) | the WT2P wind-turbine aerodynamic model
  [Wt12a1](Controller/WT12A1/README.md) | the WT12A1 wind-turbine aerodynamic model
  [Wt3e1](Controller/WT3E1/README.md) | the WT3E1 wind-turbine electrical-control model
  [Wt4e](Controller/WT4E/README.md) | the WT4E wind-turbine electrical-control model
  [Wt4e1](Controller/WT4E1/README.md) | the WT4E1 wind-turbine electrical-control model
  [Exwtg1](Controller/EXWTG1/README.md) | the EXWTG1 rotor-resistance control model
  [Exwtge](Controller/EXWTGE/README.md) | the EXWTGE wind-turbine electrical-control model
  [Ewtgfc](Controller/EWTGFC/README.md) | the EWTGFC wind-turbine electrical-control model
  [Wndtge](Governor/WNDTGE/README.md) | the WNDTGE wind-turbine and turbine-control model
  [Wndtrb](Governor/WNDTRB/README.md) | the WNDTRB wind-turbine pitch governor model
  [Wt3t](Governor/WT3T/README.md) | the WT3T wind-turbine drive-train model
  [Wt3t1](Governor/WT3T1/README.md) | the WT3T1 wind-turbine drive-train model
  [Wt3p1](Controller/WT3P1/README.md) | the WT3P1 wind-turbine pitch-control model
  [Wt4t](Governor/WT4T/README.md) | the WT4T wind-turbine power-control model
  [Pv1e](Controller/PV1E/README.md) | the PV1E photovoltaic electrical-control model
  [Reeca](Controller/REECA/README.md) | the REEC_A renewable electrical-control model
  [Reecc](Controller/REECC/README.md) | the REEC_C battery electrical-control model
  [Reecd](Controller/REECD/README.md) | the REEC_D renewable electrical-control model
  [Reece](Controller/REECE/README.md) | the REEC_E renewable electrical-control model
  [Repca](Controller/REPCA/README.md) | the REPCA renewable plant-control model
  [Wtgwgoa](Controller/WTGWGOA/README.md) | the WTGWGOA weak grid option model
  [Lcfb1](Controller/LCFB1/README.md) | the LCFB1 turbine load controller model
  [Lcfb1pti](Controller/LCFB1PTI/README.md) | the LCFB1_PTI turbine load controller model
  [Pauxss1a](Controller/PAUXSS1A/README.md) | the PAUXSS1A auxiliary power controller model
  [Pf1](Controller/PF1/README.md) | the PF1 power factor controller model
  [Pf2](Controller/PF2/README.md) | the PF2 power factor controller model
  [Repcb](Controller/REPCB/README.md) | the REPC_B plant-control model
  [Repcc](Controller/REPCC/README.md) | the REPC_C plant-control model
  [Repcd](Controller/REPCD/README.md) | the REPC_D plant-control model
  [Repcgfmc1](Controller/REPCGFMC1/README.md) | the REPCGFM_C1 hybrid plant-control model
  [Var1](Controller/VAR1/README.md) | the VAR1 var controller model
  [Var2](Controller/VAR2/README.md) | the VAR2 var controller model
  [GastPti](Governor/GASTPTI/README.md) | the GASTPTI gas turbine-governor model
  [Tgov1](Governor/Tgov1/README.md) | the TGOV1 governor model
  [Hygov](Governor/HYGOV/README.md) | the HYGOV hydro turbine-governor model
  [Bbgov1](Governor/BBGOV1/README.md) | the BBGOV1 European steam turbine-governor model
  [Bpagg](Governor/BPAGG/README.md) | the BPA GG general turbine-governor model
  [Bpagh](Governor/BPAGH/README.md) | the BPA GH hydro turbine-governor model
  [Bpagsta](Governor/BPAGSTA/README.md) | the BPA GSTA steam turbine-governor model
  [Bpagstb](Governor/BPAGSTB/README.md) | the BPA GSTB steam turbine-governor model
  [Bpagstc](Governor/BPAGSTC/README.md) | the BPA GSTC steam turbine-governor model
  [Bpagwtw](Governor/BPAGWTW/README.md) | the BPA GW and TW hydro turbine-governor model
  [Ccbt1](Governor/CCBT1/README.md) | the CCBT1 steam plant boiler, turbine and governor model
  [Crcmgv](Governor/CRCMGV/README.md) | the CRCMGV cross-compound turbine-governor model
  [Degov](Governor/DEGOV/README.md) | the DEGOV Woodward diesel governor model
  [Degov1](Governor/DEGOV1/README.md) | the DEGOV1 Woodward diesel governor model
  [G2wscc](Governor/G2WSCC/README.md) | the G2WSCC double-derivative hydro governor model
  [Gast2a](Governor/GAST2A/README.md) | the GAST2A gas turbine-governor model
  [Gast2aair](Governor/GAST2AAIR/README.md) | the GAST2A_AIR gas turbine-governor model
  [Gastd](Governor/GASTD/README.md) | the GASTD gas turbine-governor model
  [Gastge](Governor/GASTGE/README.md) | the GAST_GE gas turbine-governor model
  [Gastwd](Governor/GASTWD/README.md) | the GASTWD Woodward gas turbine-governor model
  [Gastwdair](Governor/GASTWDAIR/README.md) | the GASTWD_AIR Woodward gas turbine-governor model
  [Ggov1](Governor/GGOV1/README.md) | the GGOV1 general governor-turbine model
  [Ggov2](Governor/GGOV2/README.md) | the GGOV2 general governor-turbine model
  [Ggov3](Governor/GGOV3/README.md) | the GGOV3 general governor-turbine model
  [Gpwscc](Governor/GPWSCC/README.md) | the GPWSCC PID hydro governor model
  [H6b](Governor/H6B/README.md) | the H6B hydro turbine-governor model
  [H6e](Governor/H6E/README.md) | the H6E hydro turbine-governor model
  [Hrsgsimple](Governor/HRSGSimple/README.md) | the HRSGSimple heat recovery steam generator model
  [Hyg3](Governor/HYG3/README.md) | the HYG3 PID and double-derivative hydro governor model
  [Hygov2](Governor/HYGOV2/README.md) | the HYGOV2 hydro turbine-governor model
  [Hygov4](Governor/HYGOV4/README.md) | the HYGOV4 hydro turbine-governor model
  [Hygovd](Governor/HYGOVD/README.md) | the HYGOVD hydro turbine-governor model
  [Hygovr](Governor/HYGOVR/README.md) | the HYGOVR lead-lag hydro governor model
  [Ieeeg1](Governor/IEEEG1/README.md) | the IEEEG1 steam turbine-governor model
  [Ieeeg1pid](Governor/IEEEG1PID/README.md) | the IEEEG1PID steam turbine-governor model
  [Ieeeg2](Governor/IEEEG2/README.md) | the IEEEG2 hydro turbine-governor model
  [Ieeeg3](Governor/IEEEG3/README.md) | the IEEEG3 hydro turbine-governor model
  [Ieeeg3ge](Governor/IEEEG3GE/README.md) | the IEEEG3_GE hydro turbine-governor model
  [Ieesgo](Governor/IEESGO/README.md) | the IEESGO steam turbine-governor model
  [Ieesgod](Governor/IEESGOD/README.md) | the IEESGOD steam turbine-governor model
  [Isogov1](Governor/ISOGOV1/README.md) | the ISOGOV1 isochronous steam turbine-governor model
  [Pidgov](Governor/PIDGOV/README.md) | the PIDGOV hydro turbine-governor model
  [Tgov1d](Governor/TGOV1D/README.md) | the TGOV1D steam turbine-governor model
  [Tgov2](Governor/TGOV2/README.md) | the TGOV2 steam turbine-governor model with fast valving
  [Tgov3](Governor/TGOV3/README.md) | the TGOV3 steam turbine-governor model with fast valving
  [Tgov5](Governor/TGOV5/README.md) | the TGOV5 steam turbine-governor model with boiler controls
  [Turczt](Governor/TURCZT/README.md) | the TURCZT Czech steam and hydro turbine-governor model
  [Ucbgt](Governor/UCBGT/README.md) | the UCBGT CIGRE 238 gas turbine-governor model
  [Uccpss](Governor/UCCPSS/README.md) | the UCCPSS CIGRE 238 combined-cycle turbine-governor model
  [Uhrsg](Governor/UHRSG/README.md) | the UHRSG CIGRE 238 heat recovery steam turbine model
  [Urgs3t](Governor/URGS3T/README.md) | the URGS3T gas turbine-governor model
  [W2301](Governor/W2301/README.md) | the W2301 Woodward 2301 governor and turbine model
  [Wehgov](Governor/WEHGOV/README.md) | the WEHGOV Woodward electric hydro governor model
  [Wesgov](Governor/WESGOV/README.md) | the WESGOV Westinghouse digital gas turbine-governor model
  [Wpidhy](Governor/WPIDHY/README.md) | the WPIDHY Woodward PID hydro governor model
  [Wshydd](Governor/WSHYDD/README.md) | the WSHYDD double-derivative hydro governor model
  [Wshygp](Governor/WSHYGP/README.md) | the WSHYGP PID hydro governor model
  [Wsieg1](Governor/WSIEG1/README.md) | the WSIEG1 steam turbine-governor model
  [Ieeet1](Exciter/IEEET1/README.md) | the IEEET1 exciter model
  [Esdc1a](Exciter/ESDC1A/README.md) | the ESDC1A exciter model
  [SexsPti](Exciter/SEXS-PTI/README.md) | the SEXS-PTI simplified exciter model
  [Ac10c](Exciter/AC10C/README.md) | the AC10C exciter model
  [Ac11c](Exciter/AC11C/README.md) | the AC11C exciter model
  [Ac1c](Exciter/AC1C/README.md) | the AC1C exciter model
  [Ac2c](Exciter/AC2C/README.md) | the AC2C exciter model
  [Ac3c](Exciter/AC3C/README.md) | the AC3C exciter model
  [Ac4c](Exciter/AC4C/README.md) | the AC4C exciter model
  [Ac5c](Exciter/AC5C/README.md) | the AC5C exciter model
  [Ac6c](Exciter/AC6C/README.md) | the AC6C exciter model
  [Ac7c](Exciter/AC7C/README.md) | the AC7C exciter model
  [Ac8b](Exciter/AC8B/README.md) | the AC8B exciter model
  [Ac8c](Exciter/AC8C/README.md) | the AC8C exciter model
  [Ac9c](Exciter/AC9C/README.md) | the AC9C exciter model
  [Bbsex1](Exciter/BBSEX1/README.md) | the BBSEX1 exciter model
  [Bpaea](Exciter/BPAEA/README.md) | the BPA EA exciter model
  [Bpaeb](Exciter/BPAEB/README.md) | the BPA EB exciter model
  [Bpaec](Exciter/BPAEC/README.md) | the BPA EC exciter model
  [Bpaed](Exciter/BPAED/README.md) | the BPA ED exciter model
  [Bpaef](Exciter/BPAEF/README.md) | the BPA EF exciter model
  [Bpaeg](Exciter/BPAEG/README.md) | the BPA EG exciter model
  [Bpaej](Exciter/BPAEJ/README.md) | the BPA EJ exciter model
  [Bpaek](Exciter/BPAEK/README.md) | the BPA EK exciter model
  [Bpafa](Exciter/BPAFA/README.md) | the BPA FA exciter model
  [Bpafb](Exciter/BPAFB/README.md) | the BPA FB exciter model
  [Bpafc](Exciter/BPAFC/README.md) | the BPA FC exciter model
  [Bpafd](Exciter/BPAFD/README.md) | the BPA FD exciter model
  [Bpafe](Exciter/BPAFE/README.md) | the BPA FE exciter model
  [Bpaff](Exciter/BPAFF/README.md) | the BPA FF exciter model
  [Bpafg](Exciter/BPAFG/README.md) | the BPA FG exciter model
  [Bpafh](Exciter/BPAFH/README.md) | the BPA FH exciter model
  [Bpafj](Exciter/BPAFJ/README.md) | the BPA FJ exciter model
  [Bpafk](Exciter/BPAFK/README.md) | the BPA FK exciter model
  [Bpafl](Exciter/BPAFL/README.md) | the BPA FL exciter model
  [Celin](Exciter/CELIN/README.md) | the CELIN exciter model
  [Dc1c](Exciter/DC1C/README.md) | the DC1C exciter model
  [Dc2c](Exciter/DC2C/README.md) | the DC2C exciter model
  [Dc4c](Exciter/DC4C/README.md) | the DC4C exciter model
  [Emac1t](Exciter/EMAC1T/README.md) | the EMAC1T exciter model
  [Esac1a](Exciter/ESAC1A/README.md) | the ESAC1A exciter model
  [Esac2a](Exciter/ESAC2A/README.md) | the ESAC2A exciter model
  [Esac3a](Exciter/ESAC3A/README.md) | the ESAC3A exciter model
  [Esac4a](Exciter/ESAC4A/README.md) | the ESAC4A exciter model
  [Esac5a](Exciter/ESAC5A/README.md) | the ESAC5A exciter model
  [Esac6a](Exciter/ESAC6A/README.md) | the ESAC6A exciter model
  [Esac7b](Exciter/ESAC7B/README.md) | the ESAC7B exciter model
  [Esac8b](Exciter/ESAC8B/README.md) | the ESAC8B exciter model
  [Esac8bge](Exciter/ESAC8BGE/README.md) | the ESAC8B_GE exciter model
  [Esdc2a](Exciter/ESDC2A/README.md) | the ESDC2A exciter model
  [Esdc3a](Exciter/ESDC3A/README.md) | the ESDC3A exciter model
  [Esdc4b](Exciter/ESDC4B/README.md) | the ESDC4B exciter model
  [Esst1a](Exciter/ESST1A/README.md) | the ESST1A exciter model
  [Esst2a](Exciter/ESST2A/README.md) | the ESST2A exciter model
  [Esst3a](Exciter/ESST3A/README.md) | the ESST3A exciter model
  [Esst4b](Exciter/ESST4B/README.md) | the ESST4B exciter model
  [Esst5b](Exciter/ESST5B/README.md) | the ESST5B exciter model
  [Esst6b](Exciter/ESST6B/README.md) | the ESST6B exciter model
  [Esst7b](Exciter/ESST7B/README.md) | the ESST7B exciter model
  [Esurry](Exciter/ESURRY/README.md) | the ESURRY exciter model
  [Ex2000](Exciter/EX2000/README.md) | the EX2000 exciter model
  [Exac1](Exciter/EXAC1/README.md) | the EXAC1 exciter model
  [Exac1a](Exciter/EXAC1A/README.md) | the EXAC1A exciter model
  [Exac1m](Exciter/EXAC1M/README.md) | the EXAC1M exciter model
  [Exac2](Exciter/EXAC2/README.md) | the EXAC2 exciter model
  [Exac3](Exciter/EXAC3/README.md) | the EXAC3 exciter model
  [Exac3a](Exciter/EXAC3A/README.md) | the EXAC3A exciter model
  [Exac4](Exciter/EXAC4/README.md) | the EXAC4 exciter model
  [Exac6a](Exciter/EXAC6A/README.md) | the EXAC6A exciter model
  [Exac8b](Exciter/EXAC8B/README.md) | the EXAC8B exciter model
  [Exbas](Exciter/EXBAS/README.md) | the EXBAS exciter model
  [Exbbc](Exciter/EXBBC/README.md) | the EXBBC exciter model
  [Exdc1](Exciter/EXDC1/README.md) | the EXDC1 exciter model
  [Exdc2a](Exciter/EXDC2A/README.md) | the EXDC2A exciter model
  [Exdc2ge](Exciter/EXDC2GE/README.md) | the EXDC2_GE exciter model
  [Exdc2pti](Exciter/EXDC2PTI/README.md) | the EXDC2_PTI exciter model
  [Exdc4](Exciter/EXDC4/README.md) | the EXDC4 exciter model
  [Exeli](Exciter/EXELI/README.md) | the EXELI exciter model
  [Exivo](Exciter/EXIVO/README.md) | the EXIVO exciter model
  [Expic1](Exciter/EXPIC1/README.md) | the EXPIC1 exciter model
  [Exst1ge](Exciter/EXST1GE/README.md) | the EXST1_GE exciter model
  [Exst1pti](Exciter/EXST1PTI/README.md) | the EXST1_PTI exciter model
  [Exst2](Exciter/EXST2/README.md) | the EXST2 exciter model
  [Exst2a](Exciter/EXST2A/README.md) | the EXST2A exciter model
  [Exst3](Exciter/EXST3/README.md) | the EXST3 exciter model
  [Exst3a](Exciter/EXST3A/README.md) | the EXST3A exciter model
  [Exst4b](Exciter/EXST4B/README.md) | the EXST4B exciter model
  [Ieeet2](Exciter/IEEET2/README.md) | the IEEET2 exciter model
  [Ieeet3](Exciter/IEEET3/README.md) | the IEEET3 exciter model
  [Ieeet4](Exciter/IEEET4/README.md) | the IEEET4 exciter model
  [Ieeet5](Exciter/IEEET5/README.md) | the IEEET5 exciter model
  [Ieeex1](Exciter/IEEEX1/README.md) | the IEEEX1 exciter model
  [Ieeex2](Exciter/IEEEX2/README.md) | the IEEEX2 exciter model
  [Ieeex3](Exciter/IEEEX3/README.md) | the IEEEX3 exciter model
  [Ieeex4](Exciter/IEEEX4/README.md) | the IEEEX4 exciter model
  [Ieet1a](Exciter/IEET1A/README.md) | the IEET1A exciter model
  [Ieet1b](Exciter/IEET1B/README.md) | the IEET1B exciter model
  [Ieet5a](Exciter/IEET5A/README.md) | the IEET5A exciter model
  [Ieex2a](Exciter/IEEX2A/README.md) | the IEEX2A exciter model
  [Ivoex](Exciter/IVOEX/README.md) | the IVOEX exciter model
  [Mexs](Exciter/MEXS/README.md) | the MEXS exciter model
  [Rexs](Exciter/REXS/README.md) | the REXS exciter model
  [Rexsy1](Exciter/REXSY1/README.md) | the REXSY1 exciter model
  [Rexsys](Exciter/REXSYS/README.md) | the REXSYS exciter model
  [Scrx](Exciter/SCRX/README.md) | the SCRX exciter model
  [Sexsge](Exciter/SEXSGE/README.md) | the SEXS_GE exciter model
  [St10c](Exciter/ST10C/README.md) | the ST10C exciter model
  [St1c](Exciter/ST1C/README.md) | the ST1C exciter model
  [St2c](Exciter/ST2C/README.md) | the ST2C exciter model
  [St3c](Exciter/ST3C/README.md) | the ST3C exciter model
  [St4c](Exciter/ST4C/README.md) | the ST4C exciter model
  [St5c](Exciter/ST5C/README.md) | the ST5C exciter model
  [St6c](Exciter/ST6C/README.md) | the ST6C exciter model
  [St6cpti](Exciter/ST6CPTI/README.md) | the ST6C_PTI exciter model
  [St7c](Exciter/ST7C/README.md) | the ST7C exciter model
  [St8c](Exciter/ST8C/README.md) | the ST8C exciter model
  [St9c](Exciter/ST9C/README.md) | the ST9C exciter model
  [Texs](Exciter/TEXS/README.md) | the TEXS exciter model
  [Urst5t](Exciter/URST5T/README.md) | the URST5T exciter model
  [Ieeest](Stabilizer/IEEEST/README.md) | the IEEEST stabilizer model
  [Basoel2](Controller/BASOEL2/README.md) | the BASOEL2 over-excitation limiter model
  [Bpasf](Stabilizer/BPASF/README.md) | the BPA SF, SP, SS, and SG stabilizer model
  [Iee2st](Stabilizer/IEE2ST/README.md) | the IEE2ST dual-input stabilizer model
  [Ivost](Stabilizer/IVOST/README.md) | the IVOST stabilizer model
  [Maxex1](Controller/MAXEX1/README.md) | the MAXEX1 over-excitation limiter model
  [Maxex2](Controller/MAXEX2/README.md) | the MAXEX2 over-excitation limiter model
  [Mnlex1](Controller/MNLEX1/README.md) | the MNLEX1 minimum-excitation limiter model
  [Mnlex2](Controller/MNLEX2/README.md) | the MNLEX2 minimum-excitation limiter model
  [Mnlex3](Controller/MNLEX3/README.md) | the MNLEX3 minimum-excitation limiter model
  [Oel1](Controller/OEL1/README.md) | the OEL1 over-excitation limiter model
  [Oel1b](Controller/OEL1B/README.md) | the OEL1B over-excitation limiter model
  [Oel2c](Controller/OEL2C/README.md) | the OEL2C over-excitation limiter model
  [Oel3c](Controller/OEL3C/README.md) | the OEL3C over-excitation limiter model
  [Oel4c](Controller/OEL4C/README.md) | the OEL4C reactive-power limiter model
  [Oel5c](Controller/OEL5C/README.md) | the OEL5C over-excitation limiter model
  [Pfqrg](Stabilizer/PFQRG/README.md) | the PFQRG power factor and reactive power regulator model
  [Pss1a](Stabilizer/PSS1A/README.md) | the PSS1A single-input stabilizer model
  [Pss2a](Stabilizer/PSS2A/README.md) | the PSS2A dual-input stabilizer model
  [Pss2b](Stabilizer/PSS2B/README.md) | the PSS2B dual-input stabilizer model
  [Pss2c](Stabilizer/PSS2C/README.md) | the PSS2C dual-input stabilizer model
  [Pss3b](Stabilizer/PSS3B/README.md) | the PSS3B dual-input stabilizer model
  [Pss3c](Stabilizer/PSS3C/README.md) | the PSS3C dual-input stabilizer model
  [Pss4b](Stabilizer/PSS4B/README.md) | the PSS4B multi-band stabilizer model
  [Pss4c](Stabilizer/PSS4C/README.md) | the PSS4C multi-band stabilizer model
  [Pss5c](Stabilizer/PSS5C/README.md) | the PSS5C multi-band stabilizer model
  [Pss6c](Stabilizer/PSS6C/README.md) | the PSS6C dual-input stabilizer model
  [Pss7c](Stabilizer/PSS7C/README.md) | the PSS7C dual-input stabilizer model
  [Psssb](Stabilizer/PSSSB/README.md) | the PSSSB dual-input stabilizer model
  [Psssh](Stabilizer/PSSSH/README.md) | the PSSSH H-infinity stabilizer model
  [Ptist1](Stabilizer/PTIST1/README.md) | the PTIST1 microprocessor-based stabilizer model
  [Ptist3](Stabilizer/PTIST3/README.md) | the PTIST3 microprocessor-based stabilizer model
  [Scl1c](Controller/SCL1C/README.md) | the SCL1C stator current limiter model
  [Scl2c](Controller/SCL2C/README.md) | the SCL2C stator current limiter model
  [St2cut](Stabilizer/ST2CUT/README.md) | the ST2CUT dual-input stabilizer model
  [Stab1](Stabilizer/STAB1/README.md) | the STAB1 speed-sensitive stabilizer model
  [Stab2a](Stabilizer/STAB2A/README.md) | the STAB2A power-sensitive stabilizer model
  [Stab3](Stabilizer/STAB3/README.md) | the STAB3 power-sensitive stabilizer model
  [Stab4](Stabilizer/STAB4/README.md) | the STAB4 power-sensitive stabilizer model
  [Stbsvc](Stabilizer/STBSVC/README.md) | the STBSVC static-var-compensator stabilizer model
  [Uel1](Controller/UEL1/README.md) | the UEL1 under-excitation limiter model
  [Uel2](Controller/UEL2/README.md) | the UEL2 under-excitation limiter model
  [Uel2c](Controller/UEL2C/README.md) | the UEL2C under-excitation limiter model
  [Wsccst](Stabilizer/WSCCST/README.md) | the WSCCST stabilizer model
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
