/**
 * @file Chvdc2Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the CHVDC2 converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the CHVDC2 converter model.
      enum class Chvdc2Parameters : size_t
      {
        Vrate,         ///< \f$V^\mathrm{rate}\f$ DC voltage rating
        Irate,         ///< \f$I^\mathrm{rate}\f$ DC current rating
        Nrect,         ///< \f$N_R\f$ Number of bridges in series, rectifier
        Ninv,          ///< \f$N_I\f$ Number of bridges in series, inverter
        Xcr,           ///< \f$X_{cR}\f$ Commutating reactance per bridge, rectifier
        Xci,           ///< \f$X_{cI}\f$ Commutating reactance per bridge, inverter
        Rcr,           ///< \f$R_{cR}\f$ Commutating resistance per bridge, rectifier
        Rci,           ///< \f$R_{cI}\f$ Commutating resistance per bridge, inverter
        Dbaser,        ///< \f$D_R\f$ Nominal valve-side voltage, rectifier
        Dbasei,        ///< \f$D_I\f$ Nominal valve-side voltage, inverter
        Tapr,          ///< \f$\tau_R\f$ Total tap ratio of the rectifier transformer
        Tapi,          ///< \f$\tau_I\f$ Total tap ratio of the inverter transformer
        Vdioder,       ///< \f$U_{dR}\f$ Diode voltage drop per bridge, rectifier
        Vdiodei,       ///< \f$U_{dI}\f$ Diode voltage drop per bridge, inverter
        Rdc,           ///< \f$R_\mathrm{dc}\f$ Resistance of the DC line
        Flag,          ///< \f$s_\mathrm{AC}\f$ AC voltage-dependent current limits in service
        Talpr,         ///< \f$T_{\alpha R}\f$ Firing angle lag of the rectifier
        Kir,           ///< \f$K_{iR}\f$ Current control integral gain, rectifier
        Kpr,           ///< \f$K_{pR}\f$ Current control proportional gain, rectifier
        Alpha_max_r,   ///< \f$\alpha_R^{\max}\f$ Maximum firing angle of the rectifier
        Alpha_min_r,   ///< \f$\alpha_R^{\min}\f$ Minimum firing angle of the rectifier
        Idc_margin_r,  ///< \f$\delta_R\f$ Current margin of the rectifier
        maxc,          ///< \f$x_E^{\max}\f$ Maximum current error signal of the maximum angle
        minc,          ///< \f$x_E^{\min}\f$ Minimum current error signal of the maximum angle
        rmax,          ///< \f$r^{\max}\f$ Maximum rate of the firing angles
        rmin,          ///< \f$r^{\min}\f$ Minimum rate of the firing angles
        Tr,            ///< \f$T_M\f$ Measurement lag of DC currents and AC voltages
        Talpi,         ///< \f$T_{\alpha I}\f$ Firing angle lag of the inverter
        Kii,           ///< \f$K_{iI}\f$ Current control integral gain, inverter
        Kpi,           ///< \f$K_{pI}\f$ Current control proportional gain, inverter
        Kcos,          ///< \f$K_\mathrm{cos}\f$ Gain of the maximum angle on the current order
        Kref,          ///< \f$K_F\f$ Current order gain of the maximum angle
        Tref,          ///< \f$T_F\f$ Current order lag of the maximum angle
        Kmax,          ///< \f$K_E\f$ Current error gain of the maximum angle
        Tmax,          ///< \f$T_E\f$ Current error lag of the maximum angle
        cosmin_i,      ///< \f$c_\beta^{\max}\f$ Maximum cosine of the advance angle
        Alpha_min_i,   ///< \f$\alpha_I^{\min}\f$ Minimum firing angle of the inverter
        Idc_margin_i,  ///< \f$\delta_I\f$ Current margin of the inverter
        Imax1,         ///< \f$I_1\f$ Current 1 of the DC voltage-dependent limit
        Imax2,         ///< \f$I_2\f$ Current 2 of the DC voltage-dependent limit
        V1,            ///< \f$U_1\f$ Voltage 1 of the DC voltage-dependent limit
        V2,            ///< \f$U_2\f$ Voltage 2 of the DC voltage-dependent limit
        Tur,           ///< \f$T_{uR}\f$ Lag of the rising DC voltage, rectifier
        Tdr,           ///< \f$T_{dR}\f$ Lag of the falling DC voltage, rectifier
        Tui,           ///< \f$T_{uI}\f$ Lag of the rising DC voltage, inverter
        Tdi,           ///< \f$T_{dI}\f$ Lag of the falling DC voltage, inverter
        Imax_lim,      ///< \f$I^{\max}\f$ Maximum AC voltage-dependent limit
        Imin_lim,      ///< \f$I^{\min}\f$ Minimum AC voltage-dependent limit
        max_err,       ///< \f$e_V^{\max}\f$ Maximum AC voltage error
        min_err,       ///< \f$e_V^{\min}\f$ Minimum AC voltage error
        Tvd,           ///< \f$T_\mathrm{vd}\f$ Integral time constant of the AC voltage-dependent limits
        Vac_ref,       ///< \f$V_\mathrm{ac}^\mathrm{ref}\f$ Voltage reference of the AC voltage-dependent limits
        alpha_max_ram, ///< \f$\alpha_\mathrm{ram}\f$ Maximum angle of the minimum angle limiter
        Tram,          ///< \f$T_W\f$ Washout time constant of the minimum angle limiter
        Vram,          ///< \f$V_A\f$ Voltage that starts the minimum angle limiter
        Ttram,         ///< \f$T_A\f$ Minimum duration of the minimum angle limiter
        Lline,         ///< \f$L\f$ Inductance of the DC line
        Lsmr_rec,      ///< \f$L_{sR}\f$ Inductance of the smoothing reactor, rectifier
        Lsmr_inv,      ///< \f$L_{sI}\f$ Inductance of the smoothing reactor, inverter
        C,             ///< \f$C\f$ Capacitance of the DC line
        gamma_cf,      ///< \f$\gamma_B\f$ Extinction angle that causes a commutation failure
        Tcf,           ///< \f$T_B\f$ Minimum duration of a commutation failure
        Vac_ucf,       ///< \f$V_B\f$ Voltage above which the inverter recovers
      };

      /// Buses for the CHVDC2 converter model.
      enum class Chvdc2Buses : size_t
      {
        bus1, ///< Bus-1 terminal ID
        bus2, ///< Bus-2 terminal ID
      };

      /// Signal inputs for the CHVDC2 converter model.
      enum class Chvdc2SignalInputs : size_t
      {
        idcref, ///< Optional DC current reference signal ID
        iaux,   ///< Optional auxiliary current signal signal ID
        cosref, ///< Optional reference of the maximum angle of the inverter signal ID
      };

      /// Signal outputs for the CHVDC2 converter model.
      enum class Chvdc2SignalOutputs : size_t
      {
      };

      /// Variables available through the monitor interface.
      enum class Chvdc2MonitorableVariables : size_t
      {
        p1,      ///< Active power into bus 1 (system base)
        q1,      ///< Reactive power into bus 1 (system base)
        p2,      ///< Active power into bus 2 (system base)
        q2,      ///< Reactive power into bus 2 (system base)
        udcrect, ///< DC voltage of the rectifier
        udcinv,  ///< DC voltage of the inverter
        idcrect, ///< DC current of the rectifier
        idcinv,  ///< DC current of the inverter
        alpha,   ///< Firing angle of the rectifier
        gamma,   ///< Extinction angle of the inverter
        bypass,  ///< Commutation failure active
      };

      /// Initial values for the CHVDC2 converter model.
      enum class Chvdc2InitialValues : size_t
      {
        ir1,        ///< Initial real current into bus 1 on system base
        ii1,        ///< Initial imaginary current into bus 1 on system base
        ir2,        ///< Initial real current into bus 2 on system base
        ii2,        ///< Initial imaginary current into bus 2 on system base
        in_service, ///< Initial service status
        udc,        ///< Initial DC voltage of the rectifier
        idc,        ///< Initial current of the DC line
        idcref,     ///< DC current reference
        iaux,       ///< Auxiliary current signal
        cosref,     ///< Reference of the maximum angle of the inverter
      };

      /**
       * @brief Model data for CHVDC2: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Chvdc2
       */
      template <typename real_type, typename index_type>
      using Chvdc2Data =
          ComponentData<real_type,
                        index_type,
                        Chvdc2Parameters,
                        Chvdc2Buses,
                        Chvdc2SignalInputs,
                        Chvdc2SignalOutputs,
                        Chvdc2MonitorableVariables,
                        Chvdc2InitialValues>;

      /// Type of the manifest of the CHVDC2 data
      using Chvdc2Manifest = ComponentManifest<Chvdc2Parameters,
                                               Chvdc2Buses,
                                               Chvdc2SignalInputs,
                                               Chvdc2SignalOutputs,
                                               Chvdc2MonitorableVariables,
                                               Chvdc2InitialValues>;

      /// Units, symbols and descriptions of the CHVDC2 data
      inline constexpr Chvdc2Manifest CHVDC2_MANIFEST{
          .class_name     = "Chvdc2",
          .description    = "CHVDC2 is a generic model of a DC line between two line-commutated converters",
          .parameters     = {{
              {Chvdc2Parameters::Vrate, "kV", "V^\\mathrm{rate}", "DC voltage rating"},
              {Chvdc2Parameters::Irate, "A", "I^\\mathrm{rate}", "DC current rating"},
              {Chvdc2Parameters::Nrect, "integer", "N_R", "Number of bridges in series, rectifier"},
              {Chvdc2Parameters::Ninv, "integer", "N_I", "Number of bridges in series, inverter"},
              {Chvdc2Parameters::Xcr, "Ohm", "X_{cR}", "Commutating reactance per bridge, rectifier"},
              {Chvdc2Parameters::Xci, "Ohm", "X_{cI}", "Commutating reactance per bridge, inverter"},
              {Chvdc2Parameters::Rcr, "Ohm", "R_{cR}", "Commutating resistance per bridge, rectifier"},
              {Chvdc2Parameters::Rci, "Ohm", "R_{cI}", "Commutating resistance per bridge, inverter"},
              {Chvdc2Parameters::Dbaser, "kV", "D_R", "Nominal valve-side voltage, rectifier"},
              {Chvdc2Parameters::Dbasei, "kV", "D_I", "Nominal valve-side voltage, inverter"},
              {Chvdc2Parameters::Tapr, "p.u.", "\\tau_R", "Total tap ratio of the rectifier transformer"},
              {Chvdc2Parameters::Tapi, "p.u.", "\\tau_I", "Total tap ratio of the inverter transformer"},
              {Chvdc2Parameters::Vdioder, "kV", "U_{dR}", "Diode voltage drop per bridge, rectifier"},
              {Chvdc2Parameters::Vdiodei, "kV", "U_{dI}", "Diode voltage drop per bridge, inverter"},
              {Chvdc2Parameters::Rdc, "Ohm", "R_\\mathrm{dc}", "Resistance of the DC line"},
              {Chvdc2Parameters::Flag, "boolean", "s_\\mathrm{AC}", "AC voltage-dependent current limits in service"},
              {Chvdc2Parameters::Talpr, "s", "T_{\\alpha R}", "Firing angle lag of the rectifier"},
              {Chvdc2Parameters::Kir, "deg/(p.u. s)", "K_{iR}", "Current control integral gain, rectifier"},
              {Chvdc2Parameters::Kpr, "deg/p.u.", "K_{pR}", "Current control proportional gain, rectifier"},
              {Chvdc2Parameters::Alpha_max_r, "deg", "\\alpha_R^{\\max}", "Maximum firing angle of the rectifier"},
              {Chvdc2Parameters::Alpha_min_r, "deg", "\\alpha_R^{\\min}", "Minimum firing angle of the rectifier"},
              {Chvdc2Parameters::Idc_margin_r, "p.u.", "\\delta_R", "Current margin of the rectifier"},
              {Chvdc2Parameters::maxc, "-", "x_E^{\\max}", "Maximum current error signal of the maximum angle"},
              {Chvdc2Parameters::minc, "-", "x_E^{\\min}", "Minimum current error signal of the maximum angle"},
              {Chvdc2Parameters::rmax, "deg/s", "r^{\\max}", "Maximum rate of the firing angles"},
              {Chvdc2Parameters::rmin, "deg/s", "r^{\\min}", "Minimum rate of the firing angles"},
              {Chvdc2Parameters::Tr, "s", "T_M", "Measurement lag of DC currents and AC voltages"},
              {Chvdc2Parameters::Talpi, "s", "T_{\\alpha I}", "Firing angle lag of the inverter"},
              {Chvdc2Parameters::Kii, "deg/(p.u. s)", "K_{iI}", "Current control integral gain, inverter"},
              {Chvdc2Parameters::Kpi, "deg/p.u.", "K_{pI}", "Current control proportional gain, inverter"},
              {Chvdc2Parameters::Kcos, "p.u.", "K_\\mathrm{cos}", "Gain of the maximum angle on the current order"},
              {Chvdc2Parameters::Kref, "p.u.", "K_F", "Current order gain of the maximum angle"},
              {Chvdc2Parameters::Tref, "s", "T_F", "Current order lag of the maximum angle"},
              {Chvdc2Parameters::Kmax, "p.u.", "K_E", "Current error gain of the maximum angle"},
              {Chvdc2Parameters::Tmax, "s", "T_E", "Current error lag of the maximum angle"},
              {Chvdc2Parameters::cosmin_i, "-", "c_\\beta^{\\max}", "Maximum cosine of the advance angle"},
              {Chvdc2Parameters::Alpha_min_i, "deg", "\\alpha_I^{\\min}", "Minimum firing angle of the inverter"},
              {Chvdc2Parameters::Idc_margin_i, "p.u.", "\\delta_I", "Current margin of the inverter"},
              {Chvdc2Parameters::Imax1, "p.u.", "I_1", "Current 1 of the DC voltage-dependent limit"},
              {Chvdc2Parameters::Imax2, "p.u.", "I_2", "Current 2 of the DC voltage-dependent limit"},
              {Chvdc2Parameters::V1, "p.u.", "U_1", "Voltage 1 of the DC voltage-dependent limit"},
              {Chvdc2Parameters::V2, "p.u.", "U_2", "Voltage 2 of the DC voltage-dependent limit"},
              {Chvdc2Parameters::Tur, "s", "T_{uR}", "Lag of the rising DC voltage, rectifier"},
              {Chvdc2Parameters::Tdr, "s", "T_{dR}", "Lag of the falling DC voltage, rectifier"},
              {Chvdc2Parameters::Tui, "s", "T_{uI}", "Lag of the rising DC voltage, inverter"},
              {Chvdc2Parameters::Tdi, "s", "T_{dI}", "Lag of the falling DC voltage, inverter"},
              {Chvdc2Parameters::Imax_lim, "p.u.", "I^{\\max}", "Maximum AC voltage-dependent limit"},
              {Chvdc2Parameters::Imin_lim, "p.u.", "I^{\\min}", "Minimum AC voltage-dependent limit"},
              {Chvdc2Parameters::max_err, "p.u.", "e_V^{\\max}", "Maximum AC voltage error"},
              {Chvdc2Parameters::min_err, "p.u.", "e_V^{\\min}", "Minimum AC voltage error"},
              {Chvdc2Parameters::Tvd, "s", "T_\\mathrm{vd}", "Integral time constant of the AC voltage-dependent limits"},
              {Chvdc2Parameters::Vac_ref, "p.u.", "V_\\mathrm{ac}^\\mathrm{ref}", "Voltage reference of the AC voltage-dependent limits"},
              {Chvdc2Parameters::alpha_max_ram, "deg", "\\alpha_\\mathrm{ram}", "Maximum angle of the minimum angle limiter"},
              {Chvdc2Parameters::Tram, "s", "T_W", "Washout time constant of the minimum angle limiter"},
              {Chvdc2Parameters::Vram, "p.u.", "V_A", "Voltage that starts the minimum angle limiter"},
              {Chvdc2Parameters::Ttram, "s", "T_A", "Minimum duration of the minimum angle limiter"},
              {Chvdc2Parameters::Lline, "mH", "L", "Inductance of the DC line"},
              {Chvdc2Parameters::Lsmr_rec, "mH", "L_{sR}", "Inductance of the smoothing reactor, rectifier"},
              {Chvdc2Parameters::Lsmr_inv, "mH", "L_{sI}", "Inductance of the smoothing reactor, inverter"},
              {Chvdc2Parameters::C, "uF", "C", "Capacitance of the DC line"},
              {Chvdc2Parameters::gamma_cf, "deg", "\\gamma_B", "Extinction angle that causes a commutation failure"},
              {Chvdc2Parameters::Tcf, "s", "T_B", "Minimum duration of a commutation failure"},
              {Chvdc2Parameters::Vac_ucf, "p.u.", "V_B", "Voltage above which the inverter recovers"},
          }},
          .buses          = {{
              {Chvdc2Buses::bus1, "Bus-1 terminal"},
              {Chvdc2Buses::bus2, "Bus-2 terminal"},
          }},
          .inputs         = {{
              {Chvdc2SignalInputs::idcref, "DC current reference"},
              {Chvdc2SignalInputs::iaux, "Auxiliary current signal"},
              {Chvdc2SignalInputs::cosref, "Reference of the maximum angle of the inverter"},
          }},
          .outputs        = {},
          .monitors       = {{
              {Chvdc2MonitorableVariables::p1, "p.u.", "Active power into bus 1, system base"},
              {Chvdc2MonitorableVariables::q1, "p.u.", "Reactive power into bus 1, system base"},
              {Chvdc2MonitorableVariables::p2, "p.u.", "Active power into bus 2, system base"},
              {Chvdc2MonitorableVariables::q2, "p.u.", "Reactive power into bus 2, system base"},
              {Chvdc2MonitorableVariables::udcrect, "kV", "DC voltage of the rectifier"},
              {Chvdc2MonitorableVariables::udcinv, "kV", "DC voltage of the inverter"},
              {Chvdc2MonitorableVariables::idcrect, "kA", "DC current of the rectifier"},
              {Chvdc2MonitorableVariables::idcinv, "kA", "DC current of the inverter"},
              {Chvdc2MonitorableVariables::alpha, "deg", "Firing angle of the rectifier"},
              {Chvdc2MonitorableVariables::gamma, "deg", "Extinction angle of the inverter"},
              {Chvdc2MonitorableVariables::bypass, "-", "Commutation failure active"},
          }},
          .initial_values = {{
              {Chvdc2InitialValues::ir1, "p.u.", "Initial real current into bus 1 on system base"},
              {Chvdc2InitialValues::ii1, "p.u.", "Initial imaginary current into bus 1 on system base"},
              {Chvdc2InitialValues::ir2, "p.u.", "Initial real current into bus 2 on system base"},
              {Chvdc2InitialValues::ii2, "p.u.", "Initial imaginary current into bus 2 on system base"},
              {Chvdc2InitialValues::in_service, "boolean", "Initial service status"},
              {Chvdc2InitialValues::udc, "kV", "Initial DC voltage of the rectifier"},
              {Chvdc2InitialValues::idc, "kA", "Initial current of the DC line"},
              {Chvdc2InitialValues::idcref, "kA", "DC current reference"},
              {Chvdc2InitialValues::iaux, "kA", "Auxiliary current signal"},
              {Chvdc2InitialValues::cosref, "-", "Reference of the maximum angle of the inverter"},
          }},
      };

      static_assert(CHVDC2_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
