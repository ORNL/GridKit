/**
 * @file EpcdcData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EPCDC converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the EPCDC converter model.
      enum class EpcdcParameters : size_t
      {
        ControlMode,               ///< \f$n_\mathrm{mode}\f$ Control mode
        PowerSpecifiedAtRectifier, ///< \f$s_P\f$ Terminal with the specified power
        VCMODE,                    ///< \f$U_\mathrm{cm}\f$ Inverter voltage below which power control becomes current control
        Nrect,                     ///< \f$N_R\f$ Number of bridges in series, rectifier
        Ninv,                      ///< \f$N_I\f$ Number of bridges in series, inverter
        Xcr,                       ///< \f$X_{cR}\f$ Commutating reactance per bridge, rectifier
        Xci,                       ///< \f$X_{cI}\f$ Commutating reactance per bridge, inverter
        Rcr,                       ///< \f$R_{cR}\f$ Commutating resistance per bridge, rectifier
        Rci,                       ///< \f$R_{cI}\f$ Commutating resistance per bridge, inverter
        Dbaser,                    ///< \f$D_R\f$ Nominal valve-side voltage, rectifier
        Dbasei,                    ///< \f$D_I\f$ Nominal valve-side voltage, inverter
        Tapr,                      ///< \f$\tau_R\f$ Total tap ratio of the rectifier transformer
        Tapi,                      ///< \f$\tau_I\f$ Total tap ratio of the inverter transformer
        Vdioder,                   ///< \f$U_{dR}\f$ Diode voltage drop per bridge, rectifier
        Vdiodei,                   ///< \f$U_{dI}\f$ Diode voltage drop per bridge, inverter
        Rdc,                       ///< \f$R_\mathrm{dc}\f$ Resistance of the DC line
        Rcomp,                     ///< \f$R_\mathrm{comp}\f$ Compounding resistance of the DC voltage reference
        alphamin,                  ///< \f$\alpha^{\min}\f$ Minimum firing angle of the rectifier
        gammamin,                  ///< \f$\gamma^{\min}\f$ Minimum extinction angle of the inverter
        tmeasv,                    ///< \f$T_{MV}\f$ Measurement lag of the DC voltage
        trdown,                    ///< \f$T_{dR}\f$ Current limit lag of the falling DC voltage, rectifier
        trup,                      ///< \f$T_{uR}\f$ Current limit lag of the rising DC voltage, rectifier
        tidown,                    ///< \f$T_{dI}\f$ Current limit lag of the falling DC voltage, inverter
        tiup,                      ///< \f$T_{uI}\f$ Current limit lag of the rising DC voltage, inverter
        v1r,                       ///< \f$U_{1R}\f$ Voltage 1 of the current limit, rectifier
        v2r,                       ///< \f$U_{2R}\f$ Voltage 2 of the current limit, rectifier
        v3r,                       ///< \f$U_{3R}\f$ Voltage 3 of the current limit, rectifier
        v4r,                       ///< \f$U_{4R}\f$ Voltage 4 of the current limit, rectifier
        c1r,                       ///< \f$I_{1R}\f$ Current 1 of the current limit, rectifier
        c2r,                       ///< \f$I_{2R}\f$ Current 2 of the current limit, rectifier
        v1i,                       ///< \f$U_{1I}\f$ Voltage 1 of the current limit, inverter
        v2i,                       ///< \f$U_{2I}\f$ Voltage 2 of the current limit, inverter
        v3i,                       ///< \f$U_{3I}\f$ Voltage 3 of the current limit, inverter
        v4i,                       ///< \f$U_{4I}\f$ Voltage 4 of the current limit, inverter
        c1i,                       ///< \f$I_{1I}\f$ Current 1 of the current limit, inverter
        c2i,                       ///< \f$I_{2I}\f$ Current 2 of the current limit, inverter
        cmin,                      ///< \f$I^{\min}\f$ Minimum current order
        cmax,                      ///< \f$I^{\max}\f$ Maximum current order
        vblock,                    ///< \f$V_{K1}\f$ AC voltage of the instantaneous block, rectifier
        vunbl,                     ///< \f$V_{KR}\f$ AC voltage above which the rectifier unblocks
        tblock,                    ///< \f$T_1\f$ Minimum duration of the instantaneous block
        vbypas,                    ///< \f$V_{B1}\f$ DC voltage of the instantaneous bypass, inverter
        vunby,                     ///< \f$V_{BR}\f$ AC voltage above which the inverter ends its bypass
        tbypas,                    ///< \f$T_4\f$ Minimum duration of the instantaneous bypass
        tcmode,                    ///< \f$T_7\f$ Minimum duration of the forced current control
        vdeblk,                    ///< \f$V_{K2}\f$ AC voltage of the delayed block, rectifier
        tdeblk,                    ///< \f$T_2\f$ Pickup time of the delayed block
        treblk,                    ///< \f$T_3\f$ Release time of the delayed block
        vacbyp,                    ///< \f$V_{B2}\f$ AC voltage of the delayed bypass, inverter
        tdebyp,                    ///< \f$T_5\f$ Pickup time of the delayed bypass
        tinbyp,                    ///< \f$T_6\f$ Release time of the delayed bypass
        vchange,                   ///< \f$V_{B3}\f$ Sudden AC voltage drop of the instantaneous bypass, inverter
        tvchange,                  ///< \f$T_V\f$ Time constant of the sudden change detector
        imarg,                     ///< \f$\Delta I\f$ Current margin
      };

      /// Buses for the EPCDC converter model.
      enum class EpcdcBuses : size_t
      {
        bus1, ///< Bus-1 terminal ID
        bus2, ///< Bus-2 terminal ID
      };

      /// Signal inputs for the EPCDC converter model.
      enum class EpcdcSignalInputs : size_t
      {
        pref,   ///< Optional active power reference signal ID
        paux,   ///< Optional auxiliary power input signal ID
        udcref, ///< Optional DC voltage reference signal ID
      };

      /// Signal outputs for the EPCDC converter model.
      enum class EpcdcSignalOutputs : size_t
      {
      };

      /// Variables available through the monitor interface.
      enum class EpcdcMonitorableVariables : size_t
      {
        p1,      ///< Active power into bus 1 (system base)
        q1,      ///< Reactive power into bus 1 (system base)
        p2,      ///< Active power into bus 2 (system base)
        q2,      ///< Reactive power into bus 2 (system base)
        udcrect, ///< DC voltage of the rectifier
        udcinv,  ///< DC voltage of the inverter
        idc,     ///< DC current from bus 1 to bus 2
        block,   ///< Rectifier blocked
        bypass,  ///< Inverter bypassed
      };

      /// Initial values for the EPCDC converter model.
      enum class EpcdcInitialValues : size_t
      {
        ir1,        ///< Initial real current into bus 1 on system base
        ii1,        ///< Initial imaginary current into bus 1 on system base
        ir2,        ///< Initial real current into bus 2 on system base
        ii2,        ///< Initial imaginary current into bus 2 on system base
        in_service, ///< Initial service status
        udc,        ///< Initial DC voltage of the rectifier
        idc,        ///< Initial current of the DC line
        pref,       ///< Active power reference
        paux,       ///< Auxiliary power input
        udcref,     ///< DC voltage reference
      };

      /**
       * @brief Model data for EPCDC: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Epcdc
       */
      template <typename real_type, typename index_type>
      using EpcdcData =
          ComponentData<real_type,
                        index_type,
                        EpcdcParameters,
                        EpcdcBuses,
                        EpcdcSignalInputs,
                        EpcdcSignalOutputs,
                        EpcdcMonitorableVariables,
                        EpcdcInitialValues>;

      /// Type of the manifest of the EPCDC data
      using EpcdcManifest = ComponentManifest<EpcdcParameters,
                                              EpcdcBuses,
                                              EpcdcSignalInputs,
                                              EpcdcSignalOutputs,
                                              EpcdcMonitorableVariables,
                                              EpcdcInitialValues>;

      /// Units, symbols and descriptions of the EPCDC data
      inline constexpr EpcdcManifest EPCDC_MANIFEST{
          .class_name     = "Epcdc",
          .description    = "EPCDC is a DC line between two line-commutated converters without firing angle dynamics",
          .parameters     = {{
              {EpcdcParameters::ControlMode, "integer", "n_\\mathrm{mode}", "Control mode"},
              {EpcdcParameters::PowerSpecifiedAtRectifier, "boolean", "s_P", "Terminal with the specified power"},
              {EpcdcParameters::VCMODE, "kV", "U_\\mathrm{cm}", "Inverter voltage below which power control becomes current control"},
              {EpcdcParameters::Nrect, "integer", "N_R", "Number of bridges in series, rectifier"},
              {EpcdcParameters::Ninv, "integer", "N_I", "Number of bridges in series, inverter"},
              {EpcdcParameters::Xcr, "Ohm", "X_{cR}", "Commutating reactance per bridge, rectifier"},
              {EpcdcParameters::Xci, "Ohm", "X_{cI}", "Commutating reactance per bridge, inverter"},
              {EpcdcParameters::Rcr, "Ohm", "R_{cR}", "Commutating resistance per bridge, rectifier"},
              {EpcdcParameters::Rci, "Ohm", "R_{cI}", "Commutating resistance per bridge, inverter"},
              {EpcdcParameters::Dbaser, "kV", "D_R", "Nominal valve-side voltage, rectifier"},
              {EpcdcParameters::Dbasei, "kV", "D_I", "Nominal valve-side voltage, inverter"},
              {EpcdcParameters::Tapr, "p.u.", "\\tau_R", "Total tap ratio of the rectifier transformer"},
              {EpcdcParameters::Tapi, "p.u.", "\\tau_I", "Total tap ratio of the inverter transformer"},
              {EpcdcParameters::Vdioder, "kV", "U_{dR}", "Diode voltage drop per bridge, rectifier"},
              {EpcdcParameters::Vdiodei, "kV", "U_{dI}", "Diode voltage drop per bridge, inverter"},
              {EpcdcParameters::Rdc, "Ohm", "R_\\mathrm{dc}", "Resistance of the DC line"},
              {EpcdcParameters::Rcomp, "Ohm", "R_\\mathrm{comp}", "Compounding resistance of the DC voltage reference"},
              {EpcdcParameters::alphamin, "deg", "\\alpha^{\\min}", "Minimum firing angle of the rectifier"},
              {EpcdcParameters::gammamin, "deg", "\\gamma^{\\min}", "Minimum extinction angle of the inverter"},
              {EpcdcParameters::tmeasv, "s", "T_{MV}", "Measurement lag of the DC voltage"},
              {EpcdcParameters::trdown, "s", "T_{dR}", "Current limit lag of the falling DC voltage, rectifier"},
              {EpcdcParameters::trup, "s", "T_{uR}", "Current limit lag of the rising DC voltage, rectifier"},
              {EpcdcParameters::tidown, "s", "T_{dI}", "Current limit lag of the falling DC voltage, inverter"},
              {EpcdcParameters::tiup, "s", "T_{uI}", "Current limit lag of the rising DC voltage, inverter"},
              {EpcdcParameters::v1r, "kV", "U_{1R}", "Voltage 1 of the current limit, rectifier"},
              {EpcdcParameters::v2r, "kV", "U_{2R}", "Voltage 2 of the current limit, rectifier"},
              {EpcdcParameters::v3r, "kV", "U_{3R}", "Voltage 3 of the current limit, rectifier"},
              {EpcdcParameters::v4r, "kV", "U_{4R}", "Voltage 4 of the current limit, rectifier"},
              {EpcdcParameters::c1r, "p.u.", "I_{1R}", "Current 1 of the current limit, rectifier"},
              {EpcdcParameters::c2r, "p.u.", "I_{2R}", "Current 2 of the current limit, rectifier"},
              {EpcdcParameters::v1i, "kV", "U_{1I}", "Voltage 1 of the current limit, inverter"},
              {EpcdcParameters::v2i, "kV", "U_{2I}", "Voltage 2 of the current limit, inverter"},
              {EpcdcParameters::v3i, "kV", "U_{3I}", "Voltage 3 of the current limit, inverter"},
              {EpcdcParameters::v4i, "kV", "U_{4I}", "Voltage 4 of the current limit, inverter"},
              {EpcdcParameters::c1i, "p.u.", "I_{1I}", "Current 1 of the current limit, inverter"},
              {EpcdcParameters::c2i, "p.u.", "I_{2I}", "Current 2 of the current limit, inverter"},
              {EpcdcParameters::cmin, "A", "I^{\\min}", "Minimum current order"},
              {EpcdcParameters::cmax, "A", "I^{\\max}", "Maximum current order"},
              {EpcdcParameters::vblock, "p.u.", "V_{K1}", "AC voltage of the instantaneous block, rectifier"},
              {EpcdcParameters::vunbl, "p.u.", "V_{KR}", "AC voltage above which the rectifier unblocks"},
              {EpcdcParameters::tblock, "s", "T_1", "Minimum duration of the instantaneous block"},
              {EpcdcParameters::vbypas, "p.u.", "V_{B1}", "DC voltage of the instantaneous bypass, inverter"},
              {EpcdcParameters::vunby, "p.u.", "V_{BR}", "AC voltage above which the inverter ends its bypass"},
              {EpcdcParameters::tbypas, "s", "T_4", "Minimum duration of the instantaneous bypass"},
              {EpcdcParameters::tcmode, "s", "T_7", "Minimum duration of the forced current control"},
              {EpcdcParameters::vdeblk, "p.u.", "V_{K2}", "AC voltage of the delayed block, rectifier"},
              {EpcdcParameters::tdeblk, "s", "T_2", "Pickup time of the delayed block"},
              {EpcdcParameters::treblk, "s", "T_3", "Release time of the delayed block"},
              {EpcdcParameters::vacbyp, "p.u.", "V_{B2}", "AC voltage of the delayed bypass, inverter"},
              {EpcdcParameters::tdebyp, "s", "T_5", "Pickup time of the delayed bypass"},
              {EpcdcParameters::tinbyp, "s", "T_6", "Release time of the delayed bypass"},
              {EpcdcParameters::vchange, "p.u.", "V_{B3}", "Sudden AC voltage drop of the instantaneous bypass, inverter"},
              {EpcdcParameters::tvchange, "s", "T_V", "Time constant of the sudden change detector"},
              {EpcdcParameters::imarg, "A", "\\Delta I", "Current margin"},
          }},
          .buses          = {{
              {EpcdcBuses::bus1, "Bus-1 terminal"},
              {EpcdcBuses::bus2, "Bus-2 terminal"},
          }},
          .inputs         = {{
              {EpcdcSignalInputs::pref, "Active power reference, system base"},
              {EpcdcSignalInputs::paux, "Auxiliary power input, system base"},
              {EpcdcSignalInputs::udcref, "DC voltage reference"},
          }},
          .outputs        = {},
          .monitors       = {{
              {EpcdcMonitorableVariables::p1, "p.u.", "Active power into bus 1, system base"},
              {EpcdcMonitorableVariables::q1, "p.u.", "Reactive power into bus 1, system base"},
              {EpcdcMonitorableVariables::p2, "p.u.", "Active power into bus 2, system base"},
              {EpcdcMonitorableVariables::q2, "p.u.", "Reactive power into bus 2, system base"},
              {EpcdcMonitorableVariables::udcrect, "kV", "DC voltage of the rectifier"},
              {EpcdcMonitorableVariables::udcinv, "kV", "DC voltage of the inverter"},
              {EpcdcMonitorableVariables::idc, "kA", "DC current from bus 1 to bus 2"},
              {EpcdcMonitorableVariables::block, "-", "Rectifier blocked"},
              {EpcdcMonitorableVariables::bypass, "-", "Inverter bypassed"},
          }},
          .initial_values = {{
              {EpcdcInitialValues::ir1, "p.u.", "Initial real current into bus 1 on system base"},
              {EpcdcInitialValues::ii1, "p.u.", "Initial imaginary current into bus 1 on system base"},
              {EpcdcInitialValues::ir2, "p.u.", "Initial real current into bus 2 on system base"},
              {EpcdcInitialValues::ii2, "p.u.", "Initial imaginary current into bus 2 on system base"},
              {EpcdcInitialValues::in_service, "boolean", "Initial service status"},
              {EpcdcInitialValues::udc, "kV", "Initial DC voltage of the rectifier"},
              {EpcdcInitialValues::idc, "kA", "Initial current of the DC line"},
              {EpcdcInitialValues::pref, "p.u.", "Active power reference"},
              {EpcdcInitialValues::paux, "p.u.", "Auxiliary power input"},
              {EpcdcInitialValues::udcref, "kV", "DC voltage reference"},
          }},
      };

      static_assert(EPCDC_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
