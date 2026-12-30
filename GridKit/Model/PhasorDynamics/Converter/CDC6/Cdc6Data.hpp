/**
 * @file Cdc6Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the CDC6 converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the CDC6 converter model.
      enum class Cdc6Parameters : size_t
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
        AlphaMin,                  ///< \f$\alpha^{\min}\f$ Minimum firing angle of the rectifier
        GammaMin,                  ///< \f$\gamma^{\min}\f$ Minimum extinction angle of the inverter
        Tmeasv,                    ///< \f$T_{MV}\f$ Measurement lag of the DC voltage, inverter
        Vblock,                    ///< \f$V_{K1}\f$ AC voltage of the instantaneous block, rectifier
        Vunbl,                     ///< \f$V_{KR}\f$ AC voltage above which the rectifier unblocks
        Tblock,                    ///< \f$T_1\f$ Minimum duration of the instantaneous block
        Vbypas,                    ///< \f$V_{B1}\f$ DC voltage of the instantaneous bypass, inverter
        Vunby,                     ///< \f$V_{BR}\f$ AC voltage above which the inverter ends its bypass
        Tbypas,                    ///< \f$T_4\f$ Minimum duration of the instantaneous bypass
        Rsvolt,                    ///< \f$U_\mathrm{rs}\f$ DC voltage at the start of a restart
        Rscur,                     ///< \f$I_\mathrm{rs}\f$ DC current at the start of a restart
        Vramp,                     ///< \f$r_V^\mathrm{rs}\f$ Ramp rate of the DC voltage in a restart
        Cramp,                     ///< \f$r_I^\mathrm{rs}\f$ Ramp rate of the DC current in a restart
        C0,                        ///< \f$I_0\f$ Minimum current order
        V1,                        ///< \f$U_1\f$ Voltage 1 of the current limit
        C1,                        ///< \f$I_1\f$ Current 1 of the current limit
        V2,                        ///< \f$U_2\f$ Voltage 2 of the current limit
        C2,                        ///< \f$I_2\f$ Current 2 of the current limit
        V3,                        ///< \f$U_3\f$ Voltage 3 of the current limit
        C3,                        ///< \f$I_3\f$ Current 3 of the current limit
        Tcmode,                    ///< \f$T_7\f$ Minimum duration of the forced current control
        Vdeblk,                    ///< \f$V_{K2}\f$ AC voltage of the delayed block, rectifier
        Tdeblk,                    ///< \f$T_2\f$ Pickup time of the delayed block
        Treblk,                    ///< \f$T_3\f$ Release time of the delayed block
        Vinblk,                    ///< \f$V_{K3}\f$ AC voltage of the block by the inverter
        Tcomb,                     ///< \f$T_8\f$ Communication delay of the block by the inverter
        Vacbyp,                    ///< \f$V_{B2}\f$ AC voltage of the delayed bypass, inverter
        Tdebyp,                    ///< \f$T_5\f$ Pickup time of the delayed bypass
        Tinblk,                    ///< \f$T_9\f$ Release time of the block by the inverter
        Tinbyp,                    ///< \f$T_6\f$ Release time of the delayed bypass
        Tvrdc,                     ///< \f$T_{MR}\f$ Measurement lag of the DC voltage, rectifier
        Imarg,                     ///< \f$\Delta I\f$ Current margin
      };

      /// Buses for the CDC6 converter model.
      enum class Cdc6Buses : size_t
      {
        bus1, ///< Bus-1 terminal ID
        bus2, ///< Bus-2 terminal ID
      };

      /// Signal inputs for the CDC6 converter model.
      enum class Cdc6SignalInputs : size_t
      {
        pref,   ///< Optional active power reference signal ID
        paux,   ///< Optional auxiliary power input signal ID
        udcref, ///< Optional DC voltage reference signal ID
      };

      /// Signal outputs for the CDC6 converter model.
      enum class Cdc6SignalOutputs : size_t
      {
      };

      /// Variables available through the monitor interface.
      enum class Cdc6MonitorableVariables : size_t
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

      /// Initial values for the CDC6 converter model.
      enum class Cdc6InitialValues : size_t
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
       * @brief Model data for CDC6: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Cdc6
       */
      template <typename real_type, typename index_type>
      using Cdc6Data =
          ComponentData<real_type,
                        index_type,
                        Cdc6Parameters,
                        Cdc6Buses,
                        Cdc6SignalInputs,
                        Cdc6SignalOutputs,
                        Cdc6MonitorableVariables,
                        Cdc6InitialValues>;

      /// Type of the manifest of the CDC6 data
      using Cdc6Manifest = ComponentManifest<Cdc6Parameters,
                                             Cdc6Buses,
                                             Cdc6SignalInputs,
                                             Cdc6SignalOutputs,
                                             Cdc6MonitorableVariables,
                                             Cdc6InitialValues>;

      /// Units, symbols and descriptions of the CDC6 data
      inline constexpr Cdc6Manifest CDC6_MANIFEST{
          .class_name     = "Cdc6",
          .description    = "CDC6 is a DC line between two line-commutated converters without firing angle dynamics",
          .parameters     = {{
              {Cdc6Parameters::ControlMode, "integer", "n_\\mathrm{mode}", "Control mode"},
              {Cdc6Parameters::PowerSpecifiedAtRectifier, "boolean", "s_P", "Terminal with the specified power"},
              {Cdc6Parameters::VCMODE, "kV", "U_\\mathrm{cm}", "Inverter voltage below which power control becomes current control"},
              {Cdc6Parameters::Nrect, "integer", "N_R", "Number of bridges in series, rectifier"},
              {Cdc6Parameters::Ninv, "integer", "N_I", "Number of bridges in series, inverter"},
              {Cdc6Parameters::Xcr, "Ohm", "X_{cR}", "Commutating reactance per bridge, rectifier"},
              {Cdc6Parameters::Xci, "Ohm", "X_{cI}", "Commutating reactance per bridge, inverter"},
              {Cdc6Parameters::Rcr, "Ohm", "R_{cR}", "Commutating resistance per bridge, rectifier"},
              {Cdc6Parameters::Rci, "Ohm", "R_{cI}", "Commutating resistance per bridge, inverter"},
              {Cdc6Parameters::Dbaser, "kV", "D_R", "Nominal valve-side voltage, rectifier"},
              {Cdc6Parameters::Dbasei, "kV", "D_I", "Nominal valve-side voltage, inverter"},
              {Cdc6Parameters::Tapr, "p.u.", "\\tau_R", "Total tap ratio of the rectifier transformer"},
              {Cdc6Parameters::Tapi, "p.u.", "\\tau_I", "Total tap ratio of the inverter transformer"},
              {Cdc6Parameters::Vdioder, "kV", "U_{dR}", "Diode voltage drop per bridge, rectifier"},
              {Cdc6Parameters::Vdiodei, "kV", "U_{dI}", "Diode voltage drop per bridge, inverter"},
              {Cdc6Parameters::Rdc, "Ohm", "R_\\mathrm{dc}", "Resistance of the DC line"},
              {Cdc6Parameters::Rcomp, "Ohm", "R_\\mathrm{comp}", "Compounding resistance of the DC voltage reference"},
              {Cdc6Parameters::AlphaMin, "deg", "\\alpha^{\\min}", "Minimum firing angle of the rectifier"},
              {Cdc6Parameters::GammaMin, "deg", "\\gamma^{\\min}", "Minimum extinction angle of the inverter"},
              {Cdc6Parameters::Tmeasv, "s", "T_{MV}", "Measurement lag of the DC voltage, inverter"},
              {Cdc6Parameters::Vblock, "p.u.", "V_{K1}", "AC voltage of the instantaneous block, rectifier"},
              {Cdc6Parameters::Vunbl, "p.u.", "V_{KR}", "AC voltage above which the rectifier unblocks"},
              {Cdc6Parameters::Tblock, "s", "T_1", "Minimum duration of the instantaneous block"},
              {Cdc6Parameters::Vbypas, "p.u.", "V_{B1}", "DC voltage of the instantaneous bypass, inverter"},
              {Cdc6Parameters::Vunby, "p.u.", "V_{BR}", "AC voltage above which the inverter ends its bypass"},
              {Cdc6Parameters::Tbypas, "s", "T_4", "Minimum duration of the instantaneous bypass"},
              {Cdc6Parameters::Rsvolt, "kV", "U_\\mathrm{rs}", "DC voltage at the start of a restart"},
              {Cdc6Parameters::Rscur, "A", "I_\\mathrm{rs}", "DC current at the start of a restart"},
              {Cdc6Parameters::Vramp, "p.u./s", "r_V^\\mathrm{rs}", "Ramp rate of the DC voltage in a restart"},
              {Cdc6Parameters::Cramp, "p.u./s", "r_I^\\mathrm{rs}", "Ramp rate of the DC current in a restart"},
              {Cdc6Parameters::C0, "A", "I_0", "Minimum current order"},
              {Cdc6Parameters::V1, "kV", "U_1", "Voltage 1 of the current limit"},
              {Cdc6Parameters::C1, "A", "I_1", "Current 1 of the current limit"},
              {Cdc6Parameters::V2, "kV", "U_2", "Voltage 2 of the current limit"},
              {Cdc6Parameters::C2, "A", "I_2", "Current 2 of the current limit"},
              {Cdc6Parameters::V3, "kV", "U_3", "Voltage 3 of the current limit"},
              {Cdc6Parameters::C3, "A", "I_3", "Current 3 of the current limit"},
              {Cdc6Parameters::Tcmode, "s", "T_7", "Minimum duration of the forced current control"},
              {Cdc6Parameters::Vdeblk, "p.u.", "V_{K2}", "AC voltage of the delayed block, rectifier"},
              {Cdc6Parameters::Tdeblk, "s", "T_2", "Pickup time of the delayed block"},
              {Cdc6Parameters::Treblk, "s", "T_3", "Release time of the delayed block"},
              {Cdc6Parameters::Vinblk, "p.u.", "V_{K3}", "AC voltage of the block by the inverter"},
              {Cdc6Parameters::Tcomb, "s", "T_8", "Communication delay of the block by the inverter"},
              {Cdc6Parameters::Vacbyp, "p.u.", "V_{B2}", "AC voltage of the delayed bypass, inverter"},
              {Cdc6Parameters::Tdebyp, "s", "T_5", "Pickup time of the delayed bypass"},
              {Cdc6Parameters::Tinblk, "s", "T_9", "Release time of the block by the inverter"},
              {Cdc6Parameters::Tinbyp, "s", "T_6", "Release time of the delayed bypass"},
              {Cdc6Parameters::Tvrdc, "s", "T_{MR}", "Measurement lag of the DC voltage, rectifier"},
              {Cdc6Parameters::Imarg, "A", "\\Delta I", "Current margin"},
          }},
          .buses          = {{
              {Cdc6Buses::bus1, "Bus-1 terminal"},
              {Cdc6Buses::bus2, "Bus-2 terminal"},
          }},
          .inputs         = {{
              {Cdc6SignalInputs::pref, "Active power reference, system base"},
              {Cdc6SignalInputs::paux, "Auxiliary power input, system base"},
              {Cdc6SignalInputs::udcref, "DC voltage reference"},
          }},
          .outputs        = {},
          .monitors       = {{
              {Cdc6MonitorableVariables::p1, "p.u.", "Active power into bus 1, system base"},
              {Cdc6MonitorableVariables::q1, "p.u.", "Reactive power into bus 1, system base"},
              {Cdc6MonitorableVariables::p2, "p.u.", "Active power into bus 2, system base"},
              {Cdc6MonitorableVariables::q2, "p.u.", "Reactive power into bus 2, system base"},
              {Cdc6MonitorableVariables::udcrect, "kV", "DC voltage of the rectifier"},
              {Cdc6MonitorableVariables::udcinv, "kV", "DC voltage of the inverter"},
              {Cdc6MonitorableVariables::idc, "kA", "DC current from bus 1 to bus 2"},
              {Cdc6MonitorableVariables::block, "-", "Rectifier blocked"},
              {Cdc6MonitorableVariables::bypass, "-", "Inverter bypassed"},
          }},
          .initial_values = {{
              {Cdc6InitialValues::ir1, "p.u.", "Initial real current into bus 1 on system base"},
              {Cdc6InitialValues::ii1, "p.u.", "Initial imaginary current into bus 1 on system base"},
              {Cdc6InitialValues::ir2, "p.u.", "Initial real current into bus 2 on system base"},
              {Cdc6InitialValues::ii2, "p.u.", "Initial imaginary current into bus 2 on system base"},
              {Cdc6InitialValues::in_service, "boolean", "Initial service status"},
              {Cdc6InitialValues::udc, "kV", "Initial DC voltage of the rectifier"},
              {Cdc6InitialValues::idc, "kA", "Initial current of the DC line"},
              {Cdc6InitialValues::pref, "p.u.", "Active power reference"},
              {Cdc6InitialValues::paux, "p.u.", "Auxiliary power input"},
              {Cdc6InitialValues::udcref, "kV", "DC voltage reference"},
          }},
      };

      static_assert(CDC6_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
