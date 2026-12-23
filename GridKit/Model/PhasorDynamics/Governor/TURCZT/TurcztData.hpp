/**
 * @file TurcztData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the TURCZT governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the TURCZT governor model.
      enum class TurcztParameters : size_t
      {
        Trate,  ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
        SWITCH, ///< \f$s_\mathrm{st}\f$ Turbine type
        fDEAD,  ///< \f$f_\mathrm{dead}\f$ Frequency deadband half-width
        fMin,   ///< \f$f^{\min}\f$ Minimum frequency deviation
        fMax,   ///< \f$f^{\max}\f$ Maximum frequency deviation
        KKOR,   ///< \f$K_\mathrm{kor}\f$ Frequency correction gain
        KM,     ///< \f$K_M\f$ Power measurement gain
        KP,     ///< \f$K_P\f$ Power controller proportional gain
        SDEAD,  ///< \f$S_\mathrm{dead}\f$ Speed deadband half-width
        KSTAT,  ///< \f$K_\mathrm{stat}\f$ Speed droop gain
        KHP,    ///< \f$K_\mathrm{HP}\f$ High-pressure power fraction
        TC,     ///< \f$T_C\f$ Power transducer time constant
        TI,     ///< \f$T_I\f$ Power controller integral time constant
        TEHP,   ///< \f$T_\mathrm{EHP}\f$ Electro-hydraulic converter time constant
        TV,     ///< \f$T_V\f$ Valve servo time constant
        THP,    ///< \f$T_\mathrm{HP}\f$ High-pressure turbine time constant
        TR,     ///< \f$T_R\f$ Reheater time constant
        TW,     ///< \f$T_W\f$ Water inertia time constant
        NTmax,  ///< \f$N_T^{\max}\f$ Maximum power controller integral
        NTmin,  ///< \f$N_T^{\min}\f$ Minimum power controller integral
        Gmax,   ///< \f$G^{\max}\f$ Maximum valve opening
        Gmin,   ///< \f$G^{\min}\f$ Minimum valve opening
        Vmin,   ///< \f$V^{\min}\f$ Minimum valve velocity
        Vmax,   ///< \f$V^{\max}\f$ Maximum valve velocity
      };

      /// Buses for the TURCZT governor model.
      enum class TurcztBuses : size_t
      {
      };

      /// Signal inputs for the TURCZT governor model.
      enum class TurcztSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        freq,  ///< Optional bus frequency, absolute per unit signal ID
        pelec, ///< Required machine electrical power signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the TURCZT governor model.
      enum class TurcztSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class TurcztMonitorableVariables : size_t
      {
        pmech,    ///< Mechanical power output (system base)
        gate,     ///< Valve opening
        integral, ///< Power controller integral
        pmeas,    ///< Filtered electrical power (component base)
      };

      /// Initial values for the TURCZT governor model.
      enum class TurcztInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        freq,  ///< Bus frequency, absolute per unit
        pelec, ///< Machine electrical power
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
      };

      /**
       * @brief Model data for TURCZT: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Turczt
       */
      template <typename real_type, typename index_type>
      using TurcztData =
          ComponentData<real_type,
                        index_type,
                        TurcztParameters,
                        TurcztBuses,
                        TurcztSignalInputs,
                        TurcztSignalOutputs,
                        TurcztMonitorableVariables,
                        TurcztInitialValues>;

      /// Type of the manifest of the TURCZT data
      using TurcztManifest = ComponentManifest<TurcztParameters,
                                               TurcztBuses,
                                               TurcztSignalInputs,
                                               TurcztSignalOutputs,
                                               TurcztMonitorableVariables,
                                               TurcztInitialValues>;

      /// Units, symbols and descriptions of the TURCZT data
      inline constexpr TurcztManifest TURCZT_MANIFEST{
          .class_name     = "Turczt",
          .description    = "Czech steam and hydro turbine-governor model with an electrical power controller",
          .parameters     = {{
              {TurcztParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {TurcztParameters::SWITCH, "boolean", "s_\\mathrm{st}", "Turbine type"},
              {TurcztParameters::fDEAD, "p.u.", "f_\\mathrm{dead}", "Frequency deadband half-width"},
              {TurcztParameters::fMin, "p.u.", "f^{\\min}", "Minimum frequency deviation"},
              {TurcztParameters::fMax, "p.u.", "f^{\\max}", "Maximum frequency deviation"},
              {TurcztParameters::KKOR, "p.u.", "K_\\mathrm{kor}", "Frequency correction gain"},
              {TurcztParameters::KM, "p.u.", "K_M", "Power measurement gain"},
              {TurcztParameters::KP, "p.u.", "K_P", "Power controller proportional gain"},
              {TurcztParameters::SDEAD, "p.u.", "S_\\mathrm{dead}", "Speed deadband half-width"},
              {TurcztParameters::KSTAT, "p.u.", "K_\\mathrm{stat}", "Speed droop gain"},
              {TurcztParameters::KHP, "p.u.", "K_\\mathrm{HP}", "High-pressure power fraction"},
              {TurcztParameters::TC, "s", "T_C", "Power transducer time constant"},
              {TurcztParameters::TI, "s", "T_I", "Power controller integral time constant"},
              {TurcztParameters::TEHP, "s", "T_\\mathrm{EHP}", "Electro-hydraulic converter time constant"},
              {TurcztParameters::TV, "s", "T_V", "Valve servo time constant"},
              {TurcztParameters::THP, "s", "T_\\mathrm{HP}", "High-pressure turbine time constant"},
              {TurcztParameters::TR, "s", "T_R", "Reheater time constant"},
              {TurcztParameters::TW, "s", "T_W", "Water inertia time constant"},
              {TurcztParameters::NTmax, "p.u.", "N_T^{\\max}", "Maximum power controller integral"},
              {TurcztParameters::NTmin, "p.u.", "N_T^{\\min}", "Minimum power controller integral"},
              {TurcztParameters::Gmax, "p.u.", "G^{\\max}", "Maximum valve opening"},
              {TurcztParameters::Gmin, "p.u.", "G^{\\min}", "Minimum valve opening"},
              {TurcztParameters::Vmin, "p.u./s", "V^{\\min}", "Minimum valve velocity"},
              {TurcztParameters::Vmax, "p.u./s", "V^{\\max}", "Maximum valve velocity"},
          }},
          .buses          = {},
          .inputs         = {{
              {TurcztSignalInputs::speed, "Machine speed deviation"},
              {TurcztSignalInputs::freq, "Bus frequency, absolute per unit"},
              {TurcztSignalInputs::pelec, "Machine electrical power, system base"},
              {TurcztSignalInputs::pref, "Active-power reference, system base"},
              {TurcztSignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {TurcztSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {TurcztMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {TurcztMonitorableVariables::gate, "p.u.", "Valve opening"},
              {TurcztMonitorableVariables::integral, "p.u.", "Power controller integral"},
              {TurcztMonitorableVariables::pmeas, "p.u.", "Filtered electrical power, component base"},
          }},
          .initial_values = {{
              {TurcztInitialValues::pmech, "p.u.", "Mechanical power output"},
              {TurcztInitialValues::speed, "p.u.", "Machine speed deviation"},
              {TurcztInitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
              {TurcztInitialValues::pelec, "p.u.", "Machine electrical power"},
              {TurcztInitialValues::paux, "p.u.", "Auxiliary power input"},
              {TurcztInitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(TURCZT_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
