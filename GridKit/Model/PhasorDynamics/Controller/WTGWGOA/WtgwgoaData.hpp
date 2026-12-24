/**
 * @file WtgwgoaData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WTGWGOA controller model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the WTGWGOA controller model.
      enum class WtgwgoaParameters : size_t
      {
        mva,   ///< \f$S^\mathrm{rate}\f$ Plant power base
        Vwgo,  ///< \f$V_\mathrm{wgo}\f$ Voltage that starts the sequence
        Pwgo1, ///< \f$P_{\mathrm{wgo}1}\f$ Reference during the fault
        rpw1,  ///< \f$r_{\mathrm{pw}1}\f$ Rate of the first ramp
        Pwgo2, ///< \f$P_{\mathrm{wgo}2}\f$ Reference after the first ramp
        rpw2,  ///< \f$r_{\mathrm{pw}2}\f$ Rate of the second ramp
        Thold, ///< \f$T_\mathrm{hold}\f$ Duration of the second level
        eps,   ///< \f$\epsilon\f$ Voltage margin of the recovery
        Tfltr, ///< \f$T_\mathrm{fltr}\f$ Voltage filter time constant
      };

      /// Buses for the WTGWGOA controller model.
      enum class WtgwgoaBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the WTGWGOA controller model.
      enum class WtgwgoaSignalInputs : size_t
      {
        pref0, ///< Optional active-power reference of the plant signal ID
      };

      /// Signal outputs for the WTGWGOA controller model.
      enum class WtgwgoaSignalOutputs : size_t
      {
        pref, ///< Required active-power reference of the converter signal ID
      };

      /// Variables available through the monitor interface.
      enum class WtgwgoaMonitorableVariables : size_t
      {
        pref,   ///< Active-power reference (system base)
        pwgo,   ///< Reference of the weak grid option (component base)
        vtfilt, ///< Filtered terminal voltage
      };

      /// Initial values for the WTGWGOA controller model.
      enum class WtgwgoaInitialValues : size_t
      {
        pref,  ///< Active-power reference of the converter
        pref0, ///< Active-power reference of the plant
      };

      /**
       * @brief Model data for WTGWGOA: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wtgwgoa
       */
      template <typename real_type, typename index_type>
      using WtgwgoaData =
          ComponentData<real_type,
                        index_type,
                        WtgwgoaParameters,
                        WtgwgoaBuses,
                        WtgwgoaSignalInputs,
                        WtgwgoaSignalOutputs,
                        WtgwgoaMonitorableVariables,
                        WtgwgoaInitialValues>;

      /// Type of the manifest of the WTGWGOA data
      using WtgwgoaManifest = ComponentManifest<WtgwgoaParameters,
                                                WtgwgoaBuses,
                                                WtgwgoaSignalInputs,
                                                WtgwgoaSignalOutputs,
                                                WtgwgoaMonitorableVariables,
                                                WtgwgoaInitialValues>;

      /// Units, symbols and descriptions of the WTGWGOA data
      inline constexpr WtgwgoaManifest WTGWGOA_MANIFEST{
          .class_name     = "Wtgwgoa",
          .description    = "WECC weak grid option model for the active-power reference of a wind plant",
          .parameters     = {{
              {WtgwgoaParameters::mva, "MVA", "S^\\mathrm{rate}", "Plant power base"},
              {WtgwgoaParameters::Vwgo, "p.u.", "V_\\mathrm{wgo}", "Voltage that starts the sequence"},
              {WtgwgoaParameters::Pwgo1, "p.u.", "P_{\\mathrm{wgo}1}", "Reference during the fault"},
              {WtgwgoaParameters::rpw1, "p.u./s", "r_{\\mathrm{pw}1}", "Rate of the first ramp"},
              {WtgwgoaParameters::Pwgo2, "p.u.", "P_{\\mathrm{wgo}2}", "Reference after the first ramp"},
              {WtgwgoaParameters::rpw2, "p.u./s", "r_{\\mathrm{pw}2}", "Rate of the second ramp"},
              {WtgwgoaParameters::Thold, "s", "T_\\mathrm{hold}", "Duration of the second level"},
              {WtgwgoaParameters::eps, "p.u.", "\\epsilon", "Voltage margin of the recovery"},
              {WtgwgoaParameters::Tfltr, "s", "T_\\mathrm{fltr}", "Voltage filter time constant"},
          }},
          .buses          = {{
              {WtgwgoaBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {WtgwgoaSignalInputs::pref0, "Active-power reference of the plant, system base"},
          }},
          .outputs        = {{
              {WtgwgoaSignalOutputs::pref, "Active-power reference of the converter"},
          }},
          .monitors       = {{
              {WtgwgoaMonitorableVariables::pref, "p.u.", "Active-power reference, system base"},
              {WtgwgoaMonitorableVariables::pwgo, "p.u.", "Reference of the weak grid option, component base"},
              {WtgwgoaMonitorableVariables::vtfilt, "p.u.", "Filtered terminal voltage"},
          }},
          .initial_values = {{
              {WtgwgoaInitialValues::pref, "p.u.", "Active-power reference of the converter"},
              {WtgwgoaInitialValues::pref0, "p.u.", "Active-power reference of the plant"},
          }},
      };

      static_assert(WTGWGOA_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
