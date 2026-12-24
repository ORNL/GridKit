/**
 * @file CrcmgvData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the CRCMGV governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the CRCMGV governor model.
      enum class CrcmgvParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ High-pressure power base
        mvalp,  ///< \f$S^\mathrm{LP}\f$ Low-pressure power base
        PmaxHP, ///< \f$P^{\max,\mathrm{HP}}\f$ High-pressure maximum power
        RHP,    ///< \f$R^\mathrm{HP}\f$ High-pressure droop
        T1HP,   ///< \f$T_1^\mathrm{HP}\f$ High-pressure governor time constant
        FHP,    ///< \f$F^\mathrm{HP}\f$ High-pressure power fraction ahead of the reheater
        T3HP,   ///< \f$T_3^\mathrm{HP}\f$ High-pressure servo time constant
        T4HP,   ///< \f$T_4^\mathrm{HP}\f$ High-pressure steam chest time constant
        T5HP,   ///< \f$T_5^\mathrm{HP}\f$ High-pressure reheater time constant
        DHHP,   ///< \f$D_\mathrm{H}^\mathrm{HP}\f$ High-pressure damping factor
        PmaxLP, ///< \f$P^{\max,\mathrm{LP}}\f$ Low-pressure maximum power
        RLP,    ///< \f$R^\mathrm{LP}\f$ Low-pressure droop
        T1LP,   ///< \f$T_1^\mathrm{LP}\f$ Low-pressure governor time constant
        FLP,    ///< \f$F^\mathrm{LP}\f$ Low-pressure power fraction ahead of the reheater
        T3LP,   ///< \f$T_3^\mathrm{LP}\f$ Low-pressure servo time constant
        T4LP,   ///< \f$T_4^\mathrm{LP}\f$ Low-pressure steam chest time constant
        T5LP,   ///< \f$T_5^\mathrm{LP}\f$ Low-pressure reheater time constant
        DHLP,   ///< \f$D_\mathrm{H}^\mathrm{LP}\f$ Low-pressure damping factor
      };

      /// Buses for the CRCMGV governor model.
      enum class CrcmgvBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the CRCMGV governor model.
      enum class CrcmgvSignalInputs : size_t
      {
        speed,   ///< Optional high-pressure machine speed deviation signal ID
        speedlp, ///< Optional low-pressure machine speed deviation signal ID
        pref,    ///< Optional high-pressure power reference signal ID
        preflp,  ///< Optional low-pressure power reference signal ID
      };

      /// Signal outputs for the CRCMGV governor model.
      enum class CrcmgvSignalOutputs : size_t
      {
        pmech,   ///< Required high-pressure mechanical power output signal ID
        pmechlp, ///< Required low-pressure mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class CrcmgvMonitorableVariables : size_t
      {
        pmech,   ///< High-pressure mechanical power output (system base)
        pmechlp, ///< Low-pressure mechanical power output (system base)
      };

      /// Initial values for the CRCMGV governor model.
      enum class CrcmgvInitialValues : size_t
      {
        pmech,   ///< High-pressure mechanical power output
        pmechlp, ///< Low-pressure mechanical power output
        speed,   ///< High-pressure machine speed deviation
        speedlp, ///< Low-pressure machine speed deviation
        pref,    ///< High-pressure power reference
        preflp,  ///< Low-pressure power reference
      };

      /**
       * @brief Model data for CRCMGV: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Crcmgv
       */
      template <typename real_type, typename index_type>
      using CrcmgvData =
          ComponentData<real_type,
                        index_type,
                        CrcmgvParameters,
                        CrcmgvBuses,
                        CrcmgvSignalInputs,
                        CrcmgvSignalOutputs,
                        CrcmgvMonitorableVariables,
                        CrcmgvInitialValues>;

      /// Type of the manifest of the CRCMGV data
      using CrcmgvManifest = ComponentManifest<CrcmgvParameters,
                                               CrcmgvBuses,
                                               CrcmgvSignalInputs,
                                               CrcmgvSignalOutputs,
                                               CrcmgvMonitorableVariables,
                                               CrcmgvInitialValues>;

      /// Units, symbols and descriptions of the CRCMGV data
      inline constexpr CrcmgvManifest CRCMGV_MANIFEST{
          .class_name     = "Crcmgv",
          .description    = "Cross-compound turbine-governor model for a high- and a low-pressure machine",
          .parameters     = {{
              {CrcmgvParameters::mva, "MVA", "S^\\mathrm{base}", "High-pressure power base"},
              {CrcmgvParameters::mvalp, "MVA", "S^\\mathrm{LP}", "Low-pressure power base"},
              {CrcmgvParameters::PmaxHP, "p.u.", "P^{\\max,\\mathrm{HP}}", "High-pressure maximum power"},
              {CrcmgvParameters::RHP, "p.u.", "R^\\mathrm{HP}", "High-pressure droop"},
              {CrcmgvParameters::T1HP, "s", "T_1^\\mathrm{HP}", "High-pressure governor time constant"},
              {CrcmgvParameters::FHP, "p.u.", "F^\\mathrm{HP}", "High-pressure power fraction ahead of the reheater"},
              {CrcmgvParameters::T3HP, "s", "T_3^\\mathrm{HP}", "High-pressure servo time constant"},
              {CrcmgvParameters::T4HP, "s", "T_4^\\mathrm{HP}", "High-pressure steam chest time constant"},
              {CrcmgvParameters::T5HP, "s", "T_5^\\mathrm{HP}", "High-pressure reheater time constant"},
              {CrcmgvParameters::DHHP, "p.u.", "D_\\mathrm{H}^\\mathrm{HP}", "High-pressure damping factor"},
              {CrcmgvParameters::PmaxLP, "p.u.", "P^{\\max,\\mathrm{LP}}", "Low-pressure maximum power"},
              {CrcmgvParameters::RLP, "p.u.", "R^\\mathrm{LP}", "Low-pressure droop"},
              {CrcmgvParameters::T1LP, "s", "T_1^\\mathrm{LP}", "Low-pressure governor time constant"},
              {CrcmgvParameters::FLP, "p.u.", "F^\\mathrm{LP}", "Low-pressure power fraction ahead of the reheater"},
              {CrcmgvParameters::T3LP, "s", "T_3^\\mathrm{LP}", "Low-pressure servo time constant"},
              {CrcmgvParameters::T4LP, "s", "T_4^\\mathrm{LP}", "Low-pressure steam chest time constant"},
              {CrcmgvParameters::T5LP, "s", "T_5^\\mathrm{LP}", "Low-pressure reheater time constant"},
              {CrcmgvParameters::DHLP, "p.u.", "D_\\mathrm{H}^\\mathrm{LP}", "Low-pressure damping factor"},
          }},
          .buses          = {{
              {CrcmgvBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {CrcmgvSignalInputs::speed, "High-pressure machine speed deviation"},
              {CrcmgvSignalInputs::speedlp, "Low-pressure machine speed deviation"},
              {CrcmgvSignalInputs::pref, "High-pressure power reference, system base"},
              {CrcmgvSignalInputs::preflp, "Low-pressure power reference, system base"},
          }},
          .outputs        = {{
              {CrcmgvSignalOutputs::pmech, "High-pressure mechanical power output"},
              {CrcmgvSignalOutputs::pmechlp, "Low-pressure mechanical power output"},
          }},
          .monitors       = {{
              {CrcmgvMonitorableVariables::pmech, "p.u.", "High-pressure mechanical power output, system base"},
              {CrcmgvMonitorableVariables::pmechlp, "p.u.", "Low-pressure mechanical power output, system base"},
          }},
          .initial_values = {{
              {CrcmgvInitialValues::pmech, "p.u.", "High-pressure mechanical power output"},
              {CrcmgvInitialValues::pmechlp, "p.u.", "Low-pressure mechanical power output"},
              {CrcmgvInitialValues::speed, "p.u.", "High-pressure machine speed deviation"},
              {CrcmgvInitialValues::speedlp, "p.u.", "Low-pressure machine speed deviation"},
              {CrcmgvInitialValues::pref, "p.u.", "High-pressure power reference"},
              {CrcmgvInitialValues::preflp, "p.u.", "Low-pressure power reference"},
          }},
      };

      static_assert(CRCMGV_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
