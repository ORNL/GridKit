/**
 * @file MexsData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the MEXS exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the MEXS exciter model.
      enum class MexsParameters : size_t
      {
        Ka,  ///< \f$K_A\f$ Regulator gain
        Ta,  ///< \f$T_A\f$ Regulator time constant
        Rex, ///< \f$R_\mathrm{ex}\f$ Effective output resistance
      };

      /// Buses for the MEXS exciter model.
      enum class MexsBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the MEXS exciter model.
      enum class MexsSignalInputs : size_t
      {
        ifd,  ///< Optional machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
      };

      /// Signal outputs for the MEXS exciter model.
      enum class MexsSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class MexsMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        va,  ///< Regulator output
      };

      /// Initial values for the MEXS exciter model.
      enum class MexsInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ifd,  ///< Machine field current
        vs,   ///< Stabilizer input signal
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for MEXS: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Mexs
       */
      template <typename real_type, typename index_type>
      using MexsData =
          ComponentData<real_type,
                        index_type,
                        MexsParameters,
                        MexsBuses,
                        MexsSignalInputs,
                        MexsSignalOutputs,
                        MexsMonitorableVariables,
                        MexsInitialValues>;

      /// Type of the manifest of the MEXS data
      using MexsManifest = ComponentManifest<MexsParameters,
                                             MexsBuses,
                                             MexsSignalInputs,
                                             MexsSignalOutputs,
                                             MexsMonitorableVariables,
                                             MexsInitialValues>;

      /// Units, symbols and descriptions of the MEXS data
      inline constexpr MexsManifest MEXS_MANIFEST{
          .class_name     = "Mexs",
          .description    = "Manual excitation control with field circuit resistance",
          .parameters     = {{
              {MexsParameters::Ka, "p.u.", "K_A", "Regulator gain"},
              {MexsParameters::Ta, "s", "T_A", "Regulator time constant"},
              {MexsParameters::Rex, "p.u.", "R_\\mathrm{ex}", "Effective output resistance"},
          }},
          .buses          = {{
              {MexsBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {MexsSignalInputs::ifd, "Machine field current"},
              {MexsSignalInputs::vref, "Voltage-control reference"},
              {MexsSignalInputs::vs, "Stabilizer input signal"},
          }},
          .outputs        = {{
              {MexsSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {MexsMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {MexsMonitorableVariables::va, "p.u.", "Regulator output"},
          }},
          .initial_values = {{
              {MexsInitialValues::efd, "p.u.", "Field-voltage output"},
              {MexsInitialValues::ifd, "p.u.", "Machine field current"},
              {MexsInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {MexsInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(MEXS_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
