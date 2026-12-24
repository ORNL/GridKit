/**
 * @file PfqrgData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the PFQRG regulator model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Parameter keys for the PFQRG regulator model.
      enum class PfqrgParameters : size_t
      {
        mva, ///< \f$S^\mathrm{mach}\f$ Machine power base
        J,   ///< \f$J\f$ Control mode
        Kp,  ///< \f$K_P\f$ Proportional gain
        Ki,  ///< \f$K_I\f$ Integral gain
        Max, ///< \f$V_S^{\max}\f$ Output limit
      };

      /// Buses for the PFQRG regulator model.
      enum class PfqrgBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the PFQRG regulator model.
      enum class PfqrgSignalInputs : size_t
      {
        ir,    ///< Required machine terminal current, real component signal ID
        ii,    ///< Required machine terminal current, imaginary component signal ID
        qref,  ///< Optional reactive power reference signal ID
        pfref, ///< Optional signed power factor reference signal ID
      };

      /// Signal outputs for the PFQRG regulator model.
      enum class PfqrgSignalOutputs : size_t
      {
        output, ///< Optional limited supplementary signal signal ID
      };

      /// Variables available through the monitor interface.
      enum class PfqrgMonitorableVariables : size_t
      {
        vss, ///< Limited supplementary signal
      };

      /// Initial values for the PFQRG regulator model.
      enum class PfqrgInitialValues : size_t
      {
        output, ///< Limited supplementary signal
        ir,     ///< Machine terminal current, real component
        ii,     ///< Machine terminal current, imaginary component
        qref,   ///< Reactive power reference
        pfref,  ///< Signed power factor reference
      };

      /**
       * @brief Model data for PFQRG: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Pfqrg
       */
      template <typename real_type, typename index_type>
      using PfqrgData =
          ComponentData<real_type,
                        index_type,
                        PfqrgParameters,
                        PfqrgBuses,
                        PfqrgSignalInputs,
                        PfqrgSignalOutputs,
                        PfqrgMonitorableVariables,
                        PfqrgInitialValues>;

      /// Type of the manifest of the PFQRG data
      using PfqrgManifest = ComponentManifest<PfqrgParameters,
                                              PfqrgBuses,
                                              PfqrgSignalInputs,
                                              PfqrgSignalOutputs,
                                              PfqrgMonitorableVariables,
                                              PfqrgInitialValues>;

      /// Units, symbols and descriptions of the PFQRG data
      inline constexpr PfqrgManifest PFQRG_MANIFEST{
          .class_name     = "Pfqrg",
          .description    = "Power factor and reactive power regulator model for the supplementary excitation signal",
          .parameters     = {{
              {PfqrgParameters::mva, "MVA", "S^\\mathrm{mach}", "Machine power base"},
              {PfqrgParameters::J, "integer", "J", "Control mode"},
              {PfqrgParameters::Kp, "p.u.", "K_P", "Proportional gain"},
              {PfqrgParameters::Ki, "p.u./s", "K_I", "Integral gain"},
              {PfqrgParameters::Max, "p.u.", "V_S^{\\max}", "Output limit"},
          }},
          .buses          = {{
              {PfqrgBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {PfqrgSignalInputs::ir, "Machine terminal current, real component, system base"},
              {PfqrgSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {PfqrgSignalInputs::qref, "Reactive power reference, system base"},
              {PfqrgSignalInputs::pfref, "Signed power factor reference"},
          }},
          .outputs        = {{
              {PfqrgSignalOutputs::output, "Limited supplementary signal"},
          }},
          .monitors       = {{
              {PfqrgMonitorableVariables::vss, "p.u.", "Limited supplementary signal"},
          }},
          .initial_values = {{
              {PfqrgInitialValues::output, "p.u.", "Limited supplementary signal"},
              {PfqrgInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {PfqrgInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {PfqrgInitialValues::qref, "p.u.", "Reactive power reference"},
              {PfqrgInitialValues::pfref, "-", "Signed power factor reference"},
          }},
      };

      static_assert(PFQRG_MANIFEST.complete());
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
