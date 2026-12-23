/**
 * @file Esst5bData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ESST5B exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ESST5B exciter model.
      enum class Esst5bParameters : size_t
      {
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        Kr,    ///< \f$K_R\f$ Regulator gain
        T1,    ///< \f$T_1\f$ Firing circuit time constant
        Kc,    ///< \f$K_C\f$ Rectifier regulation factor
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum regulator output
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum regulator output
        Tc1,   ///< \f$T_{C1}\f$ First regulator lead time constant
        Tb1,   ///< \f$T_{B1}\f$ First regulator lag time constant
        Tc2,   ///< \f$T_{C2}\f$ Second regulator lead time constant
        Tb2,   ///< \f$T_{B2}\f$ Second regulator lag time constant
        Toc1,  ///< \f$T_{OC1}\f$ First over-excitation lead time constant
        Tob1,  ///< \f$T_{OB1}\f$ First over-excitation lag time constant
        Toc2,  ///< \f$T_{OC2}\f$ Second over-excitation lead time constant
        Tob2,  ///< \f$T_{OB2}\f$ Second over-excitation lag time constant
        Tuc1,  ///< \f$T_{UC1}\f$ First under-excitation lead time constant
        Tub1,  ///< \f$T_{UB1}\f$ First under-excitation lag time constant
        Tuc2,  ///< \f$T_{UC2}\f$ Second under-excitation lead time constant
        Tub2,  ///< \f$T_{UB2}\f$ Second under-excitation lag time constant
      };

      /// Buses for the ESST5B exciter model.
      enum class Esst5bBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ESST5B exciter model.
      enum class Esst5bSignalInputs : size_t
      {
        ifd,  ///< Optional machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the ESST5B exciter model.
      enum class Esst5bSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Esst5bMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Regulator output
      };

      /// Initial values for the ESST5B exciter model.
      enum class Esst5bInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ifd,  ///< Machine field current
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for ESST5B: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Esst5b
       */
      template <typename real_type, typename index_type>
      using Esst5bData =
          ComponentData<real_type,
                        index_type,
                        Esst5bParameters,
                        Esst5bBuses,
                        Esst5bSignalInputs,
                        Esst5bSignalOutputs,
                        Esst5bMonitorableVariables,
                        Esst5bInitialValues>;

      /// Type of the manifest of the ESST5B data
      using Esst5bManifest = ComponentManifest<Esst5bParameters,
                                               Esst5bBuses,
                                               Esst5bSignalInputs,
                                               Esst5bSignalOutputs,
                                               Esst5bMonitorableVariables,
                                               Esst5bInitialValues>;

      /// Units, symbols and descriptions of the ESST5B data
      inline constexpr Esst5bManifest ESST5B_MANIFEST{
          .class_name     = "Esst5b",
          .description    = "IEEE ST5B static excitation-system model with limiter-dependent lead-lag compensation",
          .parameters     = {{
              {Esst5bParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Esst5bParameters::Kr, "p.u.", "K_R", "Regulator gain"},
              {Esst5bParameters::T1, "s", "T_1", "Firing circuit time constant"},
              {Esst5bParameters::Kc, "p.u.", "K_C", "Rectifier regulation factor"},
              {Esst5bParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum regulator output"},
              {Esst5bParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum regulator output"},
              {Esst5bParameters::Tc1, "s", "T_{C1}", "First regulator lead time constant"},
              {Esst5bParameters::Tb1, "s", "T_{B1}", "First regulator lag time constant"},
              {Esst5bParameters::Tc2, "s", "T_{C2}", "Second regulator lead time constant"},
              {Esst5bParameters::Tb2, "s", "T_{B2}", "Second regulator lag time constant"},
              {Esst5bParameters::Toc1, "s", "T_{OC1}", "First over-excitation lead time constant"},
              {Esst5bParameters::Tob1, "s", "T_{OB1}", "First over-excitation lag time constant"},
              {Esst5bParameters::Toc2, "s", "T_{OC2}", "Second over-excitation lead time constant"},
              {Esst5bParameters::Tob2, "s", "T_{OB2}", "Second over-excitation lag time constant"},
              {Esst5bParameters::Tuc1, "s", "T_{UC1}", "First under-excitation lead time constant"},
              {Esst5bParameters::Tub1, "s", "T_{UB1}", "First under-excitation lag time constant"},
              {Esst5bParameters::Tuc2, "s", "T_{UC2}", "Second under-excitation lead time constant"},
              {Esst5bParameters::Tub2, "s", "T_{UB2}", "Second under-excitation lag time constant"},
          }},
          .buses          = {{
              {Esst5bBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Esst5bSignalInputs::ifd, "Machine field current"},
              {Esst5bSignalInputs::vref, "Voltage-control reference"},
              {Esst5bSignalInputs::vs, "Stabilizer input signal"},
              {Esst5bSignalInputs::vuel, "Under-excitation limiter input"},
              {Esst5bSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Esst5bSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Esst5bMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Esst5bMonitorableVariables::vr, "p.u.", "Regulator output"},
          }},
          .initial_values = {{
              {Esst5bInitialValues::efd, "p.u.", "Field-voltage output"},
              {Esst5bInitialValues::ifd, "p.u.", "Machine field current"},
              {Esst5bInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Esst5bInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Esst5bInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Esst5bInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(ESST5B_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
