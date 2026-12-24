/**
 * @file BpafcData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPAFC exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the BPAFC exciter model.
      enum class BpafcParameters : size_t
      {
        mva,   ///< \f$S^\mathrm{rate}\f$ Machine power base
        Rc,    ///< \f$R_C\f$ Load compensation resistance
        Xc,    ///< \f$X_C\f$ Load compensation reactance
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        Tb,    ///< \f$T_B\f$ Lead-lag denominator time constant
        Tc,    ///< \f$T_C\f$ Lead-lag numerator time constant
        Ka,    ///< \f$K_A\f$ Voltage-regulator gain
        Ta,    ///< \f$T_A\f$ Voltage-regulator time constant
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output
        Te,    ///< \f$T_E\f$ Exciter time constant
        Kf,    ///< \f$K_F\f$ Rate feedback gain
        Tf,    ///< \f$T_F\f$ Rate feedback time constant
        Kc,    ///< \f$K_C\f$ Rectifier loading factor
        Kd,    ///< \f$K_D\f$ Demagnetizing factor
        Ke,    ///< \f$K_E\f$ Exciter field resistance constant
      };

      /// Buses for the BPAFC exciter model.
      enum class BpafcBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the BPAFC exciter model.
      enum class BpafcSignalInputs : size_t
      {
        ir,   ///< Optional machine terminal current, real component signal ID
        ii,   ///< Optional machine terminal current, imaginary component signal ID
        ifd,  ///< Optional machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
      };

      /// Signal outputs for the BPAFC exciter model.
      enum class BpafcSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class BpafcMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Alternator voltage behind commutation
        vc,  ///< Filtered terminal voltage
        vr,  ///< Voltage-regulator output
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the BPAFC exciter model.
      enum class BpafcInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
        ifd,  ///< Machine field current
        vs,   ///< Stabilizer input signal
        vref, ///< Voltage-control reference
        ve,   ///< Alternator voltage behind commutation
      };

      /**
       * @brief Model data for BPAFC: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Bpafc
       */
      template <typename real_type, typename index_type>
      using BpafcData =
          ComponentData<real_type,
                        index_type,
                        BpafcParameters,
                        BpafcBuses,
                        BpafcSignalInputs,
                        BpafcSignalOutputs,
                        BpafcMonitorableVariables,
                        BpafcInitialValues>;

      /// Type of the manifest of the BPAFC data
      using BpafcManifest = ComponentManifest<BpafcParameters,
                                              BpafcBuses,
                                              BpafcSignalInputs,
                                              BpafcSignalOutputs,
                                              BpafcMonitorableVariables,
                                              BpafcInitialValues>;

      /// Units, symbols and descriptions of the BPAFC data
      inline constexpr BpafcManifest BPAFC_MANIFEST{
          .class_name     = "Bpafc",
          .description    = "BPA type FC WSCC type C (AC1) excitation-system model",
          .parameters     = {{
              {BpafcParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {BpafcParameters::Rc, "p.u.", "R_C", "Load compensation resistance"},
              {BpafcParameters::Xc, "p.u.", "X_C", "Load compensation reactance"},
              {BpafcParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {BpafcParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {BpafcParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {BpafcParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {BpafcParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {BpafcParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {BpafcParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {BpafcParameters::Te, "s", "T_E", "Exciter time constant"},
              {BpafcParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {BpafcParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {BpafcParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {BpafcParameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {BpafcParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
          }},
          .buses          = {{
              {BpafcBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {BpafcSignalInputs::ir, "Machine terminal current, real component, system base"},
              {BpafcSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {BpafcSignalInputs::ifd, "Machine field current"},
              {BpafcSignalInputs::vref, "Voltage-control reference"},
              {BpafcSignalInputs::vs, "Stabilizer input signal"},
          }},
          .outputs        = {{
              {BpafcSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {BpafcMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {BpafcMonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {BpafcMonitorableVariables::vc, "p.u.", "Filtered terminal voltage"},
              {BpafcMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {BpafcMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {BpafcInitialValues::efd, "p.u.", "Field-voltage output"},
              {BpafcInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {BpafcInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {BpafcInitialValues::ifd, "p.u.", "Machine field current"},
              {BpafcInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {BpafcInitialValues::vref, "p.u.", "Voltage-control reference"},
              {BpafcInitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(BPAFC_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
