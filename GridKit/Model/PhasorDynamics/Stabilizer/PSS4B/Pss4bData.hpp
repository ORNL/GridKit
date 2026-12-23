/**
 * @file Pss4bData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the PSS4B stabilizer model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Parameter keys for the PSS4B stabilizer model.
      enum class Pss4bParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{mach}\f$ Machine power base
        CLI,    ///< \f$C_\mathrm{LI}\f$ Speed transducer numerator coefficient
        DLI,    ///< \f$D_\mathrm{LI}\f$ Speed transducer numerator coefficient
        ALI,    ///< \f$A_\mathrm{LI}\f$ Speed transducer denominator coefficient
        BLI,    ///< \f$B_\mathrm{LI}\f$ Speed transducer denominator coefficient
        BWLI1,  ///< \f$B_\mathrm{LI1}\f$ First low-band notch filter bandwidth
        WLI1,   ///< \f$\omega_\mathrm{LI1}\f$ First low-band notch filter frequency
        BWLI2,  ///< \f$B_\mathrm{LI2}\f$ Second low-band notch filter bandwidth
        WLI2,   ///< \f$\omega_\mathrm{LI2}\f$ Second low-band notch filter frequency
        TH,     ///< \f$T_H\f$ Power transducer lag time constant
        AH,     ///< \f$A_H\f$ Power transducer denominator coefficient
        BH,     ///< \f$B_H\f$ Power transducer denominator coefficient
        M,      ///< \f$M\f$ Power path lag time constant, twice the inertia constant
        BWH1,   ///< \f$B_\mathrm{H1}\f$ First high-band notch filter bandwidth
        WH1,    ///< \f$\omega_\mathrm{H1}\f$ First high-band notch filter frequency
        BWH2,   ///< \f$B_\mathrm{H2}\f$ Second high-band notch filter bandwidth
        WH2,    ///< \f$\omega_\mathrm{H2}\f$ Second high-band notch filter frequency
        KL1,    ///< \f$K_{L1}\f$ Low band first branch gain
        KL11,   ///< \f$K_{L11}\f$ Low band first branch lead-lag coefficient
        TL1,    ///< \f$T_{L1}\f$ Low band numerator time constant 1
        TL2,    ///< \f$T_{L2}\f$ Low band denominator time constant 2
        TL3,    ///< \f$T_{L3}\f$ Low band numerator time constant 3
        TL4,    ///< \f$T_{L4}\f$ Low band denominator time constant 4
        TL5,    ///< \f$T_{L5}\f$ Low band numerator time constant 5
        TL6,    ///< \f$T_{L6}\f$ Low band denominator time constant 6
        KL2,    ///< \f$K_{L2}\f$ Low band second branch gain
        KL17,   ///< \f$K_{L17}\f$ Low band second branch lead-lag coefficient
        TL7,    ///< \f$T_{L7}\f$ Low band numerator time constant 7
        TL8,    ///< \f$T_{L8}\f$ Low band denominator time constant 8
        TL9,    ///< \f$T_{L9}\f$ Low band numerator time constant 9
        TL10,   ///< \f$T_{L10}\f$ Low band denominator time constant 10
        TL11,   ///< \f$T_{L11}\f$ Low band numerator time constant 11
        TL12,   ///< \f$T_{L12}\f$ Low band denominator time constant 12
        KL,     ///< \f$K_L\f$ Low band gain
        VLmax,  ///< \f$V_L^{\max}\f$ Low band upper limit
        VLmin,  ///< \f$V_L^{\min}\f$ Low band lower limit
        KI1,    ///< \f$K_{I1}\f$ Intermediate band first branch gain
        KI11,   ///< \f$K_{I11}\f$ Intermediate band first branch lead-lag coefficient
        TI1,    ///< \f$T_{I1}\f$ Intermediate band numerator time constant 1
        TI2,    ///< \f$T_{I2}\f$ Intermediate band denominator time constant 2
        TI3,    ///< \f$T_{I3}\f$ Intermediate band numerator time constant 3
        TI4,    ///< \f$T_{I4}\f$ Intermediate band denominator time constant 4
        TI5,    ///< \f$T_{I5}\f$ Intermediate band numerator time constant 5
        TI6,    ///< \f$T_{I6}\f$ Intermediate band denominator time constant 6
        KI2,    ///< \f$K_{I2}\f$ Intermediate band second branch gain
        KI17,   ///< \f$K_{I17}\f$ Intermediate band second branch lead-lag coefficient
        TI7,    ///< \f$T_{I7}\f$ Intermediate band numerator time constant 7
        TI8,    ///< \f$T_{I8}\f$ Intermediate band denominator time constant 8
        TI9,    ///< \f$T_{I9}\f$ Intermediate band numerator time constant 9
        TI10,   ///< \f$T_{I10}\f$ Intermediate band denominator time constant 10
        TI11,   ///< \f$T_{I11}\f$ Intermediate band numerator time constant 11
        TI12,   ///< \f$T_{I12}\f$ Intermediate band denominator time constant 12
        KI,     ///< \f$K_I\f$ Intermediate band gain
        VImax,  ///< \f$V_I^{\max}\f$ Intermediate band upper limit
        VImin,  ///< \f$V_I^{\min}\f$ Intermediate band lower limit
        KH1,    ///< \f$K_{H1}\f$ High band first branch gain
        KH11,   ///< \f$K_{H11}\f$ High band first branch lead-lag coefficient
        TH1,    ///< \f$T_{H1}\f$ High band numerator time constant 1
        TH2,    ///< \f$T_{H2}\f$ High band denominator time constant 2
        TH3,    ///< \f$T_{H3}\f$ High band numerator time constant 3
        TH4,    ///< \f$T_{H4}\f$ High band denominator time constant 4
        TH5,    ///< \f$T_{H5}\f$ High band numerator time constant 5
        TH6,    ///< \f$T_{H6}\f$ High band denominator time constant 6
        KH2,    ///< \f$K_{H2}\f$ High band second branch gain
        KH17,   ///< \f$K_{H17}\f$ High band second branch lead-lag coefficient
        TH7,    ///< \f$T_{H7}\f$ High band numerator time constant 7
        TH8,    ///< \f$T_{H8}\f$ High band denominator time constant 8
        TH9,    ///< \f$T_{H9}\f$ High band numerator time constant 9
        TH10,   ///< \f$T_{H10}\f$ High band denominator time constant 10
        TH11,   ///< \f$T_{H11}\f$ High band numerator time constant 11
        TH12,   ///< \f$T_{H12}\f$ High band denominator time constant 12
        KH,     ///< \f$K_H\f$ High band gain
        VHmax,  ///< \f$V_H^{\max}\f$ High band upper limit
        VHmin,  ///< \f$V_H^{\min}\f$ High band lower limit
        VSTmax, ///< \f$V_\mathrm{ST}^{\max}\f$ Maximum stabilizer output
        VSTmin, ///< \f$V_\mathrm{ST}^{\min}\f$ Minimum stabilizer output
      };

      /// Buses for the PSS4B stabilizer model.
      enum class Pss4bBuses : size_t
      {
      };

      /// Signal inputs for the PSS4B stabilizer model.
      enum class Pss4bSignalInputs : size_t
      {
        speed, ///< Required machine speed deviation signal ID
        pelec, ///< Required machine electrical power signal ID
      };

      /// Signal outputs for the PSS4B stabilizer model.
      enum class Pss4bSignalOutputs : size_t
      {
        output, ///< Optional limited stabilizer signal signal ID
      };

      /// Variables available through the monitor interface.
      enum class Pss4bMonitorableVariables : size_t
      {
        vss, ///< Limited stabilizer signal
        wli, ///< Low and intermediate band input
        wh,  ///< High band input
      };

      /// Initial values for the PSS4B stabilizer model.
      enum class Pss4bInitialValues : size_t
      {
        output, ///< Limited stabilizer signal
        speed,  ///< Machine speed deviation
        pelec,  ///< Machine electrical power
      };

      /**
       * @brief Model data for PSS4B: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Pss4b
       */
      template <typename real_type, typename index_type>
      using Pss4bData =
          ComponentData<real_type,
                        index_type,
                        Pss4bParameters,
                        Pss4bBuses,
                        Pss4bSignalInputs,
                        Pss4bSignalOutputs,
                        Pss4bMonitorableVariables,
                        Pss4bInitialValues>;

      /// Type of the manifest of the PSS4B data
      using Pss4bManifest = ComponentManifest<Pss4bParameters,
                                              Pss4bBuses,
                                              Pss4bSignalInputs,
                                              Pss4bSignalOutputs,
                                              Pss4bMonitorableVariables,
                                              Pss4bInitialValues>;

      /// Units, symbols and descriptions of the PSS4B data
      inline constexpr Pss4bManifest PSS4B_MANIFEST{
          .class_name     = "Pss4b",
          .description    = "IEEE PSS4B multi-band stabilizer model",
          .parameters     = {{
              {Pss4bParameters::mva, "MVA", "S^\\mathrm{mach}", "Machine power base"},
              {Pss4bParameters::CLI, "s^2", "C_\\mathrm{LI}", "Speed transducer numerator coefficient"},
              {Pss4bParameters::DLI, "s", "D_\\mathrm{LI}", "Speed transducer numerator coefficient"},
              {Pss4bParameters::ALI, "s^2", "A_\\mathrm{LI}", "Speed transducer denominator coefficient"},
              {Pss4bParameters::BLI, "s", "B_\\mathrm{LI}", "Speed transducer denominator coefficient"},
              {Pss4bParameters::BWLI1, "rad/s", "B_\\mathrm{LI1}", "First low-band notch filter bandwidth"},
              {Pss4bParameters::WLI1, "rad/s", "\\omega_\\mathrm{LI1}", "First low-band notch filter frequency"},
              {Pss4bParameters::BWLI2, "rad/s", "B_\\mathrm{LI2}", "Second low-band notch filter bandwidth"},
              {Pss4bParameters::WLI2, "rad/s", "\\omega_\\mathrm{LI2}", "Second low-band notch filter frequency"},
              {Pss4bParameters::TH, "s", "T_H", "Power transducer lag time constant"},
              {Pss4bParameters::AH, "s^2", "A_H", "Power transducer denominator coefficient"},
              {Pss4bParameters::BH, "s", "B_H", "Power transducer denominator coefficient"},
              {Pss4bParameters::M, "s", "M", "Power path lag time constant, twice the inertia constant"},
              {Pss4bParameters::BWH1, "rad/s", "B_\\mathrm{H1}", "First high-band notch filter bandwidth"},
              {Pss4bParameters::WH1, "rad/s", "\\omega_\\mathrm{H1}", "First high-band notch filter frequency"},
              {Pss4bParameters::BWH2, "rad/s", "B_\\mathrm{H2}", "Second high-band notch filter bandwidth"},
              {Pss4bParameters::WH2, "rad/s", "\\omega_\\mathrm{H2}", "Second high-band notch filter frequency"},
              {Pss4bParameters::KL1, "p.u.", "K_{L1}", "Low band first branch gain"},
              {Pss4bParameters::KL11, "p.u.", "K_{L11}", "Low band first branch lead-lag coefficient"},
              {Pss4bParameters::TL1, "s", "T_{L1}", "Low band numerator time constant 1"},
              {Pss4bParameters::TL2, "s", "T_{L2}", "Low band denominator time constant 2"},
              {Pss4bParameters::TL3, "s", "T_{L3}", "Low band numerator time constant 3"},
              {Pss4bParameters::TL4, "s", "T_{L4}", "Low band denominator time constant 4"},
              {Pss4bParameters::TL5, "s", "T_{L5}", "Low band numerator time constant 5"},
              {Pss4bParameters::TL6, "s", "T_{L6}", "Low band denominator time constant 6"},
              {Pss4bParameters::KL2, "p.u.", "K_{L2}", "Low band second branch gain"},
              {Pss4bParameters::KL17, "p.u.", "K_{L17}", "Low band second branch lead-lag coefficient"},
              {Pss4bParameters::TL7, "s", "T_{L7}", "Low band numerator time constant 7"},
              {Pss4bParameters::TL8, "s", "T_{L8}", "Low band denominator time constant 8"},
              {Pss4bParameters::TL9, "s", "T_{L9}", "Low band numerator time constant 9"},
              {Pss4bParameters::TL10, "s", "T_{L10}", "Low band denominator time constant 10"},
              {Pss4bParameters::TL11, "s", "T_{L11}", "Low band numerator time constant 11"},
              {Pss4bParameters::TL12, "s", "T_{L12}", "Low band denominator time constant 12"},
              {Pss4bParameters::KL, "p.u.", "K_L", "Low band gain"},
              {Pss4bParameters::VLmax, "p.u.", "V_L^{\\max}", "Low band upper limit"},
              {Pss4bParameters::VLmin, "p.u.", "V_L^{\\min}", "Low band lower limit"},
              {Pss4bParameters::KI1, "p.u.", "K_{I1}", "Intermediate band first branch gain"},
              {Pss4bParameters::KI11, "p.u.", "K_{I11}", "Intermediate band first branch lead-lag coefficient"},
              {Pss4bParameters::TI1, "s", "T_{I1}", "Intermediate band numerator time constant 1"},
              {Pss4bParameters::TI2, "s", "T_{I2}", "Intermediate band denominator time constant 2"},
              {Pss4bParameters::TI3, "s", "T_{I3}", "Intermediate band numerator time constant 3"},
              {Pss4bParameters::TI4, "s", "T_{I4}", "Intermediate band denominator time constant 4"},
              {Pss4bParameters::TI5, "s", "T_{I5}", "Intermediate band numerator time constant 5"},
              {Pss4bParameters::TI6, "s", "T_{I6}", "Intermediate band denominator time constant 6"},
              {Pss4bParameters::KI2, "p.u.", "K_{I2}", "Intermediate band second branch gain"},
              {Pss4bParameters::KI17, "p.u.", "K_{I17}", "Intermediate band second branch lead-lag coefficient"},
              {Pss4bParameters::TI7, "s", "T_{I7}", "Intermediate band numerator time constant 7"},
              {Pss4bParameters::TI8, "s", "T_{I8}", "Intermediate band denominator time constant 8"},
              {Pss4bParameters::TI9, "s", "T_{I9}", "Intermediate band numerator time constant 9"},
              {Pss4bParameters::TI10, "s", "T_{I10}", "Intermediate band denominator time constant 10"},
              {Pss4bParameters::TI11, "s", "T_{I11}", "Intermediate band numerator time constant 11"},
              {Pss4bParameters::TI12, "s", "T_{I12}", "Intermediate band denominator time constant 12"},
              {Pss4bParameters::KI, "p.u.", "K_I", "Intermediate band gain"},
              {Pss4bParameters::VImax, "p.u.", "V_I^{\\max}", "Intermediate band upper limit"},
              {Pss4bParameters::VImin, "p.u.", "V_I^{\\min}", "Intermediate band lower limit"},
              {Pss4bParameters::KH1, "p.u.", "K_{H1}", "High band first branch gain"},
              {Pss4bParameters::KH11, "p.u.", "K_{H11}", "High band first branch lead-lag coefficient"},
              {Pss4bParameters::TH1, "s", "T_{H1}", "High band numerator time constant 1"},
              {Pss4bParameters::TH2, "s", "T_{H2}", "High band denominator time constant 2"},
              {Pss4bParameters::TH3, "s", "T_{H3}", "High band numerator time constant 3"},
              {Pss4bParameters::TH4, "s", "T_{H4}", "High band denominator time constant 4"},
              {Pss4bParameters::TH5, "s", "T_{H5}", "High band numerator time constant 5"},
              {Pss4bParameters::TH6, "s", "T_{H6}", "High band denominator time constant 6"},
              {Pss4bParameters::KH2, "p.u.", "K_{H2}", "High band second branch gain"},
              {Pss4bParameters::KH17, "p.u.", "K_{H17}", "High band second branch lead-lag coefficient"},
              {Pss4bParameters::TH7, "s", "T_{H7}", "High band numerator time constant 7"},
              {Pss4bParameters::TH8, "s", "T_{H8}", "High band denominator time constant 8"},
              {Pss4bParameters::TH9, "s", "T_{H9}", "High band numerator time constant 9"},
              {Pss4bParameters::TH10, "s", "T_{H10}", "High band denominator time constant 10"},
              {Pss4bParameters::TH11, "s", "T_{H11}", "High band numerator time constant 11"},
              {Pss4bParameters::TH12, "s", "T_{H12}", "High band denominator time constant 12"},
              {Pss4bParameters::KH, "p.u.", "K_H", "High band gain"},
              {Pss4bParameters::VHmax, "p.u.", "V_H^{\\max}", "High band upper limit"},
              {Pss4bParameters::VHmin, "p.u.", "V_H^{\\min}", "High band lower limit"},
              {Pss4bParameters::VSTmax, "p.u.", "V_\\mathrm{ST}^{\\max}", "Maximum stabilizer output"},
              {Pss4bParameters::VSTmin, "p.u.", "V_\\mathrm{ST}^{\\min}", "Minimum stabilizer output"},
          }},
          .buses          = {},
          .inputs         = {{
              {Pss4bSignalInputs::speed, "Machine speed deviation"},
              {Pss4bSignalInputs::pelec, "Machine electrical power, system base"},
          }},
          .outputs        = {{
              {Pss4bSignalOutputs::output, "Limited stabilizer signal"},
          }},
          .monitors       = {{
              {Pss4bMonitorableVariables::vss, "p.u.", "Limited stabilizer signal"},
              {Pss4bMonitorableVariables::wli, "p.u.", "Low and intermediate band input"},
              {Pss4bMonitorableVariables::wh, "p.u.", "High band input"},
          }},
          .initial_values = {{
              {Pss4bInitialValues::output, "p.u.", "Limited stabilizer signal"},
              {Pss4bInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Pss4bInitialValues::pelec, "p.u.", "Machine electrical power"},
          }},
      };

      static_assert(PSS4B_MANIFEST.complete());
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
