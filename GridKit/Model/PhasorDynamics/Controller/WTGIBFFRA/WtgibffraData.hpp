/**
 * @file WtgibffraData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WTGIBFFRA controller model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the WTGIBFFRA controller model.
      enum class WtgibffraParameters : size_t
      {
        mvab,   ///< \f$S^\mathrm{base}\f$ Component power base
        db,     ///< \f$D\f$ Underfrequency deadband
        p1,     ///< \f$P_1\f$ Power threshold of set 1
        p2,     ///< \f$P_2\f$ Power threshold of set 2
        p3,     ///< \f$P_3\f$ Power threshold of set 3
        p4,     ///< \f$P_4\f$ Power threshold of set 4
        p5,     ///< \f$P_5\f$ Power threshold of set 5
        p6,     ///< \f$P_6\f$ Power threshold of set 6
        dP1,    ///< \f$\Delta P_1\f$ Power increase of set 1
        dPmin1, ///< \f$\Delta P_1^{\min}\f$ Power decrease of set 1
        Trise1, ///< \f$T_{\mathrm{rise},1}\f$ Rise time of set 1
        Tpeak1, ///< \f$T_{\mathrm{peak},1}\f$ Duration of the power increase of set 1
        Tfall1, ///< \f$T_{\mathrm{fall},1}\f$ Fall time of set 1
        Trec1,  ///< \f$T_{\mathrm{rec},1}\f$ Recovery time of set 1
        dP2,    ///< \f$\Delta P_2\f$ Power increase of set 2
        dPmin2, ///< \f$\Delta P_2^{\min}\f$ Power decrease of set 2
        Trise2, ///< \f$T_{\mathrm{rise},2}\f$ Rise time of set 2
        Tpeak2, ///< \f$T_{\mathrm{peak},2}\f$ Duration of the power increase of set 2
        Tfall2, ///< \f$T_{\mathrm{fall},2}\f$ Fall time of set 2
        Trec2,  ///< \f$T_{\mathrm{rec},2}\f$ Recovery time of set 2
        dP3,    ///< \f$\Delta P_3\f$ Power increase of set 3
        dPmin3, ///< \f$\Delta P_3^{\min}\f$ Power decrease of set 3
        Trise3, ///< \f$T_{\mathrm{rise},3}\f$ Rise time of set 3
        Tpeak3, ///< \f$T_{\mathrm{peak},3}\f$ Duration of the power increase of set 3
        Tfall3, ///< \f$T_{\mathrm{fall},3}\f$ Fall time of set 3
        Trec3,  ///< \f$T_{\mathrm{rec},3}\f$ Recovery time of set 3
        dP4,    ///< \f$\Delta P_4\f$ Power increase of set 4
        dPmin4, ///< \f$\Delta P_4^{\min}\f$ Power decrease of set 4
        Trise4, ///< \f$T_{\mathrm{rise},4}\f$ Rise time of set 4
        Tpeak4, ///< \f$T_{\mathrm{peak},4}\f$ Duration of the power increase of set 4
        Tfall4, ///< \f$T_{\mathrm{fall},4}\f$ Fall time of set 4
        Trec4,  ///< \f$T_{\mathrm{rec},4}\f$ Recovery time of set 4
        dP5,    ///< \f$\Delta P_5\f$ Power increase of set 5
        dPmin5, ///< \f$\Delta P_5^{\min}\f$ Power decrease of set 5
        Trise5, ///< \f$T_{\mathrm{rise},5}\f$ Rise time of set 5
        Tpeak5, ///< \f$T_{\mathrm{peak},5}\f$ Duration of the power increase of set 5
        Tfall5, ///< \f$T_{\mathrm{fall},5}\f$ Fall time of set 5
        Trec5,  ///< \f$T_{\mathrm{rec},5}\f$ Recovery time of set 5
        dP6,    ///< \f$\Delta P_6\f$ Power increase of set 6
        dPmin6, ///< \f$\Delta P_6^{\min}\f$ Power decrease of set 6
        Trise6, ///< \f$T_{\mathrm{rise},6}\f$ Rise time of set 6
        Tpeak6, ///< \f$T_{\mathrm{peak},6}\f$ Duration of the power increase of set 6
        Tfall6, ///< \f$T_{\mathrm{fall},6}\f$ Fall time of set 6
        Trec6,  ///< \f$T_{\mathrm{rec},6}\f$ Recovery time of set 6
        Tflt,   ///< \f$T_\mathrm{flt}\f$ Frequency filter time constant
        Tlapse, ///< \f$T_\mathrm{lapse}\f$ Time from the end of the profile to the next response
      };

      /// Buses for the WTGIBFFRA controller model.
      enum class WtgibffraBuses : size_t
      {
      };

      /// Signal inputs for the WTGIBFFRA controller model.
      enum class WtgibffraSignalInputs : size_t
      {
        freq,  ///< Optional bus frequency, absolute per unit signal ID
        pelec, ///< Required generator electrical power signal ID
      };

      /// Signal outputs for the WTGIBFFRA controller model.
      enum class WtgibffraSignalOutputs : size_t
      {
        paux, ///< Required auxiliary power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class WtgibffraMonitorableVariables : size_t
      {
        paux,  ///< Auxiliary power output (system base)
        event, ///< Event flag
        ffilt, ///< Filtered frequency
      };

      /// Initial values for the WTGIBFFRA controller model.
      enum class WtgibffraInitialValues : size_t
      {
        paux,  ///< Auxiliary power output
        freq,  ///< Bus frequency, absolute per unit
        pelec, ///< Generator electrical power
      };

      /**
       * @brief Model data for WTGIBFFRA: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wtgibffra
       */
      template <typename real_type, typename index_type>
      using WtgibffraData =
          ComponentData<real_type,
                        index_type,
                        WtgibffraParameters,
                        WtgibffraBuses,
                        WtgibffraSignalInputs,
                        WtgibffraSignalOutputs,
                        WtgibffraMonitorableVariables,
                        WtgibffraInitialValues>;

      /// Type of the manifest of the WTGIBFFRA data
      using WtgibffraManifest = ComponentManifest<WtgibffraParameters,
                                                  WtgibffraBuses,
                                                  WtgibffraSignalInputs,
                                                  WtgibffraSignalOutputs,
                                                  WtgibffraMonitorableVariables,
                                                  WtgibffraInitialValues>;

      /// Units, symbols and descriptions of the WTGIBFFRA data
      inline constexpr WtgibffraManifest WTGIBFFRA_MANIFEST{
          .class_name     = "Wtgibffra",
          .description    = "WTGIBFFRA is the WECC inertial-based fast-frequency response WTGIBFFR_A of wind turbines",
          .parameters     = {{
              {WtgibffraParameters::mvab, "MVA", "S^\\mathrm{base}", "Component power base"},
              {WtgibffraParameters::db, "p.u.", "D", "Underfrequency deadband"},
              {WtgibffraParameters::p1, "p.u.", "P_1", "Power threshold of set 1"},
              {WtgibffraParameters::p2, "p.u.", "P_2", "Power threshold of set 2"},
              {WtgibffraParameters::p3, "p.u.", "P_3", "Power threshold of set 3"},
              {WtgibffraParameters::p4, "p.u.", "P_4", "Power threshold of set 4"},
              {WtgibffraParameters::p5, "p.u.", "P_5", "Power threshold of set 5"},
              {WtgibffraParameters::p6, "p.u.", "P_6", "Power threshold of set 6"},
              {WtgibffraParameters::dP1, "p.u.", "\\Delta P_1", "Power increase of set 1"},
              {WtgibffraParameters::dPmin1, "p.u.", "\\Delta P_1^{\\min}", "Power decrease of set 1"},
              {WtgibffraParameters::Trise1, "s", "T_{\\mathrm{rise},1}", "Rise time of set 1"},
              {WtgibffraParameters::Tpeak1, "s", "T_{\\mathrm{peak},1}", "Duration of the power increase of set 1"},
              {WtgibffraParameters::Tfall1, "s", "T_{\\mathrm{fall},1}", "Fall time of set 1"},
              {WtgibffraParameters::Trec1, "s", "T_{\\mathrm{rec},1}", "Recovery time of set 1"},
              {WtgibffraParameters::dP2, "p.u.", "\\Delta P_2", "Power increase of set 2"},
              {WtgibffraParameters::dPmin2, "p.u.", "\\Delta P_2^{\\min}", "Power decrease of set 2"},
              {WtgibffraParameters::Trise2, "s", "T_{\\mathrm{rise},2}", "Rise time of set 2"},
              {WtgibffraParameters::Tpeak2, "s", "T_{\\mathrm{peak},2}", "Duration of the power increase of set 2"},
              {WtgibffraParameters::Tfall2, "s", "T_{\\mathrm{fall},2}", "Fall time of set 2"},
              {WtgibffraParameters::Trec2, "s", "T_{\\mathrm{rec},2}", "Recovery time of set 2"},
              {WtgibffraParameters::dP3, "p.u.", "\\Delta P_3", "Power increase of set 3"},
              {WtgibffraParameters::dPmin3, "p.u.", "\\Delta P_3^{\\min}", "Power decrease of set 3"},
              {WtgibffraParameters::Trise3, "s", "T_{\\mathrm{rise},3}", "Rise time of set 3"},
              {WtgibffraParameters::Tpeak3, "s", "T_{\\mathrm{peak},3}", "Duration of the power increase of set 3"},
              {WtgibffraParameters::Tfall3, "s", "T_{\\mathrm{fall},3}", "Fall time of set 3"},
              {WtgibffraParameters::Trec3, "s", "T_{\\mathrm{rec},3}", "Recovery time of set 3"},
              {WtgibffraParameters::dP4, "p.u.", "\\Delta P_4", "Power increase of set 4"},
              {WtgibffraParameters::dPmin4, "p.u.", "\\Delta P_4^{\\min}", "Power decrease of set 4"},
              {WtgibffraParameters::Trise4, "s", "T_{\\mathrm{rise},4}", "Rise time of set 4"},
              {WtgibffraParameters::Tpeak4, "s", "T_{\\mathrm{peak},4}", "Duration of the power increase of set 4"},
              {WtgibffraParameters::Tfall4, "s", "T_{\\mathrm{fall},4}", "Fall time of set 4"},
              {WtgibffraParameters::Trec4, "s", "T_{\\mathrm{rec},4}", "Recovery time of set 4"},
              {WtgibffraParameters::dP5, "p.u.", "\\Delta P_5", "Power increase of set 5"},
              {WtgibffraParameters::dPmin5, "p.u.", "\\Delta P_5^{\\min}", "Power decrease of set 5"},
              {WtgibffraParameters::Trise5, "s", "T_{\\mathrm{rise},5}", "Rise time of set 5"},
              {WtgibffraParameters::Tpeak5, "s", "T_{\\mathrm{peak},5}", "Duration of the power increase of set 5"},
              {WtgibffraParameters::Tfall5, "s", "T_{\\mathrm{fall},5}", "Fall time of set 5"},
              {WtgibffraParameters::Trec5, "s", "T_{\\mathrm{rec},5}", "Recovery time of set 5"},
              {WtgibffraParameters::dP6, "p.u.", "\\Delta P_6", "Power increase of set 6"},
              {WtgibffraParameters::dPmin6, "p.u.", "\\Delta P_6^{\\min}", "Power decrease of set 6"},
              {WtgibffraParameters::Trise6, "s", "T_{\\mathrm{rise},6}", "Rise time of set 6"},
              {WtgibffraParameters::Tpeak6, "s", "T_{\\mathrm{peak},6}", "Duration of the power increase of set 6"},
              {WtgibffraParameters::Tfall6, "s", "T_{\\mathrm{fall},6}", "Fall time of set 6"},
              {WtgibffraParameters::Trec6, "s", "T_{\\mathrm{rec},6}", "Recovery time of set 6"},
              {WtgibffraParameters::Tflt, "s", "T_\\mathrm{flt}", "Frequency filter time constant"},
              {WtgibffraParameters::Tlapse, "s", "T_\\mathrm{lapse}", "Time from the end of the profile to the next response"},
          }},
          .buses          = {},
          .inputs         = {{
              {WtgibffraSignalInputs::freq, "Bus frequency, absolute per unit"},
              {WtgibffraSignalInputs::pelec, "Generator electrical power, system base"},
          }},
          .outputs        = {{
              {WtgibffraSignalOutputs::paux, "Auxiliary power output"},
          }},
          .monitors       = {{
              {WtgibffraMonitorableVariables::paux, "p.u.", "Auxiliary power output, system base"},
              {WtgibffraMonitorableVariables::event, "-", "Event flag"},
              {WtgibffraMonitorableVariables::ffilt, "p.u.", "Filtered frequency"},
          }},
          .initial_values = {{
              {WtgibffraInitialValues::paux, "p.u.", "Auxiliary power output"},
              {WtgibffraInitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
              {WtgibffraInitialValues::pelec, "p.u.", "Generator electrical power"},
          }},
      };

      static_assert(WTGIBFFRA_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
