/**
 * @file DistrelayData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the DISTRELAY relay model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      /// Parameter keys for the DISTRELAY relay model.
      enum class DistrelayParameters : size_t
      {
        kv,               ///< \f$V_\mathrm{base}\f$ Nominal bus voltage
        Notrip,           ///< \f$n_\mathrm{mon}\f$ No-trip flag
        TransferType,     ///< \f$n_\mathrm{TT}\f$ Transfer trip scheme
        UseLoadEncroach,  ///< \f$n_\mathrm{le}\f$ Load encroachment flag
        RecloseWithFault, ///< \f$n_\mathrm{rf}\f$ Flag to reclose with an uncleared fault
        DirectTrip,       ///< \f$N_{\mathrm{B}1}\f$ Breaker time of the direct trip
        DirectReclose,    ///< \f$N_{\mathrm{C}1}\f$ Reclosing time of the direct trip
        TransferTrip,     ///< \f$N_{\mathrm{B}2}\f$ Breaker time of the transfer trip
        TransferReclose,  ///< \f$N_{\mathrm{C}2}\f$ Reclosing time of the transfer trip
        Shape1,           ///< \f$n_{\mathrm{S}1}\f$ Shape of zone 1
        ZoneDir1,         ///< \f$n_{\mathrm{D}1}\f$ Direction of zone 1
        Angle1,           ///< \f$\theta_1\f$ Angle of zone 1
        Wt1,              ///< \f$Z_{\mathrm{w}1}\f$ Total width of zone 1
        Rr1,              ///< \f$Z_{\mathrm{r}1}\f$ Reverse reach of zone 1
        InternalAng1,     ///< \f$\beta_1\f$ Internal angle of zone 1
        Rb1,              ///< \f$Z_{\mathrm{b}1}\f$ Resistive reach of zone 1
        T1,               ///< \f$T_1\f$ Pickup time of zone 1
        IThres1,          ///< \f$I_{\mathrm{th}1}\f$ Fault detector current of zone 1
        Shape2,           ///< \f$n_{\mathrm{S}2}\f$ Shape of zone 2
        ZoneDir2,         ///< \f$n_{\mathrm{D}2}\f$ Direction of zone 2
        Angle2,           ///< \f$\theta_2\f$ Angle of zone 2
        Wt2,              ///< \f$Z_{\mathrm{w}2}\f$ Total width of zone 2
        Rr2,              ///< \f$Z_{\mathrm{r}2}\f$ Reverse reach of zone 2
        InternalAng2,     ///< \f$\beta_2\f$ Internal angle of zone 2
        Rb2,              ///< \f$Z_{\mathrm{b}2}\f$ Resistive reach of zone 2
        T2,               ///< \f$T_2\f$ Pickup time of zone 2
        IThres2,          ///< \f$I_{\mathrm{th}2}\f$ Fault detector current of zone 2
        Shape3,           ///< \f$n_{\mathrm{S}3}\f$ Shape of zone 3
        ZoneDir3,         ///< \f$n_{\mathrm{D}3}\f$ Direction of zone 3
        Angle3,           ///< \f$\theta_3\f$ Angle of zone 3
        Wt3,              ///< \f$Z_{\mathrm{w}3}\f$ Total width of zone 3
        Rr3,              ///< \f$Z_{\mathrm{r}3}\f$ Reverse reach of zone 3
        InternalAng3,     ///< \f$\beta_3\f$ Internal angle of zone 3
        Rb3,              ///< \f$Z_{\mathrm{b}3}\f$ Resistive reach of zone 3
        T3,               ///< \f$T_3\f$ Pickup time of zone 3
        IThres3,          ///< \f$I_{\mathrm{th}3}\f$ Fault detector current of zone 3
        Shape4,           ///< \f$n_{\mathrm{S}4}\f$ Shape of zone 4
        ZoneDir4,         ///< \f$n_{\mathrm{D}4}\f$ Direction of zone 4
        Angle4,           ///< \f$\theta_4\f$ Angle of zone 4
        Wt4,              ///< \f$Z_{\mathrm{w}4}\f$ Total width of zone 4
        Rr4,              ///< \f$Z_{\mathrm{r}4}\f$ Reverse reach of zone 4
        InternalAng4,     ///< \f$\beta_4\f$ Internal angle of zone 4
        Rb4,              ///< \f$Z_{\mathrm{b}4}\f$ Resistive reach of zone 4
        T4,               ///< \f$T_4\f$ Pickup time of zone 4
        IThres4,          ///< \f$I_{\mathrm{th}4}\f$ Fault detector current of zone 4
        BlindType0,       ///< \f$n_{\mathrm{B}0}\f$ Type of blinder 0
        BlindInt0,        ///< \f$Z_{\mathrm{B}0}\f$ Intercept of blinder 0
        BlindRot0,        ///< \f$\theta_{\mathrm{B}0}\f$ Rotation of blinder 0
        BlindType1,       ///< \f$n_{\mathrm{B}1}\f$ Type of blinder 1
        BlindInt1,        ///< \f$Z_{\mathrm{B}1}\f$ Intercept of blinder 1
        BlindRot1,        ///< \f$\theta_{\mathrm{B}1}\f$ Rotation of blinder 1
        BlindType2,       ///< \f$n_{\mathrm{B}2}\f$ Type of blinder 2
        BlindInt2,        ///< \f$Z_{\mathrm{B}2}\f$ Intercept of blinder 2
        BlindRot2,        ///< \f$\theta_{\mathrm{B}2}\f$ Rotation of blinder 2
        BlindType3,       ///< \f$n_{\mathrm{B}3}\f$ Type of blinder 3
        BlindInt3,        ///< \f$Z_{\mathrm{B}3}\f$ Intercept of blinder 3
        BlindRot3,        ///< \f$\theta_{\mathrm{B}3}\f$ Rotation of blinder 3
        Rf,               ///< \f$Z_\mathrm{F}\f$ Forward load impedance
        Rr,               ///< \f$Z_\mathrm{R}\f$ Reverse load impedance
        PLAF,             ///< \f$\theta_\mathrm{PF}\f$ Positive forward load angle
        NLAF,             ///< \f$\theta_\mathrm{NF}\f$ Negative forward load angle
        PLAR,             ///< \f$\theta_\mathrm{PR}\f$ Positive reverse load angle
        NLAR,             ///< \f$\theta_\mathrm{NR}\f$ Negative reverse load angle
      };

      /// Buses for the DISTRELAY relay model.
      enum class DistrelayBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the DISTRELAY relay model.
      enum class DistrelaySignalInputs : size_t
      {
        ir,  ///< Required measured current, real component signal ID
        ii,  ///< Required measured current, imaginary component signal ID
        zb1, ///< Optional zone 1 of the far relay signal ID
        zb2, ///< Optional zone 2 of the far relay signal ID
        zb3, ///< Optional zone 3 of the far relay signal ID
      };

      /// Signal outputs for the DISTRELAY relay model.
      enum class DistrelaySignalOutputs : size_t
      {
        trip,     ///< Required trip command of the direct trip signal ID
        transfer, ///< Optional trip command of the transfer trip signal ID
        za1,      ///< Optional zone 1 after its pickup time signal ID
        za2,      ///< Optional zone 2 after its pickup time signal ID
        za3,      ///< Optional zone 3 after its pickup time signal ID
      };

      /// Variables available through the monitor interface.
      enum class DistrelayMonitorableVariables : size_t
      {
        trip,     ///< Trip command of the direct trip
        transfer, ///< Trip command of the transfer trip
        alarm,    ///< Trip command before the no-trip flag
        x1,       ///< Normalized timer 1
        x2,       ///< Normalized timer 2
        x3,       ///< Normalized timer 3
        x4,       ///< Normalized timer 4
      };

      /// Initial values for the DISTRELAY relay model.
      enum class DistrelayInitialValues : size_t
      {
        trip,     ///< Trip command of the direct trip
        transfer, ///< Trip command of the transfer trip
        za1,      ///< Zone 1 after its pickup time
        za2,      ///< Zone 2 after its pickup time
        za3,      ///< Zone 3 after its pickup time
        ir,       ///< Measured current, real component
        ii,       ///< Measured current, imaginary component
        zb1,      ///< Zone 1 of the far relay
        zb2,      ///< Zone 2 of the far relay
        zb3,      ///< Zone 3 of the far relay
      };

      /**
       * @brief Model data for DISTRELAY: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Distrelay
       */
      template <typename real_type, typename index_type>
      using DistrelayData =
          ComponentData<real_type,
                        index_type,
                        DistrelayParameters,
                        DistrelayBuses,
                        DistrelaySignalInputs,
                        DistrelaySignalOutputs,
                        DistrelayMonitorableVariables,
                        DistrelayInitialValues>;

      /// Type of the manifest of the DISTRELAY data
      using DistrelayManifest = ComponentManifest<DistrelayParameters,
                                                  DistrelayBuses,
                                                  DistrelaySignalInputs,
                                                  DistrelaySignalOutputs,
                                                  DistrelayMonitorableVariables,
                                                  DistrelayInitialValues>;

      /// Units, symbols and descriptions of the DISTRELAY data
      inline constexpr DistrelayManifest DISTRELAY_MANIFEST{
          .class_name     = "Distrelay",
          .description    = "DISTRELAY is a distance relay with four zones, four blinders, load encroachment, transfer trip schemes, and one reclosure",
          .parameters     = {{
              {DistrelayParameters::kv, "kV", "V_\\mathrm{base}", "Nominal bus voltage"},
              {DistrelayParameters::Notrip, "integer", "n_\\mathrm{mon}", "No-trip flag"},
              {DistrelayParameters::TransferType, "integer", "n_\\mathrm{TT}", "Transfer trip scheme"},
              {DistrelayParameters::UseLoadEncroach, "integer", "n_\\mathrm{le}", "Load encroachment flag"},
              {DistrelayParameters::RecloseWithFault, "integer", "n_\\mathrm{rf}", "Flag to reclose with an uncleared fault"},
              {DistrelayParameters::DirectTrip, "cycles", "N_{\\mathrm{B}1}", "Breaker time of the direct trip"},
              {DistrelayParameters::DirectReclose, "cycles", "N_{\\mathrm{C}1}", "Reclosing time of the direct trip"},
              {DistrelayParameters::TransferTrip, "cycles", "N_{\\mathrm{B}2}", "Breaker time of the transfer trip"},
              {DistrelayParameters::TransferReclose, "cycles", "N_{\\mathrm{C}2}", "Reclosing time of the transfer trip"},
              {DistrelayParameters::Shape1, "integer", "n_{\\mathrm{S}1}", "Shape of zone 1"},
              {DistrelayParameters::ZoneDir1, "integer", "n_{\\mathrm{D}1}", "Direction of zone 1"},
              {DistrelayParameters::Angle1, "deg", "\\theta_1", "Angle of zone 1"},
              {DistrelayParameters::Wt1, "Ohm", "Z_{\\mathrm{w}1}", "Total width of zone 1"},
              {DistrelayParameters::Rr1, "Ohm", "Z_{\\mathrm{r}1}", "Reverse reach of zone 1"},
              {DistrelayParameters::InternalAng1, "deg", "\\beta_1", "Internal angle of zone 1"},
              {DistrelayParameters::Rb1, "Ohm", "Z_{\\mathrm{b}1}", "Resistive reach of zone 1"},
              {DistrelayParameters::T1, "s", "T_1", "Pickup time of zone 1"},
              {DistrelayParameters::IThres1, "A", "I_{\\mathrm{th}1}", "Fault detector current of zone 1"},
              {DistrelayParameters::Shape2, "integer", "n_{\\mathrm{S}2}", "Shape of zone 2"},
              {DistrelayParameters::ZoneDir2, "integer", "n_{\\mathrm{D}2}", "Direction of zone 2"},
              {DistrelayParameters::Angle2, "deg", "\\theta_2", "Angle of zone 2"},
              {DistrelayParameters::Wt2, "Ohm", "Z_{\\mathrm{w}2}", "Total width of zone 2"},
              {DistrelayParameters::Rr2, "Ohm", "Z_{\\mathrm{r}2}", "Reverse reach of zone 2"},
              {DistrelayParameters::InternalAng2, "deg", "\\beta_2", "Internal angle of zone 2"},
              {DistrelayParameters::Rb2, "Ohm", "Z_{\\mathrm{b}2}", "Resistive reach of zone 2"},
              {DistrelayParameters::T2, "s", "T_2", "Pickup time of zone 2"},
              {DistrelayParameters::IThres2, "A", "I_{\\mathrm{th}2}", "Fault detector current of zone 2"},
              {DistrelayParameters::Shape3, "integer", "n_{\\mathrm{S}3}", "Shape of zone 3"},
              {DistrelayParameters::ZoneDir3, "integer", "n_{\\mathrm{D}3}", "Direction of zone 3"},
              {DistrelayParameters::Angle3, "deg", "\\theta_3", "Angle of zone 3"},
              {DistrelayParameters::Wt3, "Ohm", "Z_{\\mathrm{w}3}", "Total width of zone 3"},
              {DistrelayParameters::Rr3, "Ohm", "Z_{\\mathrm{r}3}", "Reverse reach of zone 3"},
              {DistrelayParameters::InternalAng3, "deg", "\\beta_3", "Internal angle of zone 3"},
              {DistrelayParameters::Rb3, "Ohm", "Z_{\\mathrm{b}3}", "Resistive reach of zone 3"},
              {DistrelayParameters::T3, "s", "T_3", "Pickup time of zone 3"},
              {DistrelayParameters::IThres3, "A", "I_{\\mathrm{th}3}", "Fault detector current of zone 3"},
              {DistrelayParameters::Shape4, "integer", "n_{\\mathrm{S}4}", "Shape of zone 4"},
              {DistrelayParameters::ZoneDir4, "integer", "n_{\\mathrm{D}4}", "Direction of zone 4"},
              {DistrelayParameters::Angle4, "deg", "\\theta_4", "Angle of zone 4"},
              {DistrelayParameters::Wt4, "Ohm", "Z_{\\mathrm{w}4}", "Total width of zone 4"},
              {DistrelayParameters::Rr4, "Ohm", "Z_{\\mathrm{r}4}", "Reverse reach of zone 4"},
              {DistrelayParameters::InternalAng4, "deg", "\\beta_4", "Internal angle of zone 4"},
              {DistrelayParameters::Rb4, "Ohm", "Z_{\\mathrm{b}4}", "Resistive reach of zone 4"},
              {DistrelayParameters::T4, "s", "T_4", "Pickup time of zone 4"},
              {DistrelayParameters::IThres4, "A", "I_{\\mathrm{th}4}", "Fault detector current of zone 4"},
              {DistrelayParameters::BlindType0, "integer", "n_{\\mathrm{B}0}", "Type of blinder 0"},
              {DistrelayParameters::BlindInt0, "Ohm", "Z_{\\mathrm{B}0}", "Intercept of blinder 0"},
              {DistrelayParameters::BlindRot0, "deg", "\\theta_{\\mathrm{B}0}", "Rotation of blinder 0"},
              {DistrelayParameters::BlindType1, "integer", "n_{\\mathrm{B}1}", "Type of blinder 1"},
              {DistrelayParameters::BlindInt1, "Ohm", "Z_{\\mathrm{B}1}", "Intercept of blinder 1"},
              {DistrelayParameters::BlindRot1, "deg", "\\theta_{\\mathrm{B}1}", "Rotation of blinder 1"},
              {DistrelayParameters::BlindType2, "integer", "n_{\\mathrm{B}2}", "Type of blinder 2"},
              {DistrelayParameters::BlindInt2, "Ohm", "Z_{\\mathrm{B}2}", "Intercept of blinder 2"},
              {DistrelayParameters::BlindRot2, "deg", "\\theta_{\\mathrm{B}2}", "Rotation of blinder 2"},
              {DistrelayParameters::BlindType3, "integer", "n_{\\mathrm{B}3}", "Type of blinder 3"},
              {DistrelayParameters::BlindInt3, "Ohm", "Z_{\\mathrm{B}3}", "Intercept of blinder 3"},
              {DistrelayParameters::BlindRot3, "deg", "\\theta_{\\mathrm{B}3}", "Rotation of blinder 3"},
              {DistrelayParameters::Rf, "Ohm", "Z_\\mathrm{F}", "Forward load impedance"},
              {DistrelayParameters::Rr, "Ohm", "Z_\\mathrm{R}", "Reverse load impedance"},
              {DistrelayParameters::PLAF, "deg", "\\theta_\\mathrm{PF}", "Positive forward load angle"},
              {DistrelayParameters::NLAF, "deg", "\\theta_\\mathrm{NF}", "Negative forward load angle"},
              {DistrelayParameters::PLAR, "deg", "\\theta_\\mathrm{PR}", "Positive reverse load angle"},
              {DistrelayParameters::NLAR, "deg", "\\theta_\\mathrm{NR}", "Negative reverse load angle"},
          }},
          .buses          = {{
              {DistrelayBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {DistrelaySignalInputs::ir, "Measured current, real component"},
              {DistrelaySignalInputs::ii, "Measured current, imaginary component"},
              {DistrelaySignalInputs::zb1, "Zone 1 of the far relay"},
              {DistrelaySignalInputs::zb2, "Zone 2 of the far relay"},
              {DistrelaySignalInputs::zb3, "Zone 3 of the far relay"},
          }},
          .outputs        = {{
              {DistrelaySignalOutputs::trip, "Trip command of the direct trip"},
              {DistrelaySignalOutputs::transfer, "Trip command of the transfer trip"},
              {DistrelaySignalOutputs::za1, "Zone 1 after its pickup time"},
              {DistrelaySignalOutputs::za2, "Zone 2 after its pickup time"},
              {DistrelaySignalOutputs::za3, "Zone 3 after its pickup time"},
          }},
          .monitors       = {{
              {DistrelayMonitorableVariables::trip, "-", "Trip command of the direct trip"},
              {DistrelayMonitorableVariables::transfer, "-", "Trip command of the transfer trip"},
              {DistrelayMonitorableVariables::alarm, "-", "Trip command before the no-trip flag"},
              {DistrelayMonitorableVariables::x1, "-", "Normalized timer 1"},
              {DistrelayMonitorableVariables::x2, "-", "Normalized timer 2"},
              {DistrelayMonitorableVariables::x3, "-", "Normalized timer 3"},
              {DistrelayMonitorableVariables::x4, "-", "Normalized timer 4"},
          }},
          .initial_values = {{
              {DistrelayInitialValues::trip, "-", "Trip command of the direct trip"},
              {DistrelayInitialValues::transfer, "-", "Trip command of the transfer trip"},
              {DistrelayInitialValues::za1, "-", "Zone 1 after its pickup time"},
              {DistrelayInitialValues::za2, "-", "Zone 2 after its pickup time"},
              {DistrelayInitialValues::za3, "-", "Zone 3 after its pickup time"},
              {DistrelayInitialValues::ir, "p.u.", "Measured current, real component"},
              {DistrelayInitialValues::ii, "p.u.", "Measured current, imaginary component"},
              {DistrelayInitialValues::zb1, "-", "Zone 1 of the far relay"},
              {DistrelayInitialValues::zb2, "-", "Zone 2 of the far relay"},
              {DistrelayInitialValues::zb3, "-", "Zone 3 of the far relay"},
          }},
      };

      static_assert(DISTRELAY_MANIFEST.complete());
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
