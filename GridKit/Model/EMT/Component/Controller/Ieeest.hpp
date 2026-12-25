/**
 * @file Ieeest.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT IEEE power system stabilizer.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Stabilizer/IEEEST`.
 */

#pragma once

#include <array>
#include <vector>

#include <GridKit/Model/Controller/Ieeest/Ieeest.hpp>
#include <GridKit/Model/EMT/Component/Controller/Controller.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    using Model::Controller::IeeestInputs;
    using Model::Controller::IeeestInternalVariables;
    using Model::Controller::IeeestParameters;

    /// Signal outputs of an `Ieeest`
    enum class IeeestSignalOutputs : size_t
    {
      vss, ///< Limited stabilizer signal [p.u.]
    };

    /// Initial values of an `Ieeest`
    enum class IeeestInitialValues : size_t
    {
      u,   ///< Stabilizer input
      vss, ///< Limited stabilizer signal
    };

    /// Type of the manifest of an `Ieeest`
    using IeeestManifest = ComponentManifest<IeeestParameters, Utilities::EmptyEnum, IeeestInputs, IeeestSignalOutputs, IeeestInternalVariables, IeeestInitialValues>;

    /// Units, symbols and descriptions of an `Ieeest`
    inline constexpr IeeestManifest IEEEST_MANIFEST{
        .class_name     = "Ieeest",
        .description    = "IEEE power system stabilizer",
        .parameters     = {{
            {IeeestParameters::A1, "s", "A_1", "Notch denominator coefficient"},
            {IeeestParameters::A2, "s^2", "A_2", "Notch denominator coefficient"},
            {IeeestParameters::A3, "s", "A_3", "Notch denominator coefficient"},
            {IeeestParameters::A4, "s^2", "A_4", "Notch denominator coefficient"},
            {IeeestParameters::A5, "s", "A_5", "Notch numerator coefficient"},
            {IeeestParameters::A6, "s^2", "A_6", "Notch numerator coefficient"},
            {IeeestParameters::T1, "s", "T_1", "Lead-lag 1 numerator time constant"},
            {IeeestParameters::T2, "s", "T_2", "Lead-lag 1 denominator time constant"},
            {IeeestParameters::T3, "s", "T_3", "Lead-lag 2 numerator time constant"},
            {IeeestParameters::T4, "s", "T_4", "Lead-lag 2 denominator time constant"},
            {IeeestParameters::T5, "s", "T_5", "Washout numerator time constant"},
            {IeeestParameters::T6, "s", "T_6", "Washout denominator time constant"},
            {IeeestParameters::Ks, "p.u.", "K_\\mathrm{s}", "Stabilizer gain"},
            {IeeestParameters::Lsmin, "p.u.", "L_\\mathrm{s}^{\\min}", "Minimum stabilizer output limit"},
            {IeeestParameters::Lsmax, "p.u.", "L_\\mathrm{s}^{\\max}", "Maximum stabilizer output limit"},
            {IeeestParameters::Vcl, "p.u.", "V_\\mathrm{cl}", "Lower cutout voltage (unsupported)"},
            {IeeestParameters::Vcu, "p.u.", "V_\\mathrm{cu}", "Upper cutout voltage (unsupported)"},
            {IeeestParameters::Tdelay, "s", "T_\\mathrm{delay}", "Input delay (unsupported)"},
        }},
        .buses          = {},
        .inputs         = {{
            {IeeestInputs::u, "Stabilizer input"},
        }},
        .outputs        = {{
            {IeeestSignalOutputs::vss, "Limited stabilizer signal"},
        }},
        .monitors       = {{
            {IeeestInternalVariables::x1, "p.u.", "Notch-filter signal state"},
            {IeeestInternalVariables::x2, "p.u./s", "First derivative of the filtered signal"},
            {IeeestInternalVariables::x3, "p.u./s^2", "Second derivative of the filtered signal"},
            {IeeestInternalVariables::x4, "p.u./s^3", "Third derivative of the filtered signal"},
            {IeeestInternalVariables::x5, "p.u.", "Lead-lag 1 state"},
            {IeeestInternalVariables::x6, "p.u.", "Lead-lag 2 state"},
            {IeeestInternalVariables::x7, "p.u.", "Washout state"},
            {IeeestInternalVariables::v4, "p.u.", "Notch-filter output"},
            {IeeestInternalVariables::v5, "p.u.", "Lead-lag 1 output"},
            {IeeestInternalVariables::v6, "p.u.", "Lead-lag 2 output"},
            {IeeestInternalVariables::v7, "p.u.", "Stabilizer signal before the limits"},
            {IeeestInternalVariables::vss, "p.u.", "Limited stabilizer signal"},
        }},
        .initial_values = {{
            {IeeestInitialValues::u, "p.u.", "Stabilizer input"},
            {IeeestInitialValues::vss, "p.u.", "Limited stabilizer signal"},
        }},
    };

    static_assert(IEEEST_MANIFEST.complete());

    /// `Ieeest` with its input as given
    template <typename RealT, typename IdxT>
    struct IeeestData : Model::Controller::Ieeest<RealT>
    {
      using ControllerT   = Model::Controller::Ieeest<RealT>;
      using Buses         = Utilities::EmptyEnum;
      using SignalInputs  = IeeestInputs;
      using SignalOutputs = IeeestSignalOutputs;
      using InitialValues = IeeestInitialValues;

      static constexpr const auto& MANIFEST = IEEEST_MANIFEST;
      static constexpr std::array  SIGNAL_OUTPUTS{IeeestInternalVariables::vss};

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialScalars(values);
      }

      /// Recover the filter states from a constant input
      int initialize(RealT* y, const RealT* w, RealT, RealT) const
      {
        const RealT input  = w[ControllerT::U];
        y[ControllerT::X1] = this->use_notch * input;
        y[ControllerT::X5] = input;
        y[ControllerT::X6] = input;
        y[ControllerT::X7] = input;
        y[ControllerT::V4] = input;
        y[ControllerT::V5] = input;
        y[ControllerT::V6] = input;
        y[ControllerT::V7] = (ONE<RealT> - this->use_T6) * this->Ks * input;
        return 0;
      }

      /// Tag the notch-filter states and the enabled lead-lag and washout states
      void tagDifferentiable(std::vector<bool>& tag) const
      {
        tag[ControllerT::X1] = true;
        tag[ControllerT::X2] = true;
        tag[ControllerT::X3] = true;
        tag[ControllerT::X4] = true;
        tag[ControllerT::X5] = this->use_T2 > ZERO<RealT>;
        tag[ControllerT::X6] = this->use_T4 > ZERO<RealT>;
        tag[ControllerT::X7] = this->use_T6 > ZERO<RealT>;
      }

      /// Residuals of the controller
      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, RealT, RealT, T* f) const
      {
        ControllerT::internalResidual(y, yp, w, f);
      }
    };

    /// IEEE power system stabilizer
    template <typename scalar_type, typename index_type>
    using Ieeest = Controller<IeeestData, scalar_type, index_type>;
  } // namespace EMT
} // namespace GridKit
