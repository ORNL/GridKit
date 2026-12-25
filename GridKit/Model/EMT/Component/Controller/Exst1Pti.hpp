/**
 * @file Exst1Pti.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT static excitation system.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Exciter/EXST1-PTI`.
 */

#pragma once

#include <array>
#include <cstddef>
#include <tuple>
#include <vector>

#include <GridKit/Model/Controller/Exst1Pti/Exst1Pti.hpp>
#include <GridKit/Model/EMT/Component/Controller/Controller.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    using Model::Controller::Exst1PtiInputs;
    using Model::Controller::Exst1PtiInternalVariables;
    using Model::Controller::Exst1PtiParameters;

    /// Ratings of an `Exst1Pti`
    enum class Exst1PtiRatings : size_t
    {
      V, ///< Rated line-to-line RMS voltage [V]
    };

    /// Signal outputs of an `Exst1Pti`
    enum class Exst1PtiSignalOutputs : size_t
    {
      efd, ///< Field voltage [p.u.]
    };

    /// Initial values of an `Exst1Pti`
    enum class Exst1PtiInitialValues : size_t
    {
      vt,   ///< Terminal voltage
      ifd,  ///< Field current
      vref, ///< Voltage reference
      vs,   ///< Stabilizer signal
      vuel, ///< Underexcitation limiter signal
      voel, ///< Overexcitation limiter signal
      efd,  ///< Field voltage
    };

    /// Type of the manifest of an `Exst1Pti`
    using Exst1PtiManifest = ComponentManifest<Exst1PtiParameters, Utilities::EmptyEnum, Exst1PtiInputs, Exst1PtiSignalOutputs, Exst1PtiInternalVariables, Exst1PtiInitialValues, Exst1PtiRatings>;

    /// Units, symbols and descriptions of an `Exst1Pti`
    inline constexpr Exst1PtiManifest EXST1PTI_MANIFEST{
        .class_name     = "Exst1Pti",
        .description    = "Static excitation system",
        .parameters     = {{
            {Exst1PtiParameters::Tr, "s", "T_R", "Time constant for voltage sensing"},
            {Exst1PtiParameters::Vimax, "p.u.", "V_I^{\\max}", "Maximum voltage error"},
            {Exst1PtiParameters::Vimin, "p.u.", "V_I^{\\min}", "Minimum voltage error"},
            {Exst1PtiParameters::Tc, "s", "T_C", "Numerator time constant of the lead-lag"},
            {Exst1PtiParameters::Tb, "s", "T_B", "Denominator time constant of the lead-lag"},
            {Exst1PtiParameters::Ka, "p.u.", "K_A", "Voltage regulator gain"},
            {Exst1PtiParameters::Ta, "s", "T_A", "Voltage regulator time constant"},
            {Exst1PtiParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum field voltage per unit of terminal voltage"},
            {Exst1PtiParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum field voltage per unit of terminal voltage"},
            {Exst1PtiParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
            {Exst1PtiParameters::Kf, "p.u.", "K_F", "Coefficient for feedback"},
            {Exst1PtiParameters::Tf, "s", "T_F", "Time constant for feedback"},
        }},
        .ratings        = {{
            {Exst1PtiRatings::V, "V", "V", "Rated line-to-line RMS voltage"},
        }},
        .buses          = {},
        .inputs         = {{
            {Exst1PtiInputs::vt, "Terminal voltage [V]"},
            {Exst1PtiInputs::ifd, "Field current on the exciter base"},
            {Exst1PtiInputs::vref, "Voltage reference"},
            {Exst1PtiInputs::vs, "Stabilizer signal"},
            {Exst1PtiInputs::vuel, "Underexcitation limiter signal"},
            {Exst1PtiInputs::voel, "Overexcitation limiter signal"},
        }},
        .outputs        = {{
            {Exst1PtiSignalOutputs::efd, "Field voltage"},
        }},
        .monitors       = {{
            {Exst1PtiInternalVariables::vc, "p.u.", "Sensed terminal voltage"},
            {Exst1PtiInternalVariables::xll, "p.u.", "Lead-lag state"},
            {Exst1PtiInternalVariables::va, "p.u.", "Voltage regulator output"},
            {Exst1PtiInternalVariables::xf, "p.u.", "Stabilizing feedback state"},
            {Exst1PtiInternalVariables::vi, "p.u.", "Limited voltage error"},
            {Exst1PtiInternalVariables::efd, "p.u.", "Field voltage"},
        }},
        .initial_values = {{
            {Exst1PtiInitialValues::vt, "V", "Terminal voltage"},
            {Exst1PtiInitialValues::ifd, "p.u.", "Field current on the exciter base"},
            {Exst1PtiInitialValues::vref, "p.u.", "Voltage reference"},
            {Exst1PtiInitialValues::vs, "p.u.", "Stabilizer signal"},
            {Exst1PtiInitialValues::vuel, "p.u.", "Underexcitation limiter signal"},
            {Exst1PtiInitialValues::voel, "p.u.", "Overexcitation limiter signal"},
            {Exst1PtiInitialValues::efd, "p.u.", "Field voltage"},
        }},
    };

    static_assert(EXST1PTI_MANIFEST.complete());

    /// `Exst1Pti` with the terminal voltage in volts
    template <typename RealT, typename IdxT>
    struct Exst1PtiData : Model::Controller::Exst1Pti<RealT>
    {
      using ControllerT   = Model::Controller::Exst1Pti<RealT>;
      using Buses         = Utilities::EmptyEnum;
      using SignalInputs  = Exst1PtiInputs;
      using SignalOutputs = Exst1PtiSignalOutputs;
      using InitialValues = Exst1PtiInitialValues;

      static constexpr const auto& MANIFEST = EXST1PTI_MANIFEST;
      static constexpr std::array  SIGNAL_OUTPUTS{Exst1PtiInternalVariables::efd};

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialScalars(values);
      }

      RealT V{ZERO<RealT>};

      static constexpr std::tuple PARAMETERS = std::tuple_cat(ControllerT::PARAMETERS,
                                                              std::tuple{Parameter{Exst1PtiRatings::V, &Exst1PtiData::V}});

      /// Check the controller and the rated voltage
      void verify(Model::ConfigurationChecks& checks) const
      {
        ControllerT::verify(checks);
        checks.check(V > ZERO<RealT>, "V must be positive");
      }

      /// Recover the regulator states from the voltage error
      int initialize(RealT* y, const RealT* w, RealT, RealT) const
      {
        y[ControllerT::VC]  = w[ControllerT::VT] / this->V;
        y[ControllerT::VI]  = Math::clamp(w[ControllerT::VREF] + w[ControllerT::VS] + w[ControllerT::VUEL] + w[ControllerT::VOEL] - y[ControllerT::VC], this->Vimin, this->Vimax);
        y[ControllerT::XLL] = y[ControllerT::VI];
        y[ControllerT::VA]  = this->Ka * y[ControllerT::VI];
        y[ControllerT::XF]  = y[ControllerT::VA];
        return 0;
      }

      /// Tag the differential states of `Exst1Pti`
      void tagDifferentiable(std::vector<bool>& tag) const
      {
        tag[ControllerT::VC]  = true;
        tag[ControllerT::XLL] = true;
        tag[ControllerT::VA]  = true;
        tag[ControllerT::XF]  = true;
      }

      /// Residuals of the controller, with the terminal voltage in per unit of `V`
      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, RealT, RealT, T* f) const
      {
        const std::array<T, Utilities::enum_size<Exst1PtiInputs>()> u{w[ControllerT::VT] / V, w[ControllerT::IFD], w[ControllerT::VREF], w[ControllerT::VS], w[ControllerT::VUEL], w[ControllerT::VOEL]};
        ControllerT::internalResidual(y, yp, u.data(), f);
      }
    };

    /// Static excitation system
    template <typename scalar_type, typename index_type>
    using Exst1Pti = Controller<Exst1PtiData, scalar_type, index_type>;
  } // namespace EMT
} // namespace GridKit
