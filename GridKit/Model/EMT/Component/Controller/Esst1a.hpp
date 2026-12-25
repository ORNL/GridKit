/**
 * @file Esst1a.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT IEEE type ST1A excitation system.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Exciter/ESST1A`.
 */

#pragma once

#include <array>
#include <cstddef>
#include <tuple>
#include <vector>

#include <GridKit/Model/Controller/Esst1a/Esst1a.hpp>
#include <GridKit/Model/EMT/Component/Controller/Controller.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    using Model::Controller::Esst1aInputs;
    using Model::Controller::Esst1aInternalVariables;
    using Model::Controller::Esst1aParameters;

    /// Ratings of an `Esst1a`
    enum class Esst1aRatings : size_t
    {
      V, ///< Rated line-to-line RMS voltage [V]
    };

    /// Signal outputs of an `Esst1a`
    enum class Esst1aSignalOutputs : size_t
    {
      efd, ///< Field voltage [p.u.]
    };

    /// Initial values of an `Esst1a`
    enum class Esst1aInitialValues : size_t
    {
      vt,   ///< Terminal voltage
      ifd,  ///< Field current
      vref, ///< Voltage reference
      vs,   ///< Stabilizer signal
      vuel, ///< Underexcitation limiter signal
      voel, ///< Overexcitation limiter signal
      efd,  ///< Field voltage
    };

    /// Type of the manifest of an `Esst1a`
    using Esst1aManifest = ComponentManifest<Esst1aParameters, Utilities::EmptyEnum, Esst1aInputs, Esst1aSignalOutputs, Esst1aInternalVariables, Esst1aInitialValues, Esst1aRatings>;

    /// Units, symbols and descriptions of an `Esst1a`
    inline constexpr Esst1aManifest ESST1A_MANIFEST{
        .class_name     = "Esst1a",
        .description    = "IEEE type ST1A excitation system",
        .parameters     = {{
            {Esst1aParameters::UEL, "-", "\\mathrm{UEL}", "Underexcitation limiter input selector"},
            {Esst1aParameters::VOS, "-", "\\mathrm{VOS}", "Stabilizer input selector"},
            {Esst1aParameters::Tr, "s", "T_R", "Time constant for voltage sensing"},
            {Esst1aParameters::Vimax, "p.u.", "V_I^{\\max}", "Maximum voltage error"},
            {Esst1aParameters::Vimin, "p.u.", "V_I^{\\min}", "Minimum voltage error"},
            {Esst1aParameters::Tc, "s", "T_C", "Numerator time constant of the first lead-lag"},
            {Esst1aParameters::Tb, "s", "T_B", "Denominator time constant of the first lead-lag"},
            {Esst1aParameters::Tc1, "s", "T_{C1}", "Numerator time constant of the second lead-lag"},
            {Esst1aParameters::Tb1, "s", "T_{B1}", "Denominator time constant of the second lead-lag"},
            {Esst1aParameters::Ka, "p.u.", "K_A", "Voltage regulator gain"},
            {Esst1aParameters::Ta, "s", "T_A", "Voltage regulator time constant"},
            {Esst1aParameters::Vamax, "p.u.", "V_A^{\\max}", "Maximum voltage regulator output"},
            {Esst1aParameters::Vamin, "p.u.", "V_A^{\\min}", "Minimum voltage regulator output"},
            {Esst1aParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum field voltage per unit of terminal voltage"},
            {Esst1aParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum field voltage per unit of terminal voltage"},
            {Esst1aParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
            {Esst1aParameters::Kf, "p.u.", "K_F", "Coefficient for feedback"},
            {Esst1aParameters::Tf, "s", "T_F", "Time constant for feedback"},
            {Esst1aParameters::Klr, "p.u.", "K_{\\mathrm{LR}}", "Field current limiter gain"},
            {Esst1aParameters::Ilr, "p.u.", "I_{\\mathrm{LR}}", "Field current limit"},
        }},
        .ratings        = {{
            {Esst1aRatings::V, "V", "V", "Rated line-to-line RMS voltage"},
        }},
        .buses          = {},
        .inputs         = {{
            {Esst1aInputs::vt, "Terminal voltage [V]"},
            {Esst1aInputs::ifd, "Field current on the exciter base"},
            {Esst1aInputs::vref, "Voltage reference"},
            {Esst1aInputs::vs, "Stabilizer signal"},
            {Esst1aInputs::vuel, "Underexcitation limiter signal"},
            {Esst1aInputs::voel, "Overexcitation limiter signal"},
        }},
        .outputs        = {{
            {Esst1aSignalOutputs::efd, "Field voltage"},
        }},
        .monitors       = {{
            {Esst1aInternalVariables::vc, "p.u.", "Sensed terminal voltage"},
            {Esst1aInternalVariables::xll, "p.u.", "First lead-lag state"},
            {Esst1aInternalVariables::xll1, "p.u.", "Second lead-lag state"},
            {Esst1aInternalVariables::va, "p.u.", "Voltage regulator output"},
            {Esst1aInternalVariables::xf, "p.u.", "Stabilizing feedback state"},
            {Esst1aInternalVariables::vi, "p.u.", "Limited voltage error"},
            {Esst1aInternalVariables::vll, "p.u.", "First lead-lag output"},
            {Esst1aInternalVariables::vg, "p.u.", "Regulator output after the limiters"},
            {Esst1aInternalVariables::efd, "p.u.", "Field voltage"},
        }},
        .initial_values = {{
            {Esst1aInitialValues::vt, "V", "Terminal voltage"},
            {Esst1aInitialValues::ifd, "p.u.", "Field current on the exciter base"},
            {Esst1aInitialValues::vref, "p.u.", "Voltage reference"},
            {Esst1aInitialValues::vs, "p.u.", "Stabilizer signal"},
            {Esst1aInitialValues::vuel, "p.u.", "Underexcitation limiter signal"},
            {Esst1aInitialValues::voel, "p.u.", "Overexcitation limiter signal"},
            {Esst1aInitialValues::efd, "p.u.", "Field voltage"},
        }},
    };

    static_assert(ESST1A_MANIFEST.complete());

    /// `Esst1a` with the terminal voltage in volts
    template <typename RealT, typename IdxT>
    struct Esst1aData : Model::Controller::Esst1a<RealT, IdxT>
    {
      using ControllerT   = Model::Controller::Esst1a<RealT, IdxT>;
      using Buses         = Utilities::EmptyEnum;
      using SignalInputs  = Esst1aInputs;
      using SignalOutputs = Esst1aSignalOutputs;
      using InitialValues = Esst1aInitialValues;

      static constexpr const auto& MANIFEST = ESST1A_MANIFEST;
      static constexpr std::array  SIGNAL_OUTPUTS{Esst1aInternalVariables::efd};

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialScalars(values);
      }

      RealT V{ZERO<RealT>};

      static constexpr std::tuple PARAMETERS = std::tuple_cat(ControllerT::PARAMETERS,
                                                              std::tuple{Parameter{Esst1aRatings::V, &Esst1aData::V}});

      /// Check the controller and the rated voltage
      void verify(Model::ConfigurationChecks& checks) const
      {
        ControllerT::verify(checks);
        checks.check(V > ZERO<RealT>, "V must be positive");
      }

      /// Recover the regulator states from the voltage error
      int initialize(RealT* y, const RealT* w, RealT, RealT) const
      {
        y[ControllerT::VC]   = w[ControllerT::VT] / this->V;
        const RealT ve       = Math::clamp(w[ControllerT::VREF] - y[ControllerT::VC] + this->vs_on * w[ControllerT::VS] + this->uel_on * w[ControllerT::VUEL], this->Vimin, this->Vimax);
        y[ControllerT::VI]   = ve + this->uel_in_on * Math::ramp(w[ControllerT::VUEL] - ve);
        y[ControllerT::XLL]  = y[ControllerT::VI];
        y[ControllerT::VLL]  = y[ControllerT::VI];
        y[ControllerT::XLL1] = y[ControllerT::VI];
        y[ControllerT::VA]   = std::clamp(this->Ka * y[ControllerT::VI], this->Vamin, this->Vamax);
        const RealT vr       = y[ControllerT::VA] + this->vs_out_on * w[ControllerT::VS] - this->Klr * Math::ramp(w[ControllerT::IFD] - this->Ilr);
        y[ControllerT::VG]   = Math::min(vr + this->uel_out_on * Math::ramp(w[ControllerT::VUEL] - vr), w[ControllerT::VOEL]);
        y[ControllerT::XF]   = y[ControllerT::VG];
        return 0;
      }

      /// Tag the differential states of `Esst1a`
      void tagDifferentiable(std::vector<bool>& tag) const
      {
        tag[ControllerT::VC]   = true;
        tag[ControllerT::XLL]  = true;
        tag[ControllerT::XLL1] = true;
        tag[ControllerT::VA]   = true;
        tag[ControllerT::XF]   = true;
      }

      /// Residuals of the controller, with the terminal voltage in per unit of `V`
      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, RealT, RealT, T* f) const
      {
        const std::array<T, Utilities::enum_size<Esst1aInputs>()> u{w[ControllerT::VT] / V, w[ControllerT::IFD], w[ControllerT::VREF], w[ControllerT::VS], w[ControllerT::VUEL], w[ControllerT::VOEL]};
        ControllerT::internalResidual(y, yp, u.data(), f);
      }
    };

    /// IEEE type ST1A excitation system
    template <typename scalar_type, typename index_type>
    using Esst1a = Controller<Esst1aData, scalar_type, index_type>;
  } // namespace EMT
} // namespace GridKit
