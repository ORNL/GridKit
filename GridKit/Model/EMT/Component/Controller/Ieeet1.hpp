/**
 * @file Ieeet1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT IEEE type 1 excitation system.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Exciter/IEEET1`.
 */

#pragma once

#include <array>
#include <cstddef>
#include <tuple>
#include <vector>

#include <GridKit/Model/Controller/Ieeet1/Ieeet1.hpp>
#include <GridKit/Model/EMT/Component/Controller/Controller.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    using Model::Controller::Ieeet1Inputs;
    using Model::Controller::Ieeet1InternalVariables;
    using Model::Controller::Ieeet1Parameters;

    /// Ratings of an `Ieeet1`
    enum class Ieeet1Ratings : size_t
    {
      V, ///< Rated line-to-line RMS voltage [V]
    };

    /// Signal outputs of an `Ieeet1`
    enum class Ieeet1SignalOutputs : size_t
    {
      efd, ///< Field voltage [p.u.]
    };

    /// Initial values of an `Ieeet1`
    enum class Ieeet1InitialValues : size_t
    {
      vt,    ///< Terminal voltage
      omega, ///< Rotor speed
      vref,  ///< Voltage reference
      vs,    ///< Stabilizer signal
      vuel,  ///< Underexcitation limiter signal
      voel,  ///< Overexcitation limiter signal
      efd,   ///< Field voltage
    };

    /// Type of the manifest of an `Ieeet1`
    using Ieeet1Manifest = ComponentManifest<Ieeet1Parameters, Utilities::EmptyEnum, Ieeet1Inputs, Ieeet1SignalOutputs, Ieeet1InternalVariables, Ieeet1InitialValues, Ieeet1Ratings>;

    /// Units, symbols and descriptions of an `Ieeet1`
    inline constexpr Ieeet1Manifest IEEET1_MANIFEST{
        .class_name     = "Ieeet1",
        .description    = "IEEE type 1 excitation system",
        .parameters     = {{
            {Ieeet1Parameters::Tr, "s", "T_R", "Time constant for voltage sensing"},
            {Ieeet1Parameters::Ka, "p.u.", "K_A", "Coefficient for voltage regulation"},
            {Ieeet1Parameters::Ta, "s", "T_A", "Time constant for voltage regulation"},
            {Ieeet1Parameters::Ke, "p.u.", "K_E", "Exciter field resistance line slope margin"},
            {Ieeet1Parameters::Te, "s", "T_E", "Time constant for excitation system"},
            {Ieeet1Parameters::Kf, "p.u.", "K_F", "Coefficient for feedback"},
            {Ieeet1Parameters::Tf, "s", "T_F", "Time constant for feedback"},
            {Ieeet1Parameters::Vrmin, "p.u.", "V_R^{\\min}", "Lower limit to voltage regulation"},
            {Ieeet1Parameters::Vrmax, "p.u.", "V_R^{\\max}", "Upper limit to voltage regulation"},
            {Ieeet1Parameters::E1, "p.u.", "E_1", "First saturation voltage point"},
            {Ieeet1Parameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
            {Ieeet1Parameters::Se1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
            {Ieeet1Parameters::Se2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
            {Ieeet1Parameters::Ispdlim, "-", "I_{\\mathrm{spdlim}}", "Speed multiplier flag"},
        }},
        .ratings        = {{
            {Ieeet1Ratings::V, "V", "V", "Rated line-to-line RMS voltage"},
        }},
        .buses          = {},
        .inputs         = {{
            {Ieeet1Inputs::vt, "Terminal voltage [V]"},
            {Ieeet1Inputs::omega, "Rotor speed on the system frequency base"},
            {Ieeet1Inputs::vref, "Voltage reference"},
            {Ieeet1Inputs::vs, "Stabilizer signal"},
            {Ieeet1Inputs::vuel, "Underexcitation limiter signal"},
            {Ieeet1Inputs::voel, "Overexcitation limiter signal"},
        }},
        .outputs        = {{
            {Ieeet1SignalOutputs::efd, "Field voltage"},
        }},
        .monitors       = {{
            {Ieeet1InternalVariables::vts, "p.u.", "Sensed terminal voltage"},
            {Ieeet1InternalVariables::vr, "p.u.", "Voltage regulator output"},
            {Ieeet1InternalVariables::efdp, "p.u.", "Field voltage before the speed multiplier"},
            {Ieeet1InternalVariables::vfx, "p.u.", "Stabilizing feedback state"},
            {Ieeet1InternalVariables::vtr, "p.u.", "Terminal voltage error"},
            {Ieeet1InternalVariables::vf, "p.u.", "Stabilizing feedback"},
            {Ieeet1InternalVariables::ve, "p.u.", "Exciter control voltage"},
            {Ieeet1InternalVariables::efd, "p.u.", "Field voltage"},
            {Ieeet1InternalVariables::ksat, "p.u.", "Saturation contribution"},
        }},
        .initial_values = {{
            {Ieeet1InitialValues::vt, "V", "Terminal voltage"},
            {Ieeet1InitialValues::omega, "p.u.", "Rotor speed on the system frequency base"},
            {Ieeet1InitialValues::vref, "p.u.", "Voltage reference"},
            {Ieeet1InitialValues::vs, "p.u.", "Stabilizer signal"},
            {Ieeet1InitialValues::vuel, "p.u.", "Underexcitation limiter signal"},
            {Ieeet1InitialValues::voel, "p.u.", "Overexcitation limiter signal"},
            {Ieeet1InitialValues::efd, "p.u.", "Field voltage"},
        }},
    };

    static_assert(IEEET1_MANIFEST.complete());

    /// `Ieeet1` with the terminal voltage in volts and the speed in per unit
    template <typename RealT, typename IdxT>
    struct Ieeet1Data : Model::Controller::Ieeet1<RealT>
    {
      using ControllerT   = Model::Controller::Ieeet1<RealT>;
      using Buses         = Utilities::EmptyEnum;
      using SignalInputs  = Ieeet1Inputs;
      using SignalOutputs = Ieeet1SignalOutputs;
      using InitialValues = Ieeet1InitialValues;

      static constexpr const auto& MANIFEST = IEEET1_MANIFEST;
      static constexpr std::array  SIGNAL_OUTPUTS{Ieeet1InternalVariables::efd};

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialScalars(values);
      }

      RealT V{ZERO<RealT>};

      static constexpr std::tuple PARAMETERS = std::tuple_cat(ControllerT::PARAMETERS,
                                                              std::tuple{Parameter{Ieeet1Ratings::V, &Ieeet1Data::V}});

      /// Check the controller and the rated voltage
      void verify(Model::ConfigurationChecks& checks) const
      {
        ControllerT::verify(checks);
        checks.check(V > ZERO<RealT>, "V must be positive");
      }

      /// Recover the exciter and regulator states from the field voltage
      int initialize(RealT* y, const RealT* w, RealT, RealT) const
      {
        const RealT speed = ONE<RealT> + this->spd_on * (w[ControllerT::OMEGA] - ONE<RealT>);
        if (speed == ZERO<RealT>)
        {
          return 1;
        }
        const RealT efdp     = y[ControllerT::EFD] / speed;
        y[ControllerT::EFDP] = efdp;
        y[ControllerT::VTS]  = w[ControllerT::VT] / this->V;
        y[ControllerT::KSAT] = this->SB * Math::qramp(efdp - this->SA);
        y[ControllerT::VE]   = y[ControllerT::KSAT];
        y[ControllerT::VR]   = this->Ke * efdp + y[ControllerT::VE];
        y[ControllerT::VFX]  = this->Kf * efdp / this->Tf;
        y[ControllerT::VTR]  = w[ControllerT::VREF] + w[ControllerT::VS] + w[ControllerT::VUEL] + w[ControllerT::VOEL] - y[ControllerT::VTS];
        if (y[ControllerT::VR] < this->Vrmin - INITIAL_STATE_TOLERANCE<RealT> || y[ControllerT::VR] > this->Vrmax + INITIAL_STATE_TOLERANCE<RealT>)
        {
          return 1;
        }
        return 0;
      }

      /// Tag the differential states of `Ieeet1`
      void tagDifferentiable(std::vector<bool>& tag) const
      {
        tag[ControllerT::VTS]  = true;
        tag[ControllerT::VR]   = true;
        tag[ControllerT::EFDP] = true;
        tag[ControllerT::VFX]  = true;
      }

      /// Residuals of the controller, with the terminal voltage in per unit of `V` and the speed as a deviation
      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, RealT, RealT, T* f) const
      {
        const std::array<T, Utilities::enum_size<Ieeet1Inputs>()> u{w[ControllerT::VT] / V, w[ControllerT::OMEGA] - ONE<RealT>, w[ControllerT::VREF], w[ControllerT::VS], w[ControllerT::VUEL], w[ControllerT::VOEL]};
        ControllerT::internalResidual(y, yp, u.data(), f);
      }
    };

    /// IEEE type 1 excitation system
    template <typename scalar_type, typename index_type>
    using Ieeet1 = Controller<Ieeet1Data, scalar_type, index_type>;
  } // namespace EMT
} // namespace GridKit
