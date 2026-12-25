/**
 * @file Esdc1a.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT IEEE type DC1A excitation system.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Exciter/ESDC1A`.
 */

#pragma once

#include <array>
#include <cstddef>
#include <tuple>
#include <vector>

#include <GridKit/Model/Controller/Esdc1a/Esdc1a.hpp>
#include <GridKit/Model/EMT/Component/Controller/Controller.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    using Model::Controller::Esdc1aInputs;
    using Model::Controller::Esdc1aInternalVariables;
    using Model::Controller::Esdc1aParameters;

    /// Ratings of an `Esdc1a`
    enum class Esdc1aRatings : size_t
    {
      V, ///< Rated line-to-line RMS voltage [V]
    };

    /// Signal outputs of an `Esdc1a`
    enum class Esdc1aSignalOutputs : size_t
    {
      efd, ///< Field voltage [p.u.]
    };

    /// Initial values of an `Esdc1a`
    enum class Esdc1aInitialValues : size_t
    {
      vt,    ///< Terminal voltage
      omega, ///< Rotor speed
      vref,  ///< Voltage reference
      vs,    ///< Stabilizer signal
      vuel,  ///< Underexcitation limiter signal
      efd,   ///< Field voltage
    };

    /// Type of the manifest of an `Esdc1a`
    using Esdc1aManifest = ComponentManifest<Esdc1aParameters, Utilities::EmptyEnum, Esdc1aInputs, Esdc1aSignalOutputs, Esdc1aInternalVariables, Esdc1aInitialValues, Esdc1aRatings>;

    /// Units, symbols and descriptions of an `Esdc1a`
    inline constexpr Esdc1aManifest ESDC1A_MANIFEST{
        .class_name     = "Esdc1a",
        .description    = "IEEE type DC1A excitation system",
        .parameters     = {{
            {Esdc1aParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
            {Esdc1aParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
            {Esdc1aParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
            {Esdc1aParameters::Tb, "s", "T_B", "Input lead-lag denominator time constant"},
            {Esdc1aParameters::Tc, "s", "T_C", "Input lead-lag numerator time constant"},
            {Esdc1aParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
            {Esdc1aParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
            {Esdc1aParameters::Ke, "p.u.", "K_E", "Exciter field resistance line slope margin"},
            {Esdc1aParameters::Te, "s", "T_E", "Exciter time constant"},
            {Esdc1aParameters::Kf, "p.u.", "K_F", "Stabilizing feedback gain"},
            {Esdc1aParameters::Tf1, "s", "T_{F1}", "Stabilizing feedback time constant"},
            {Esdc1aParameters::Spdmlt, "-", "s_{\\mathrm{spd}}", "Field-voltage speed-multiplier flag"},
            {Esdc1aParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
            {Esdc1aParameters::Se1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
            {Esdc1aParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
            {Esdc1aParameters::Se2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
            {Esdc1aParameters::UEL, "-", "I_{\\mathrm{uel}}", "Underexcitation limiter input selector"},
            {Esdc1aParameters::exclim, "-", "s_{\\mathrm{lim}}", "Exciter field-voltage-state lower-limit flag"},
        }},
        .ratings        = {{
            {Esdc1aRatings::V, "V", "V", "Rated line-to-line RMS voltage"},
        }},
        .buses          = {},
        .inputs         = {{
            {Esdc1aInputs::vt, "Terminal voltage [V]"},
            {Esdc1aInputs::omega, "Rotor speed on the system frequency base"},
            {Esdc1aInputs::vref, "Voltage reference"},
            {Esdc1aInputs::vs, "Stabilizer signal"},
            {Esdc1aInputs::vuel, "Underexcitation limiter signal"},
        }},
        .outputs        = {{
            {Esdc1aSignalOutputs::efd, "Field voltage"},
        }},
        .monitors       = {{
            {Esdc1aInternalVariables::efdp, "p.u.", "Exciter field-voltage state"},
            {Esdc1aInternalVariables::vc, "p.u.", "Filtered terminal-voltage magnitude"},
            {Esdc1aInternalVariables::vr, "p.u.", "Voltage-regulator output"},
            {Esdc1aInternalVariables::vf, "p.u.", "Stabilizing feedback state"},
            {Esdc1aInternalVariables::xll, "p.u.", "Input lead-lag denominator state"},
            {Esdc1aInternalVariables::ev, "p.u.", "Voltage-error summing output"},
            {Esdc1aInternalVariables::vll, "p.u.", "Input lead-lag output"},
            {Esdc1aInternalVariables::vhv, "p.u.", "High-value gate output"},
            {Esdc1aInternalVariables::se, "p.u.", "Saturation contribution"},
            {Esdc1aInternalVariables::vfe, "p.u.", "Exciter feedback drive"},
            {Esdc1aInternalVariables::efd, "p.u.", "Field voltage"},
        }},
        .initial_values = {{
            {Esdc1aInitialValues::vt, "V", "Terminal voltage"},
            {Esdc1aInitialValues::omega, "p.u.", "Rotor speed on the system frequency base"},
            {Esdc1aInitialValues::vref, "p.u.", "Voltage reference"},
            {Esdc1aInitialValues::vs, "p.u.", "Stabilizer signal"},
            {Esdc1aInitialValues::vuel, "p.u.", "Underexcitation limiter signal"},
            {Esdc1aInitialValues::efd, "p.u.", "Field voltage"},
        }},
    };

    static_assert(ESDC1A_MANIFEST.complete());

    /// `Esdc1a` with the terminal voltage in volts and the speed in per unit
    template <typename RealT, typename IdxT>
    struct Esdc1aData : Model::Controller::Esdc1a<RealT, IdxT>
    {
      using ControllerT   = Model::Controller::Esdc1a<RealT, IdxT>;
      using Buses         = Utilities::EmptyEnum;
      using SignalInputs  = Esdc1aInputs;
      using SignalOutputs = Esdc1aSignalOutputs;
      using InitialValues = Esdc1aInitialValues;

      static constexpr const auto& MANIFEST = ESDC1A_MANIFEST;
      static constexpr std::array  SIGNAL_OUTPUTS{Esdc1aInternalVariables::efd};

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialScalars(values);
      }

      RealT V{ZERO<RealT>};

      static constexpr std::tuple PARAMETERS = std::tuple_cat(ControllerT::PARAMETERS,
                                                              std::tuple{Parameter{Esdc1aRatings::V, &Esdc1aData::V}});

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
        y[ControllerT::VC]   = w[ControllerT::VT] / this->V;
        y[ControllerT::SE]   = this->SB * Math::qramp(efdp - this->SA);
        y[ControllerT::VFE]  = this->Ke * efdp + y[ControllerT::SE];
        y[ControllerT::VR]   = y[ControllerT::VFE];
        y[ControllerT::EV]   = w[ControllerT::VREF] + w[ControllerT::VS] + this->uel_on * w[ControllerT::VUEL] - y[ControllerT::VC];
        y[ControllerT::XLL]  = y[ControllerT::EV];
        y[ControllerT::VLL]  = y[ControllerT::EV];
        y[ControllerT::VHV]  = this->uel_on * y[ControllerT::VLL] + (ONE<RealT> - this->uel_on) * Math::max(y[ControllerT::VLL], w[ControllerT::VUEL]);
        if ((this->lim_on > ZERO<RealT> && efdp < ZERO<RealT>) || y[ControllerT::VR] < this->Vrmin - INITIAL_STATE_TOLERANCE<RealT> || y[ControllerT::VR] > this->Vrmax + INITIAL_STATE_TOLERANCE<RealT>)
        {
          return 1;
        }
        return 0;
      }

      /// Tag the differential states of `Esdc1a`
      void tagDifferentiable(std::vector<bool>& tag) const
      {
        tag[ControllerT::EFDP] = true;
        tag[ControllerT::VC]   = true;
        tag[ControllerT::VR]   = true;
        tag[ControllerT::VF]   = true;
        tag[ControllerT::XLL]  = true;
      }

      /// Residuals of the controller, with the terminal voltage in per unit of `V` and the speed as a deviation
      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, RealT, RealT, T* f) const
      {
        const std::array<T, Utilities::enum_size<Esdc1aInputs>()> u{w[ControllerT::VT] / V, w[ControllerT::OMEGA] - ONE<RealT>, w[ControllerT::VREF], w[ControllerT::VS], w[ControllerT::VUEL]};
        ControllerT::internalResidual(y, yp, u.data(), f);
      }
    };

    /// IEEE type DC1A excitation system
    template <typename scalar_type, typename index_type>
    using Esdc1a = Controller<Esdc1aData, scalar_type, index_type>;
  } // namespace EMT
} // namespace GridKit
