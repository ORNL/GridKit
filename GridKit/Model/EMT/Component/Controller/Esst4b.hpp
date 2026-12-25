/**
 * @file Esst4b.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT IEEE type ST4B excitation system.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Exciter/ESST4B`.
 */

#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <tuple>
#include <vector>

#include <GridKit/Model/Controller/Esst4b/Esst4b.hpp>
#include <GridKit/Model/EMT/Component/Controller/Controller.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>
#include <GridKit/Model/EMT/Operators/Reference/ThreePhase.hpp>

namespace GridKit
{
  namespace EMT
  {
    using Model::Controller::Esst4bInternalVariables;
    using Model::Controller::Esst4bParameters;

    /// Buses of an `Esst4b`
    enum class Esst4bBuses : size_t
    {
      bus, ///< Terminal bus whose voltage the exciter reads
    };

    /// Signal inputs of an `Esst4b`
    enum class Esst4bSignalInputs : size_t
    {
      vt,   ///< Terminal voltage [V]
      i,    ///< Terminal current out of the machine, phases a, b and c [A]
      ifd,  ///< Field current on the exciter base [p.u.]
      vref, ///< Voltage reference [p.u.]
      vs,   ///< Stabilizer signal [p.u.]
      vuel, ///< Underexcitation limiter signal [p.u.]
      voel, ///< Overexcitation limiter signal [p.u.]
    };

    /// Ratings of an `Esst4b`
    enum class Esst4bRatings : size_t
    {
      V, ///< Rated line-to-line RMS voltage of the machine [V]
      S, ///< Rated three-phase apparent power of the machine [VA]
    };

    /// Signal outputs of an `Esst4b`
    enum class Esst4bSignalOutputs : size_t
    {
      efd, ///< Field voltage [p.u.]
    };

    /// Initial values of an `Esst4b`
    enum class Esst4bInitialValues : size_t
    {
      vt,   ///< Terminal voltage
      i,    ///< Terminal current out of the machine, phases a, b and c
      ifd,  ///< Field current
      vref, ///< Voltage reference
      vs,   ///< Stabilizer signal
      vuel, ///< Underexcitation limiter signal
      voel, ///< Overexcitation limiter signal
      efd,  ///< Field voltage
    };

    /// Type of the manifest of an `Esst4b`
    using Esst4bManifest = ComponentManifest<Esst4bParameters, Esst4bBuses, Esst4bSignalInputs, Esst4bSignalOutputs, Esst4bInternalVariables, Esst4bInitialValues, Esst4bRatings>;

    /// Units, symbols and descriptions of an `Esst4b`
    inline constexpr Esst4bManifest ESST4B_MANIFEST{
        .class_name     = "Esst4b",
        .description    = "IEEE type ST4B excitation system",
        .parameters     = {{
            {Esst4bParameters::Tr, "s", "T_R", "Time constant for voltage sensing"},
            {Esst4bParameters::Kpr, "p.u.", "K_{\\mathrm{pr}}", "Voltage regulator proportional gain"},
            {Esst4bParameters::Kir, "p.u./s", "K_{\\mathrm{ir}}", "Voltage regulator integral gain"},
            {Esst4bParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage regulator output"},
            {Esst4bParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage regulator output"},
            {Esst4bParameters::Ta, "s", "T_A", "Voltage regulator time constant"},
            {Esst4bParameters::Kpm, "p.u.", "K_{\\mathrm{pm}}", "Field regulator proportional gain"},
            {Esst4bParameters::Kim, "p.u./s", "K_{\\mathrm{im}}", "Field regulator integral gain"},
            {Esst4bParameters::Vmmax, "p.u.", "V_M^{\\max}", "Maximum field regulator output"},
            {Esst4bParameters::Vmmin, "p.u.", "V_M^{\\min}", "Minimum field regulator output"},
            {Esst4bParameters::Kg, "p.u.", "K_G", "Field voltage feedback gain"},
            {Esst4bParameters::Kp, "p.u.", "K_P", "Potential source gain magnitude"},
            {Esst4bParameters::Ki, "p.u.", "K_I", "Current source gain"},
            {Esst4bParameters::Vbmax, "p.u.", "V_B^{\\max}", "Maximum rectifier source voltage"},
            {Esst4bParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
            {Esst4bParameters::Xl, "p.u.", "X_L", "Potential source reactance"},
            {Esst4bParameters::ThetaP, "deg", "\\theta_P", "Potential source gain angle"},
            {Esst4bParameters::Vgmax, "p.u.", "V_G^{\\max}", "Maximum field voltage feedback"},
        }},
        .ratings        = {{
            {Esst4bRatings::V, "V", "V", "Rated line-to-line RMS voltage of the machine"},
            {Esst4bRatings::S, "VA", "S", "Rated three-phase apparent power of the machine"},
        }},
        .buses          = {{
            {Esst4bBuses::bus, "Terminal bus whose voltage the exciter reads"},
        }},
        .inputs         = {{
            {Esst4bSignalInputs::vt, "Terminal voltage [V]"},
            {Esst4bSignalInputs::i, "Terminal current out of the machine, phases a, b and c [A]"},
            {Esst4bSignalInputs::ifd, "Field current on the exciter base"},
            {Esst4bSignalInputs::vref, "Voltage reference"},
            {Esst4bSignalInputs::vs, "Stabilizer signal"},
            {Esst4bSignalInputs::vuel, "Underexcitation limiter signal"},
            {Esst4bSignalInputs::voel, "Overexcitation limiter signal"},
        }},
        .outputs        = {{
            {Esst4bSignalOutputs::efd, "Field voltage"},
        }},
        .monitors       = {{
            {Esst4bInternalVariables::vc, "p.u.", "Sensed terminal voltage"},
            {Esst4bInternalVariables::xr, "p.u.", "Voltage regulator integral state"},
            {Esst4bInternalVariables::va, "p.u.", "Voltage regulator output"},
            {Esst4bInternalVariables::xm, "p.u.", "Field regulator integral state"},
            {Esst4bInternalVariables::vb, "p.u.", "Rectifier source voltage"},
            {Esst4bInternalVariables::efd, "p.u.", "Field voltage"},
        }},
        .initial_values = {{
            {Esst4bInitialValues::vt, "V", "Terminal voltage"},
            {Esst4bInitialValues::i, "A", "Terminal current out of the machine, phases a, b and c"},
            {Esst4bInitialValues::ifd, "p.u.", "Field current on the exciter base"},
            {Esst4bInitialValues::vref, "p.u.", "Voltage reference"},
            {Esst4bInitialValues::vs, "p.u.", "Stabilizer signal"},
            {Esst4bInitialValues::vuel, "p.u.", "Underexcitation limiter signal"},
            {Esst4bInitialValues::voel, "p.u.", "Overexcitation limiter signal"},
            {Esst4bInitialValues::efd, "p.u.", "Field voltage"},
        }},
    };

    static_assert(ESST4B_MANIFEST.complete());

    /// `Esst4b` with the terminal voltage in volts and the terminal current in amperes
    template <typename RealT, typename IdxT>
    struct Esst4bData : Model::Controller::Esst4b<RealT>
    {
      using ControllerT   = Model::Controller::Esst4b<RealT>;
      using Buses         = Esst4bBuses;
      using SignalInputs  = Esst4bSignalInputs;
      using SignalOutputs = Esst4bSignalOutputs;
      using InitialValues = Esst4bInitialValues;

      static constexpr const auto& MANIFEST = ESST4B_MANIFEST;
      static constexpr std::array  SIGNAL_OUTPUTS{Esst4bInternalVariables::efd};

      static constexpr size_t PHASES{3};

      static constexpr std::array<IdxT, Utilities::enum_size<Esst4bSignalInputs>()> NUM_INPUT_VARIABLES{1, PHASES, 1, 1, 1, 1, 1};

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        for (const auto key : Utilities::enum_values<InitialValues>())
        {
          if (key == InitialValues::i)
          {
            requireInitialValue(values, key, PHASES);
          }
          else
          {
            requireInitialScalar(values, key);
          }
        }
      }

      RealT V{ZERO<RealT>};
      RealT S{ZERO<RealT>};

      static constexpr std::tuple PARAMETERS = std::tuple_cat(ControllerT::PARAMETERS,
                                                              std::tuple{Parameter{Esst4bRatings::V, &Esst4bData::V},
                                                                         Parameter{Esst4bRatings::S, &Esst4bData::S}});

      /// Check the controller and the ratings
      void verify(Model::ConfigurationChecks& checks) const
      {
        ControllerT::verify(checks);
        checks.check(V > ZERO<RealT>, "V must be positive");
        checks.check(S > ZERO<RealT>, "S must be positive");
      }

      /// Recover the regulator states from the field voltage and the rectifier source voltage
      int initialize(RealT* y, const RealT* w, RealT, RealT) const
      {
        const RealT            v_peak = std::sqrt(TWO<RealT> / THREE<RealT>) * this->V;
        const RealT            i_peak = std::numbers::sqrt2_v<RealT> * this->S / (std::numbers::sqrt3_v<RealT> * this->V);
        const AlphaBeta<RealT> v      = clarke(w + V_IN);
        const AlphaBeta<RealT> i      = clarke(w + I_IN);
        y[ControllerT::VB]            = Math::min(this->sourceVoltage(v.alpha / v_peak, v.beta / v_peak, i.alpha / i_peak, i.beta / i_peak, w[IFD_IN]), this->Vbmax);
        y[ControllerT::VC]            = w[VT_IN] / this->V;
        y[ControllerT::VA]            = Math::min(this->Kg * y[ControllerT::EFD], this->Vgmax);
        if (y[ControllerT::VB] <= ZERO<RealT> || !invertClamp(y[ControllerT::VA], this->Vrmin, this->Vrmax, y[ControllerT::XR]))
        {
          return 1;
        }
        y[ControllerT::XR] -= this->Kpr * (w[VREF_IN] + w[VS_IN] + w[VUEL_IN] - y[ControllerT::VC]);
        // Undo the overexcitation limit before the field regulator limits.
        const RealT field   = y[ControllerT::EFD] / y[ControllerT::VB];
        if (field > w[VOEL_IN] + INITIAL_STATE_TOLERANCE<RealT>)
        {
          return 1;
        }
        const RealT margin = std::max(w[VOEL_IN] - field, std::numeric_limits<RealT>::epsilon());
        const RealT vm     = field - std::log(-std::expm1(-Math::MU<RealT> * margin)) / Math::MU<RealT>;
        if (!invertClamp(vm, this->Vmmin, this->Vmmax, y[ControllerT::XM]))
        {
          return 1;
        }
        return 0;
      }

      /// Tag the differential states of `Esst4b`
      void tagDifferentiable(std::vector<bool>& tag) const
      {
        tag[ControllerT::VC] = true;
        tag[ControllerT::XR] = true;
        tag[ControllerT::VA] = true;
        tag[ControllerT::XM] = true;
      }

      /// Residuals of the controller, with the voltage and the current as space vectors in per unit of the ratings
      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, RealT, RealT, T* f) const
      {
        // Peak phase voltage and current of one per unit
        const RealT v_peak = std::sqrt(TWO<RealT> / THREE<RealT>) * V;
        const RealT i_peak = std::numbers::sqrt2_v<RealT> * S / (std::numbers::sqrt3_v<RealT> * V);

        const AlphaBeta<T> v = clarke(w + V_IN);
        const AlphaBeta<T> i = clarke(w + I_IN);

        const std::array<T, Utilities::enum_size<typename ControllerT::Inputs>()> u{w[VT_IN] / V, v.alpha / v_peak, v.beta / v_peak, i.alpha / i_peak, i.beta / i_peak, w[IFD_IN], w[VREF_IN], w[VS_IN], w[VUEL_IN], w[VOEL_IN]};
        ControllerT::internalResidual(y, yp, u.data(), f);
      }

    private:
      // Offsets of the bus voltage, then of the signal inputs in Esst4bSignalInputs order
      static constexpr IdxT V_IN    = 0;
      static constexpr IdxT VT_IN   = V_IN + PHASES;
      static constexpr IdxT I_IN    = VT_IN + NUM_INPUT_VARIABLES[static_cast<size_t>(SignalInputs::vt)];
      static constexpr IdxT IFD_IN  = I_IN + NUM_INPUT_VARIABLES[static_cast<size_t>(SignalInputs::i)];
      static constexpr IdxT VREF_IN = IFD_IN + NUM_INPUT_VARIABLES[static_cast<size_t>(SignalInputs::ifd)];
      static constexpr IdxT VS_IN   = VREF_IN + NUM_INPUT_VARIABLES[static_cast<size_t>(SignalInputs::vref)];
      static constexpr IdxT VUEL_IN = VS_IN + NUM_INPUT_VARIABLES[static_cast<size_t>(SignalInputs::vs)];
      static constexpr IdxT VOEL_IN = VUEL_IN + NUM_INPUT_VARIABLES[static_cast<size_t>(SignalInputs::vuel)];
    };

    /// IEEE type ST4B excitation system
    template <typename scalar_type, typename index_type>
    using Esst4b = Controller<Esst4bData, scalar_type, index_type>;
  } // namespace EMT
} // namespace GridKit
