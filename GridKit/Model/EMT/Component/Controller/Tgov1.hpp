/**
 * @file Tgov1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT steam turbine governor.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Governor/Tgov1`.
 */

#pragma once

#include <algorithm>
#include <array>
#include <vector>

#include <GridKit/Model/Controller/Tgov1/Tgov1.hpp>
#include <GridKit/Model/EMT/Component/Controller/Controller.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    using Model::Controller::Tgov1Inputs;
    using Model::Controller::Tgov1InternalVariables;
    using Model::Controller::Tgov1Parameters;

    /// Signal outputs of a `Tgov1`
    enum class Tgov1SignalOutputs : size_t
    {
      pm, ///< Mechanical power on the system base [p.u.]
    };

    /// Initial values of a `Tgov1`
    enum class Tgov1InitialValues : size_t
    {
      omega, ///< Rotor speed
      pref,  ///< Load reference
      pm,    ///< Mechanical power
    };

    /// Type of the manifest of a `Tgov1`
    using Tgov1Manifest = ComponentManifest<Tgov1Parameters, Utilities::EmptyEnum, Tgov1Inputs, Tgov1SignalOutputs, Tgov1InternalVariables, Tgov1InitialValues>;

    /// Units, symbols and descriptions of a `Tgov1`
    inline constexpr Tgov1Manifest TGOV1_MANIFEST{
        .class_name     = "Tgov1",
        .description    = "Steam turbine governor",
        .parameters     = {{
            {Tgov1Parameters::Trate, "MW", "T_{\\mathrm{rate}}", "Turbine rating"},
            {Tgov1Parameters::R, "p.u.", "R", "Permanent droop"},
            {Tgov1Parameters::Pvmin, "p.u.", "P_\\mathrm{v}^{\\min}", "Minimum valve position"},
            {Tgov1Parameters::Pvmax, "p.u.", "P_\\mathrm{v}^{\\max}", "Maximum valve position"},
            {Tgov1Parameters::T1, "s", "T_1", "Steam-bowl time constant"},
            {Tgov1Parameters::T2, "s", "T_2", "Turbine numerator time constant"},
            {Tgov1Parameters::T3, "s", "T_3", "Reheater time constant"},
            {Tgov1Parameters::Dt, "p.u.", "D_\\mathrm{t}", "Turbine damping coefficient"},
        }},
        .buses          = {},
        .inputs         = {{
            {Tgov1Inputs::omega, "Rotor speed on the system frequency base"},
            {Tgov1Inputs::pref, "Load reference on the system base"},
        }},
        .outputs        = {{
            {Tgov1SignalOutputs::pm, "Mechanical power on the system base"},
        }},
        .monitors       = {{
            {Tgov1InternalVariables::ptx, "p.u.", "Turbine-block output on the turbine rating"},
            {Tgov1InternalVariables::pv, "p.u.", "Valve position on the turbine rating"},
            {Tgov1InternalVariables::pm, "p.u.", "Mechanical power on the system base"},
        }},
        .initial_values = {{
            {Tgov1InitialValues::omega, "p.u.", "Rotor speed on the system frequency base"},
            {Tgov1InitialValues::pref, "p.u.", "Load reference on the system base"},
            {Tgov1InitialValues::pm, "p.u.", "Mechanical power on the system base"},
        }},
    };

    static_assert(TGOV1_MANIFEST.complete());

    /// `Tgov1` with the speed in per unit, and the load reference and the mechanical power on the system base
    template <typename RealT, typename IdxT>
    struct Tgov1Data : Model::Controller::Tgov1<RealT>
    {
      using ControllerT   = Model::Controller::Tgov1<RealT>;
      using Buses         = Utilities::EmptyEnum;
      using SignalInputs  = Tgov1Inputs;
      using SignalOutputs = Tgov1SignalOutputs;
      using InitialValues = Tgov1InitialValues;

      static constexpr const auto& MANIFEST = TGOV1_MANIFEST;
      static constexpr std::array  SIGNAL_OUTPUTS{Tgov1InternalVariables::pm};

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialScalars(values);
      }

      /// Recover the turbine states from the mechanical power
      int initialize(RealT* y, const RealT* w, RealT va_system_base, RealT) const
      {
        const RealT rating = MEGA<RealT> * this->Trate / va_system_base;
        const RealT speed  = w[ControllerT::OMEGA] - ONE<RealT>;
        const RealT pv     = y[ControllerT::PM] / rating + this->Dt * speed;
        if (pv < this->Pvmin - INITIAL_STATE_TOLERANCE<RealT> || pv > this->Pvmax + INITIAL_STATE_TOLERANCE<RealT>)
        {
          return 1;
        }
        y[ControllerT::PV]  = pv;
        y[ControllerT::PTX] = pv;
        return 0;
      }

      /// Tag the differential states of `Tgov1`
      void tagDifferentiable(std::vector<bool>& tag) const
      {
        tag[ControllerT::PTX] = true;
        tag[ControllerT::PV]  = true;
      }

      /// Residuals of the controller, with the speed as a deviation and the powers on the turbine rating
      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, RealT va_system_base, RealT, T* f) const
      {
        // Turbine rating in per unit of the system base
        const RealT rating = MEGA<RealT> * this->Trate / va_system_base;

        std::array<T, Utilities::enum_size<Tgov1InternalVariables>()> x;
        std::copy_n(y, x.size(), x.begin());
        x[ControllerT::PM] = y[ControllerT::PM] / rating;

        const std::array<T, Utilities::enum_size<Tgov1Inputs>()> u{w[ControllerT::OMEGA] - ONE<RealT>, w[ControllerT::PREF] / rating};
        ControllerT::internalResidual(x.data(), yp, u.data(), f);
      }
    };

    /// Steam turbine governor
    template <typename scalar_type, typename index_type>
    using Tgov1 = Controller<Tgov1Data, scalar_type, index_type>;
  } // namespace EMT
} // namespace GridKit
