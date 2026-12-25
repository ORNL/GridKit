/**
 * @file GastPti.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT gas turbine governor.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Governor/GASTPTI`.
 */

#pragma once

#include <algorithm>
#include <array>
#include <vector>

#include <GridKit/Model/Controller/GastPti/GastPti.hpp>
#include <GridKit/Model/EMT/Component/Controller/Controller.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    using Model::Controller::GastPtiInputs;
    using Model::Controller::GastPtiInternalVariables;
    using Model::Controller::GastPtiParameters;

    /// Signal outputs of a `GastPti`
    enum class GastPtiSignalOutputs : size_t
    {
      pmech, ///< Mechanical power on the system base [p.u.]
    };

    /// Initial values of a `GastPti`
    enum class GastPtiInitialValues : size_t
    {
      omega, ///< Rotor speed
      pref,  ///< Load reference
      pmech, ///< Mechanical power
    };

    /// Type of the manifest of a `GastPti`
    using GastPtiManifest = ComponentManifest<GastPtiParameters, Utilities::EmptyEnum, GastPtiInputs, GastPtiSignalOutputs, GastPtiInternalVariables, GastPtiInitialValues>;

    /// Units, symbols and descriptions of a `GastPti`
    inline constexpr GastPtiManifest GASTPTI_MANIFEST{
        .class_name     = "GastPti",
        .description    = "Gas turbine governor",
        .parameters     = {{
            {GastPtiParameters::R, "p.u.", "R", "Permanent speed droop"},
            {GastPtiParameters::T1, "s", "T_1", "Fuel-valve time constant"},
            {GastPtiParameters::T2, "s", "T_2", "Fuel-flow time constant"},
            {GastPtiParameters::T3, "s", "T_3", "Exhaust-temperature time constant"},
            {GastPtiParameters::At, "p.u.", "A_T", "Ambient-temperature load limit"},
            {GastPtiParameters::Kt, "p.u.", "K_T", "Exhaust-temperature feedback gain"},
            {GastPtiParameters::Vmax, "p.u.", "V^{\\max}", "Upper valve response limit"},
            {GastPtiParameters::Vmin, "p.u.", "V^{\\min}", "Lower valve response limit"},
            {GastPtiParameters::Dturb, "p.u.", "D^\\mathrm{turb}", "Turbine damping coefficient"},
            {GastPtiParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine rating"},
        }},
        .buses          = {},
        .inputs         = {{
            {GastPtiInputs::omega, "Rotor speed on the system frequency base"},
            {GastPtiInputs::pref, "Load reference on the system base"},
        }},
        .outputs        = {{
            {GastPtiSignalOutputs::pmech, "Mechanical power on the system base"},
        }},
        .monitors       = {{
            {GastPtiInternalVariables::xvalve, "p.u.", "Fuel-valve state on the turbine rating"},
            {GastPtiInternalVariables::xflow, "p.u.", "Fuel-flow state on the turbine rating"},
            {GastPtiInternalVariables::xtemp, "p.u.", "Exhaust-temperature feedback state on the turbine rating"},
            {GastPtiInternalVariables::vload, "p.u.", "Speed and load fuel demand on the turbine rating"},
            {GastPtiInternalVariables::vtemp, "p.u.", "Temperature-limit demand on the turbine rating"},
            {GastPtiInternalVariables::vlv, "p.u.", "Smooth low-value selector output on the turbine rating"},
            {GastPtiInternalVariables::pmech, "p.u.", "Mechanical power on the system base"},
        }},
        .initial_values = {{
            {GastPtiInitialValues::omega, "p.u.", "Rotor speed on the system frequency base"},
            {GastPtiInitialValues::pref, "p.u.", "Load reference on the system base"},
            {GastPtiInitialValues::pmech, "p.u.", "Mechanical power on the system base"},
        }},
    };

    static_assert(GASTPTI_MANIFEST.complete());

    /// `GastPti` with the speed in per unit, and the load reference and the mechanical power on the system base
    template <typename RealT, typename IdxT>
    struct GastPtiData : Model::Controller::GastPti<RealT>
    {
      using ControllerT   = Model::Controller::GastPti<RealT>;
      using Buses         = Utilities::EmptyEnum;
      using SignalInputs  = GastPtiInputs;
      using SignalOutputs = GastPtiSignalOutputs;
      using InitialValues = GastPtiInitialValues;

      static constexpr const auto& MANIFEST = GASTPTI_MANIFEST;
      static constexpr std::array  SIGNAL_OUTPUTS{GastPtiInternalVariables::pmech};

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialScalars(values);
      }

      /// Recover the fuel states from the mechanical power
      int initialize(RealT* y, const RealT* w, RealT va_system_base, RealT) const
      {
        const RealT rating = MEGA<RealT> * this->Trate / va_system_base;
        const RealT speed  = w[ControllerT::OMEGA] - ONE<RealT>;
        const RealT flow   = y[ControllerT::PMECH] / rating + this->Dturb * speed;
        if (this->valve_on > ZERO<RealT> && (flow < this->Vmin - INITIAL_STATE_TOLERANCE<RealT> || flow > this->Vmax + INITIAL_STATE_TOLERANCE<RealT>) )
        {
          return 1;
        }
        y[ControllerT::XVALVE] = flow;
        y[ControllerT::XFLOW]  = flow;
        y[ControllerT::XTEMP]  = flow;
        y[ControllerT::VLOAD]  = w[ControllerT::PREF] / rating - speed / this->R;
        y[ControllerT::VTEMP]  = this->At + this->Kt * (this->At - flow);
        y[ControllerT::VLV]    = Math::min(y[ControllerT::VLOAD], y[ControllerT::VTEMP]);
        return 0;
      }

      /// Tag the differential states of `GastPti`
      void tagDifferentiable(std::vector<bool>& tag) const
      {
        tag[ControllerT::XVALVE] = true;
        tag[ControllerT::XFLOW]  = true;
        tag[ControllerT::XTEMP]  = true;
      }

      /// Residuals of the controller, with the speed as a deviation and the powers on the turbine rating
      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, RealT va_system_base, RealT, T* f) const
      {
        // Turbine rating in per unit of the system base
        const RealT rating = MEGA<RealT> * this->Trate / va_system_base;

        std::array<T, Utilities::enum_size<GastPtiInternalVariables>()> x;
        std::copy_n(y, x.size(), x.begin());
        x[ControllerT::PMECH] = y[ControllerT::PMECH] / rating;

        const std::array<T, Utilities::enum_size<GastPtiInputs>()> u{w[ControllerT::OMEGA] - ONE<RealT>, w[ControllerT::PREF] / rating};
        ControllerT::internalResidual(x.data(), yp, u.data(), f);
      }
    };

    /// Gas turbine governor
    template <typename scalar_type, typename index_type>
    using GastPti = Controller<GastPtiData, scalar_type, index_type>;
  } // namespace EMT
} // namespace GridKit
