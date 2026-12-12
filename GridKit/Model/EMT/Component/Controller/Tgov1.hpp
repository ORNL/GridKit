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
#include <string_view>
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

    /// Type of the manifest of a `Tgov1`
    using Tgov1Manifest = ComponentManifest<Tgov1Parameters, Utilities::EmptyEnum, Tgov1Inputs, Utilities::EmptyEnum, Tgov1InternalVariables>;

    /// Units, symbols and descriptions of a `Tgov1`
    inline constexpr Tgov1Manifest TGOV1_MANIFEST{
        .class_name  = "Tgov1",
        .description = "Steam turbine governor",
        .parameters  = {{
            {Tgov1Parameters::Trate, "MW", "T_{\\mathrm{rate}}", "Turbine rating"},
            {Tgov1Parameters::R, "p.u.", "R", "Permanent droop"},
            {Tgov1Parameters::Pvmin, "p.u.", "P_\\mathrm{v}^{\\min}", "Minimum valve position"},
            {Tgov1Parameters::Pvmax, "p.u.", "P_\\mathrm{v}^{\\max}", "Maximum valve position"},
            {Tgov1Parameters::T1, "s", "T_1", "Steam-bowl time constant"},
            {Tgov1Parameters::T2, "s", "T_2", "Turbine numerator time constant"},
            {Tgov1Parameters::T3, "s", "T_3", "Reheater time constant"},
            {Tgov1Parameters::Dt, "p.u.", "D_\\mathrm{t}", "Turbine damping coefficient"},
        }},
        .buses       = {},
        .inputs      = {{
            {Tgov1Inputs::omega, "Rotor speed on the system frequency base"},
            {Tgov1Inputs::pref, "Load reference on the system base"},
        }},
        .outputs     = {},
        .variables   = {{
            {Tgov1InternalVariables::ptx, "p.u.", "Turbine-block output on the turbine rating"},
            {Tgov1InternalVariables::pv, "p.u.", "Valve position on the turbine rating"},
            {Tgov1InternalVariables::pm, "p.u.", "Mechanical power on the system base"},
        }},
    };

    static_assert(TGOV1_MANIFEST.complete());

    /// `Tgov1` with the speed in per unit, and the load reference and the mechanical power on the system base
    template <typename RealT, typename IdxT>
    struct Tgov1Data : Model::Controller::Tgov1<RealT>
    {
      using ControllerT = Model::Controller::Tgov1<RealT>;

      static constexpr std::string_view CLASS_NAME = TGOV1_MANIFEST.class_name;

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
