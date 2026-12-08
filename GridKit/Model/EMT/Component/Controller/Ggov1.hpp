/**
 * @file Ggov1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT general purpose turbine governor.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Governor/GGOV1`.
 */

#pragma once

#include <algorithm>
#include <array>
#include <string_view>
#include <vector>

#include <GridKit/Model/Controller/Ggov1/Ggov1.hpp>
#include <GridKit/Model/EMT/Component/Controller/Controller.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    using Model::Controller::Ggov1Inputs;
    using Model::Controller::Ggov1InternalVariables;
    using Model::Controller::Ggov1Parameters;

    /// Type of the manifest of a `Ggov1`
    using Ggov1Manifest = ComponentManifest<Ggov1Parameters, Utilities::EmptyEnum, Ggov1Inputs, Utilities::EmptyEnum, Ggov1InternalVariables>;

    /// Units, symbols and descriptions of a `Ggov1`
    inline constexpr Ggov1Manifest GGOV1_MANIFEST{
        .class_name  = "Ggov1",
        .description = "General purpose turbine governor",
        .parameters  = {{
            {Ggov1Parameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine rating"},
            {Ggov1Parameters::Rselect, "-", "\\mathrm{Rselect}", "Droop feedback selector"},
            {Ggov1Parameters::Flag, "-", "s_\\omega", "Fuel flow proportional to speed"},
            {Ggov1Parameters::R, "p.u.", "R", "Permanent droop"},
            {Ggov1Parameters::Tpelec, "s", "T_\\mathrm{pelec}", "Electrical power measurement time constant"},
            {Ggov1Parameters::Maxerr, "p.u.", "e^{\\max}", "Maximum governor error"},
            {Ggov1Parameters::Minerr, "p.u.", "e^{\\min}", "Minimum governor error"},
            {Ggov1Parameters::Kpgov, "p.u.", "K_\\mathrm{pgov}", "Governor proportional gain"},
            {Ggov1Parameters::Kigov, "p.u./s", "K_\\mathrm{igov}", "Governor integral gain"},
            {Ggov1Parameters::Kdgov, "p.u.", "K_\\mathrm{dgov}", "Governor derivative gain"},
            {Ggov1Parameters::Tdgov, "s", "T_\\mathrm{dgov}", "Governor derivative time constant"},
            {Ggov1Parameters::Vmax, "p.u.", "V^{\\max}", "Maximum fuel command"},
            {Ggov1Parameters::Vmin, "p.u.", "V^{\\min}", "Minimum fuel command"},
            {Ggov1Parameters::Tact, "s", "T_\\mathrm{act}", "Actuator time constant"},
            {Ggov1Parameters::Kturb, "p.u.", "K_\\mathrm{turb}", "Turbine gain"},
            {Ggov1Parameters::Wfnl, "p.u.", "W_\\mathrm{fnl}", "No-load fuel flow"},
            {Ggov1Parameters::Tb, "s", "T_B", "Turbine lag time constant"},
            {Ggov1Parameters::Tc, "s", "T_C", "Turbine lead time constant"},
            {Ggov1Parameters::Teng, "s", "T_\\mathrm{eng}", "Engine transport delay (unsupported)"},
            {Ggov1Parameters::Tfload, "s", "T_\\mathrm{fload}", "Load limiter time constant"},
            {Ggov1Parameters::Kpload, "p.u.", "K_\\mathrm{pload}", "Load limiter proportional gain"},
            {Ggov1Parameters::Kiload, "p.u./s", "K_\\mathrm{iload}", "Load limiter integral gain"},
            {Ggov1Parameters::Ldref, "p.u.", "L_\\mathrm{dref}", "Load limiter reference"},
            {Ggov1Parameters::Dm, "p.u.", "D_\\mathrm{m}", "Speed sensitivity coefficient"},
            {Ggov1Parameters::Ropen, "p.u./s", "R_\\mathrm{open}", "Maximum valve opening rate"},
            {Ggov1Parameters::Rclose, "p.u./s", "R_\\mathrm{close}", "Maximum valve closing rate"},
            {Ggov1Parameters::Kimw, "p.u./s", "K_\\mathrm{imw}", "Supervisory load controller integral gain"},
            {Ggov1Parameters::Aset, "p.u./s", "A_\\mathrm{set}", "Acceleration limiter setpoint"},
            {Ggov1Parameters::Ka, "p.u.", "K_A", "Acceleration limiter gain"},
            {Ggov1Parameters::Ta, "s", "T_A", "Acceleration limiter time constant"},
            {Ggov1Parameters::Db, "p.u.", "D_\\mathrm{b}", "Speed governor deadband"},
            {Ggov1Parameters::Tsa, "s", "T_\\mathrm{sa}", "Temperature detection lead time constant"},
            {Ggov1Parameters::Tsb, "s", "T_\\mathrm{sb}", "Temperature detection lag time constant"},
        }},
        .buses       = {},
        .inputs      = {{
            {Ggov1Inputs::omega, "Rotor speed on the system frequency base"},
            {Ggov1Inputs::p, "Electrical power [W]"},
            {Ggov1Inputs::pref, "Load reference on the system base"},
            {Ggov1Inputs::paux, "Auxiliary reference on the system base"},
            {Ggov1Inputs::pmwset, "Supervisory power reference on the system base"},
        }},
        .outputs     = {},
        .variables   = {{
            {Ggov1InternalVariables::pmeas, "p.u.", "Measured electrical power"},
            {Ggov1InternalVariables::xd, "p.u.", "Governor derivative state"},
            {Ggov1InternalVariables::xi, "p.u.", "Governor integral state"},
            {Ggov1InternalVariables::xact, "p.u.", "Valve stroke"},
            {Ggov1InternalVariables::xturb, "p.u.", "Turbine lead-lag state"},
            {Ggov1InternalVariables::xtemp, "p.u.", "Temperature detection lead-lag state"},
            {Ggov1InternalVariables::xload, "p.u.", "Load limiter lag state"},
            {Ggov1InternalVariables::xldint, "p.u.", "Load limiter integral state"},
            {Ggov1InternalVariables::xmw, "p.u.", "Supervisory load control state"},
            {Ggov1InternalVariables::xacc, "p.u.", "Acceleration limiter speed lag state"},
            {Ggov1InternalVariables::xfsr, "p.u.", "Fuel command after the acceleration limiter"},
            {Ggov1InternalVariables::eg, "p.u.", "Limited governor error"},
            {Ggov1InternalVariables::fsrn, "p.u.", "Governor fuel request"},
            {Ggov1InternalVariables::fsrt, "p.u.", "Load limiter fuel request"},
            {Ggov1InternalVariables::fsrd, "p.u.", "Limited lesser of the governor and load limiter requests"},
            {Ggov1InternalVariables::fsr, "p.u.", "Fuel command"},
            {Ggov1InternalVariables::pmech, "p.u.", "Mechanical power on the system base"},
        }},
    };

    static_assert(GGOV1_MANIFEST.complete());

    /// `Ggov1` with the speed in per unit, the electrical power in watts, and the references and the mechanical power on the system base
    template <typename RealT, typename IdxT>
    struct Ggov1Data : Model::Controller::Ggov1<RealT>
    {
      using ControllerT = Model::Controller::Ggov1<RealT>;

      static constexpr std::string_view CLASS_NAME = GGOV1_MANIFEST.class_name;

      /// Tag the differential states of `Ggov1`
      void tagDifferentiable(std::vector<bool>& tag) const
      {
        tag[ControllerT::PMEAS]  = true;
        tag[ControllerT::XD]     = true;
        tag[ControllerT::XI]     = true;
        tag[ControllerT::XACT]   = true;
        tag[ControllerT::XTURB]  = true;
        tag[ControllerT::XTEMP]  = true;
        tag[ControllerT::XLOAD]  = true;
        tag[ControllerT::XLDINT] = true;
        tag[ControllerT::XMW]    = true;
        tag[ControllerT::XACC]   = true;
        tag[ControllerT::XFSR]   = true;
      }

      /// Residuals of the controller, with the speed as a deviation and the powers on the turbine rating
      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, RealT va_system_base, RealT, T* f) const
      {
        // Turbine rating in watts and in per unit of the system base
        const RealT watts  = MEGA<RealT> * this->Trate;
        const RealT rating = watts / va_system_base;

        std::array<T, Utilities::enum_size<Ggov1InternalVariables>()> x;
        std::copy_n(y, x.size(), x.begin());
        x[ControllerT::PMECH] = y[ControllerT::PMECH] / rating;

        const std::array<T, Utilities::enum_size<Ggov1Inputs>()> u{w[ControllerT::OMEGA] - ONE<RealT>, w[ControllerT::P] / watts, w[ControllerT::PREF] / rating, w[ControllerT::PAUX] / rating, w[ControllerT::PMWSET] / rating};
        ControllerT::internalResidual(x.data(), yp, u.data(), f);
      }
    };

    /// General purpose turbine governor
    template <typename scalar_type, typename index_type>
    using Ggov1 = Controller<Ggov1Data, scalar_type, index_type>;
  } // namespace EMT
} // namespace GridKit
