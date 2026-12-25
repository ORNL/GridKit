/**
 * @file Ieeeg1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT IEEE type 1 steam turbine governor.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Governor/IEEEG1`.
 */

#pragma once

#include <algorithm>
#include <array>
#include <vector>

#include <GridKit/Model/Controller/Ieeeg1/Ieeeg1.hpp>
#include <GridKit/Model/EMT/Component/Controller/Controller.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    using Model::Controller::Ieeeg1Inputs;
    using Model::Controller::Ieeeg1InternalVariables;
    using Model::Controller::Ieeeg1Parameters;

    /// Signal outputs of an `Ieeeg1`
    enum class Ieeeg1SignalOutputs : size_t
    {
      pmech_hp, ///< High-pressure mechanical power on the system base [p.u.]
      pmech_lp, ///< Low-pressure mechanical power on the system base [p.u.]
    };

    /// Initial values of an `Ieeeg1`
    enum class Ieeeg1InitialValues : size_t
    {
      omega,    ///< Rotor speed
      pref,     ///< Load reference
      paux,     ///< Auxiliary reference
      pmech_hp, ///< High-pressure mechanical power
      pmech_lp, ///< Low-pressure mechanical power
    };

    /// Type of the manifest of an `Ieeeg1`
    using Ieeeg1Manifest = ComponentManifest<Ieeeg1Parameters, Utilities::EmptyEnum, Ieeeg1Inputs, Ieeeg1SignalOutputs, Ieeeg1InternalVariables, Ieeeg1InitialValues>;

    /// Units, symbols and descriptions of an `Ieeeg1`
    inline constexpr Ieeeg1Manifest IEEEG1_MANIFEST{
        .class_name     = "Ieeeg1",
        .description    = "IEEE type 1 steam turbine governor",
        .parameters     = {{
            {Ieeeg1Parameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine rating"},
            {Ieeeg1Parameters::K, "p.u.", "K", "Governor speed-control gain"},
            {Ieeeg1Parameters::T1, "s", "T_1", "Governor lead-lag denominator time constant"},
            {Ieeeg1Parameters::T2, "s", "T_2", "Governor lead-lag numerator time constant"},
            {Ieeeg1Parameters::T3, "s", "T_3", "Governor output servo time constant"},
            {Ieeeg1Parameters::Uo, "p.u./s", "U_\\mathrm{o}", "Maximum opening rate"},
            {Ieeeg1Parameters::Uc, "p.u./s", "U_\\mathrm{c}", "Maximum closing rate"},
            {Ieeeg1Parameters::Pmax, "p.u.", "P^{\\max}", "Maximum governor output"},
            {Ieeeg1Parameters::Pmin, "p.u.", "P^{\\min}", "Minimum governor output"},
            {Ieeeg1Parameters::T4, "s", "T_4", "Turbine bowl time constant"},
            {Ieeeg1Parameters::K1, "p.u.", "K_1", "High-pressure fraction from the turbine bowl"},
            {Ieeeg1Parameters::K2, "p.u.", "K_2", "Low-pressure fraction from the turbine bowl"},
            {Ieeeg1Parameters::T5, "s", "T_5", "Reheater time constant"},
            {Ieeeg1Parameters::K3, "p.u.", "K_3", "High-pressure fraction from the reheater"},
            {Ieeeg1Parameters::K4, "p.u.", "K_4", "Low-pressure fraction from the reheater"},
            {Ieeeg1Parameters::T6, "s", "T_6", "Crossover time constant"},
            {Ieeeg1Parameters::K5, "p.u.", "K_5", "High-pressure fraction from the crossover"},
            {Ieeeg1Parameters::K6, "p.u.", "K_6", "Low-pressure fraction from the crossover"},
            {Ieeeg1Parameters::T7, "s", "T_7", "Double-reheat time constant"},
            {Ieeeg1Parameters::K7, "p.u.", "K_7", "High-pressure fraction from the double reheat"},
            {Ieeeg1Parameters::K8, "p.u.", "K_8", "Low-pressure fraction from the double reheat"},
            {Ieeeg1Parameters::db1, "p.u.", "D_{\\omega}", "Type 1 speed deadband threshold"},
            {Ieeeg1Parameters::Eps, "p.u.", "\\epsilon", "Deadband hysteresis (unsupported)"},
            {Ieeeg1Parameters::db2, "p.u.", "D_{\\mathrm{gv}}", "Governor-output backlash (unsupported)"},
            {Ieeeg1Parameters::Gv1, "p.u.", "G_V^{(1)}", "Governor-output point 1 of the gain curve"},
            {Ieeeg1Parameters::Gv2, "p.u.", "G_V^{(2)}", "Governor-output point 2 of the gain curve"},
            {Ieeeg1Parameters::Gv3, "p.u.", "G_V^{(3)}", "Governor-output point 3 of the gain curve"},
            {Ieeeg1Parameters::Gv4, "p.u.", "G_V^{(4)}", "Governor-output point 4 of the gain curve"},
            {Ieeeg1Parameters::Gv5, "p.u.", "G_V^{(5)}", "Governor-output point 5 of the gain curve"},
            {Ieeeg1Parameters::Gv6, "p.u.", "G_V^{(6)}", "Governor-output point 6 of the gain curve"},
            {Ieeeg1Parameters::Pgv1, "p.u.", "P_{\\mathrm{GV}}^{(1)}", "Flow point 1 of the gain curve"},
            {Ieeeg1Parameters::Pgv2, "p.u.", "P_{\\mathrm{GV}}^{(2)}", "Flow point 2 of the gain curve"},
            {Ieeeg1Parameters::Pgv3, "p.u.", "P_{\\mathrm{GV}}^{(3)}", "Flow point 3 of the gain curve"},
            {Ieeeg1Parameters::Pgv4, "p.u.", "P_{\\mathrm{GV}}^{(4)}", "Flow point 4 of the gain curve"},
            {Ieeeg1Parameters::Pgv5, "p.u.", "P_{\\mathrm{GV}}^{(5)}", "Flow point 5 of the gain curve"},
            {Ieeeg1Parameters::Pgv6, "p.u.", "P_{\\mathrm{GV}}^{(6)}", "Flow point 6 of the gain curve"},
        }},
        .buses          = {},
        .inputs         = {{
            {Ieeeg1Inputs::omega, "Rotor speed on the system frequency base"},
            {Ieeeg1Inputs::pref, "Load reference on the system base"},
            {Ieeeg1Inputs::paux, "Auxiliary reference on the system base"},
        }},
        .outputs        = {{
            {Ieeeg1SignalOutputs::pmech_hp, "High-pressure mechanical power on the system base"},
            {Ieeeg1SignalOutputs::pmech_lp, "Low-pressure mechanical power on the system base"},
        }},
        .monitors       = {{
            {Ieeeg1InternalVariables::pgv, "p.u.", "Governor output on the turbine rating"},
            {Ieeeg1InternalVariables::xll, "p.u.", "Governor lead-lag state"},
            {Ieeeg1InternalVariables::x4, "p.u.", "Turbine bowl state on the turbine rating"},
            {Ieeeg1InternalVariables::x5, "p.u.", "Reheater state on the turbine rating"},
            {Ieeeg1InternalVariables::x6, "p.u.", "Crossover state on the turbine rating"},
            {Ieeeg1InternalVariables::x7, "p.u.", "Double-reheat state on the turbine rating"},
            {Ieeeg1InternalVariables::omegadb, "p.u.", "Deadbanded speed deviation"},
            {Ieeeg1InternalVariables::yomega, "p.u.", "Lead-lag speed signal"},
            {Ieeeg1InternalVariables::eg, "p.u.", "Governor command error on the turbine rating"},
            {Ieeeg1InternalVariables::rg, "p.u./s", "Rate-limited governor derivative target"},
            {Ieeeg1InternalVariables::pgvnl, "p.u.", "Gain curve output on the turbine rating"},
            {Ieeeg1InternalVariables::pmech_hp, "p.u.", "High-pressure mechanical power on the system base"},
            {Ieeeg1InternalVariables::pmech_lp, "p.u.", "Low-pressure mechanical power on the system base"},
        }},
        .initial_values = {{
            {Ieeeg1InitialValues::omega, "p.u.", "Rotor speed on the system frequency base"},
            {Ieeeg1InitialValues::pref, "p.u.", "Load reference on the system base"},
            {Ieeeg1InitialValues::paux, "p.u.", "Auxiliary reference on the system base"},
            {Ieeeg1InitialValues::pmech_hp, "p.u.", "High-pressure mechanical power on the system base"},
            {Ieeeg1InitialValues::pmech_lp, "p.u.", "Low-pressure mechanical power on the system base"},
        }},
    };

    static_assert(IEEEG1_MANIFEST.complete());

    /// `Ieeeg1` with the speed in per unit, and the references and the mechanical powers on the system base
    template <typename RealT, typename IdxT>
    struct Ieeeg1Data : Model::Controller::Ieeeg1<RealT>
    {
      using ControllerT   = Model::Controller::Ieeeg1<RealT>;
      using Buses         = Utilities::EmptyEnum;
      using SignalInputs  = Ieeeg1Inputs;
      using SignalOutputs = Ieeeg1SignalOutputs;
      using InitialValues = Ieeeg1InitialValues;

      static constexpr const auto& MANIFEST = IEEEG1_MANIFEST;
      static constexpr std::array  SIGNAL_OUTPUTS{Ieeeg1InternalVariables::pmech_hp, Ieeeg1InternalVariables::pmech_lp};

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialScalars(values);
      }

      /// Recover the governor output from the references, and the turbine states from the governor output
      int initialize(RealT* y, const RealT* w, RealT va_system_base, RealT) const
      {
        const RealT rating      = MEGA<RealT> * this->Trate / va_system_base;
        y[ControllerT::OMEGADB] = Math::deadband1(w[ControllerT::OMEGA] - ONE<RealT>, -this->db1, this->db1);
        y[ControllerT::XLL]     = this->K * y[ControllerT::OMEGADB];
        y[ControllerT::YOMEGA]  = y[ControllerT::XLL];
        RealT rate;
        if (!invertClamp(ZERO<RealT>, this->Uc, this->Uo, rate))
        {
          return 1;
        }
        y[ControllerT::EG]  = this->T3 * rate;
        y[ControllerT::PGV] = (w[ControllerT::PREF] + w[ControllerT::PAUX]) / rating - y[ControllerT::YOMEGA] - y[ControllerT::EG];
        if (y[ControllerT::PGV] < this->Pmin - INITIAL_STATE_TOLERANCE<RealT> || y[ControllerT::PGV] > this->Pmax + INITIAL_STATE_TOLERANCE<RealT>)
        {
          return 1;
        }
        y[ControllerT::PGVNL] = this->gainCurve(y[ControllerT::PGV]);
        y[ControllerT::X4]    = y[ControllerT::PGVNL];
        y[ControllerT::X5]    = y[ControllerT::PGVNL];
        y[ControllerT::X6]    = y[ControllerT::PGVNL];
        y[ControllerT::X7]    = y[ControllerT::PGVNL];
        return 0;
      }

      /// Tag the differential states of `Ieeeg1`
      void tagDifferentiable(std::vector<bool>& tag) const
      {
        tag[ControllerT::PGV] = true;
        tag[ControllerT::XLL] = true;
        tag[ControllerT::X4]  = true;
        tag[ControllerT::X5]  = true;
        tag[ControllerT::X6]  = true;
        tag[ControllerT::X7]  = true;
      }

      /// Residuals of the controller, with the speed as a deviation and the powers on the turbine rating
      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, RealT va_system_base, RealT, T* f) const
      {
        // Turbine rating in per unit of the system base
        const RealT rating = MEGA<RealT> * this->Trate / va_system_base;

        std::array<T, Utilities::enum_size<Ieeeg1InternalVariables>()> x;
        std::copy_n(y, x.size(), x.begin());
        x[ControllerT::PMECH_HP] = y[ControllerT::PMECH_HP] / rating;
        x[ControllerT::PMECH_LP] = y[ControllerT::PMECH_LP] / rating;

        const std::array<T, Utilities::enum_size<Ieeeg1Inputs>()> u{w[ControllerT::OMEGA] - ONE<RealT>, w[ControllerT::PREF] / rating, w[ControllerT::PAUX] / rating};
        ControllerT::internalResidual(x.data(), yp, u.data(), f);
      }
    };

    /// IEEE type 1 steam turbine governor
    template <typename scalar_type, typename index_type>
    using Ieeeg1 = Controller<Ieeeg1Data, scalar_type, index_type>;
  } // namespace EMT
} // namespace GridKit
