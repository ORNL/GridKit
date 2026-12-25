/**
 * @file Hygov.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT hydro turbine governor.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Governor/HYGOV`.
 */

#pragma once

#include <algorithm>
#include <array>
#include <vector>

#include <GridKit/Model/Controller/Hygov/Hygov.hpp>
#include <GridKit/Model/EMT/Component/Controller/Controller.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    using Model::Controller::HygovInputs;
    using Model::Controller::HygovInternalVariables;
    using Model::Controller::HygovParameters;

    /// Signal outputs of a `Hygov`
    enum class HygovSignalOutputs : size_t
    {
      pmech, ///< Mechanical power on the system base [p.u.]
    };

    /// Initial values of a `Hygov`
    enum class HygovInitialValues : size_t
    {
      omega, ///< Rotor speed
      pref,  ///< Load reference
      paux,  ///< Auxiliary reference
      pmech, ///< Mechanical power
    };

    /// Type of the manifest of a `Hygov`
    using HygovManifest = ComponentManifest<HygovParameters, Utilities::EmptyEnum, HygovInputs, HygovSignalOutputs, HygovInternalVariables, HygovInitialValues>;

    /// Units, symbols and descriptions of a `Hygov`
    inline constexpr HygovManifest HYGOV_MANIFEST{
        .class_name     = "Hygov",
        .description    = "Hydro turbine governor",
        .parameters     = {{
            {HygovParameters::Rperm, "p.u.", "R_{\\mathrm{perm}}", "Permanent droop"},
            {HygovParameters::Rtemp, "p.u.", "R_{\\mathrm{temp}}", "Temporary droop"},
            {HygovParameters::Tr, "s", "T_\\mathrm{r}", "Temporary-droop reset time constant"},
            {HygovParameters::Tf, "s", "T_\\mathrm{f}", "Governor error filter time constant"},
            {HygovParameters::Tg, "s", "T_\\mathrm{g}", "Gate servo time constant"},
            {HygovParameters::Velm, "p.u./s", "V_{\\mathrm{elm}}", "Maximum desired-gate velocity magnitude"},
            {HygovParameters::Gmax, "p.u.", "G^{\\max}", "Upper gate limit"},
            {HygovParameters::Gmin, "p.u.", "G^{\\min}", "Lower gate limit"},
            {HygovParameters::Tw, "s", "T_\\mathrm{w}", "Water inertia time constant"},
            {HygovParameters::At, "p.u.", "A_\\mathrm{t}", "Turbine gain"},
            {HygovParameters::Dturb, "p.u.", "D_{\\mathrm{turb}}", "Turbine damping coefficient"},
            {HygovParameters::Qnl, "p.u.", "q_{\\mathrm{NL}}", "No-load flow at nominal head"},
            {HygovParameters::Tn, "s", "T_\\mathrm{n}", "Speed lead-lag numerator time constant"},
            {HygovParameters::Tnp, "s", "T_{\\mathrm{np}}", "Speed lead-lag denominator time constant"},
            {HygovParameters::db1, "p.u.", "D_{\\omega}", "Type 1 speed deadband threshold"},
            {HygovParameters::db2, "p.u.", "D_2", "Mechanical backlash (unsupported)"},
            {HygovParameters::Hdam, "p.u.", "H_{\\mathrm{dam}}", "Dam head"},
            {HygovParameters::Gv0, "p.u.", "G_V^{(0)}", "Gate point 0 of the gain curve"},
            {HygovParameters::Gv1, "p.u.", "G_V^{(1)}", "Gate point 1 of the gain curve"},
            {HygovParameters::Gv2, "p.u.", "G_V^{(2)}", "Gate point 2 of the gain curve"},
            {HygovParameters::Gv3, "p.u.", "G_V^{(3)}", "Gate point 3 of the gain curve"},
            {HygovParameters::Gv4, "p.u.", "G_V^{(4)}", "Gate point 4 of the gain curve"},
            {HygovParameters::Gv5, "p.u.", "G_V^{(5)}", "Gate point 5 of the gain curve"},
            {HygovParameters::Pgv0, "p.u.", "P_{\\mathrm{GV}}^{(0)}", "Power point 0 of the gain curve"},
            {HygovParameters::Pgv1, "p.u.", "P_{\\mathrm{GV}}^{(1)}", "Power point 1 of the gain curve"},
            {HygovParameters::Pgv2, "p.u.", "P_{\\mathrm{GV}}^{(2)}", "Power point 2 of the gain curve"},
            {HygovParameters::Pgv3, "p.u.", "P_{\\mathrm{GV}}^{(3)}", "Power point 3 of the gain curve"},
            {HygovParameters::Pgv4, "p.u.", "P_{\\mathrm{GV}}^{(4)}", "Power point 4 of the gain curve"},
            {HygovParameters::Pgv5, "p.u.", "P_{\\mathrm{GV}}^{(5)}", "Power point 5 of the gain curve"},
            {HygovParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine rating"},
        }},
        .buses          = {},
        .inputs         = {{
            {HygovInputs::omega, "Rotor speed on the system frequency base"},
            {HygovInputs::pref, "Load reference on the system base"},
            {HygovInputs::paux, "Auxiliary reference on the system base"},
        }},
        .outputs        = {{
            {HygovSignalOutputs::pmech, "Mechanical power on the system base"},
        }},
        .monitors       = {{
            {HygovInternalVariables::xn, "p.u.", "Speed lead-lag denominator state"},
            {HygovInternalVariables::xf, "p.u.", "Governor error filter output on the turbine rating"},
            {HygovInternalVariables::c, "p.u.", "Desired-gate position on the turbine rating"},
            {HygovInternalVariables::g, "p.u.", "Gate position on the turbine rating"},
            {HygovInternalVariables::q, "p.u.", "Turbine flow on the turbine rating"},
            {HygovInternalVariables::omegadb, "p.u.", "Deadbanded speed deviation"},
            {HygovInternalVariables::ef, "p.u.", "Governor error on the turbine rating"},
            {HygovInternalVariables::fc, "p.u./s", "Desired-gate derivative target"},
            {HygovInternalVariables::rc, "p.u./s", "Rate-limited desired-gate derivative target"},
            {HygovInternalVariables::pgv, "p.u.", "Gate-to-power curve output on the turbine rating"},
            {HygovInternalVariables::h, "p.u.", "Turbine head on the turbine rating"},
            {HygovInternalVariables::pmech, "p.u.", "Mechanical power on the system base"},
        }},
        .initial_values = {{
            {HygovInitialValues::omega, "p.u.", "Rotor speed on the system frequency base"},
            {HygovInitialValues::pref, "p.u.", "Load reference on the system base"},
            {HygovInitialValues::paux, "p.u.", "Auxiliary reference on the system base"},
            {HygovInitialValues::pmech, "p.u.", "Mechanical power on the system base"},
        }},
    };

    static_assert(HYGOV_MANIFEST.complete());

    /// `Hygov` with the speed in per unit, and the references and the mechanical power on the system base
    template <typename RealT, typename IdxT>
    struct HygovData : Model::Controller::Hygov<RealT>
    {
      using ControllerT   = Model::Controller::Hygov<RealT>;
      using Buses         = Utilities::EmptyEnum;
      using SignalInputs  = HygovInputs;
      using SignalOutputs = HygovSignalOutputs;
      using InitialValues = HygovInitialValues;

      static constexpr const auto& MANIFEST = HYGOV_MANIFEST;
      static constexpr std::array  SIGNAL_OUTPUTS{HygovInternalVariables::pmech};

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialScalars(values);
      }

      /// Recover the gate from the references, or from the mechanical power with zero permanent droop
      int initialize(RealT* y, const RealT* w, RealT va_system_base, RealT) const
      {
        const RealT rating    = MEGA<RealT> * this->Trate / va_system_base;
        const RealT speed     = w[ControllerT::OMEGA] - ONE<RealT>;
        const RealT error     = Math::deadband1(speed, -this->db1, this->db1);
        const RealT reference = (w[ControllerT::PREF] + w[ControllerT::PAUX]) / rating;
        const RealT head      = this->Hdam;
        RealT       gate;
        if (this->Rperm != ZERO<RealT>)
        {
          gate = (reference - error) / this->Rperm;
        }
        else
        {
          // With zero permanent droop the turbine power determines the gate.
          const auto power = [&](RealT position)
          {
            const RealT flow = std::sqrt(head) * this->gatePower(position);
            return this->At * head * (flow - this->Qnl) - this->Dturb * speed * position;
          };
          const RealT target = y[ControllerT::PMECH] / rating;
          RealT       lower  = this->Gmin;
          RealT       upper  = this->Gmax;
          const bool  below  = power(lower) < target;
          if (power(lower) == target)
          {
            upper = lower;
          }
          // Damping can reverse the slope of the power curve.
          for (RealT point : this->Gv)
          {
            if (point > lower && point < upper)
            {
              if ((power(point) < target) != below)
              {
                upper = point;
                break;
              }
              lower = point;
            }
          }
          for (int step = 0; step < std::numeric_limits<RealT>::digits; ++step)
          {
            const RealT position = HALF<RealT> * (lower + upper);
            if ((power(position) < target) == below)
            {
              lower = position;
            }
            else
            {
              upper = position;
            }
          }
          gate = HALF<RealT> * (lower + upper);
        }
        if (gate < this->Gmin - INITIAL_STATE_TOLERANCE<RealT> || gate > this->Gmax + INITIAL_STATE_TOLERANCE<RealT>)
        {
          return 1;
        }
        y[ControllerT::OMEGADB] = error;
        y[ControllerT::XN]      = error;
        y[ControllerT::G]       = gate;
        y[ControllerT::C]       = gate;
        y[ControllerT::H]       = head;
        y[ControllerT::PGV]     = this->gatePower(gate);
        y[ControllerT::Q]       = std::sqrt(head) * y[ControllerT::PGV];
        return 0;
      }

      /// Tag the differential states of `Hygov`
      void tagDifferentiable(std::vector<bool>& tag) const
      {
        tag[ControllerT::XN] = true;
        tag[ControllerT::XF] = true;
        tag[ControllerT::C]  = true;
        tag[ControllerT::G]  = true;
        tag[ControllerT::Q]  = true;
      }

      /// Residuals of the controller, with the speed as a deviation and the powers on the turbine rating
      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, RealT va_system_base, RealT, T* f) const
      {
        // Turbine rating in per unit of the system base
        const RealT rating = MEGA<RealT> * this->Trate / va_system_base;

        std::array<T, Utilities::enum_size<HygovInternalVariables>()> x;
        std::copy_n(y, x.size(), x.begin());
        x[ControllerT::PMECH] = y[ControllerT::PMECH] / rating;

        const std::array<T, Utilities::enum_size<HygovInputs>()> u{w[ControllerT::OMEGA] - ONE<RealT>, w[ControllerT::PREF] / rating, w[ControllerT::PAUX] / rating};
        ControllerT::internalResidual(x.data(), yp, u.data(), f);
      }
    };

    /// Hydro turbine governor
    template <typename scalar_type, typename index_type>
    using Hygov = Controller<HygovData, scalar_type, index_type>;
  } // namespace EMT
} // namespace GridKit
