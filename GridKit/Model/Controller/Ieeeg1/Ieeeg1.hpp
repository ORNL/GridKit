/**
 * @file Ieeeg1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an IEEE type 1 steam turbine governor.
 */

#pragma once

#include <array>
#include <cstddef>
#include <tuple>

#include <GridKit/Constants.hpp>
#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/Parameter.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /// Parameters of an `Ieeeg1`
      enum class Ieeeg1Parameters : size_t
      {
        Trate, ///< \f$T^\mathrm{rate}\f$ Turbine rating [MW]
        K,     ///< \f$K\f$ Governor speed-control gain [p.u.]
        T1,    ///< \f$T_1\f$ Governor lead-lag denominator time constant [s]
        T2,    ///< \f$T_2\f$ Governor lead-lag numerator time constant [s]
        T3,    ///< \f$T_3\f$ Governor output servo time constant [s]
        Uo,    ///< \f$U_\mathrm{o}\f$ Maximum opening rate [p.u./s]
        Uc,    ///< \f$U_\mathrm{c}\f$ Maximum closing rate [p.u./s]
        Pmax,  ///< \f$P^{\max}\f$ Maximum governor output [p.u.]
        Pmin,  ///< \f$P^{\min}\f$ Minimum governor output [p.u.]
        T4,    ///< \f$T_4\f$ Turbine bowl time constant [s]
        K1,    ///< \f$K_1\f$ High-pressure fraction from the turbine bowl [p.u.]
        K2,    ///< \f$K_2\f$ Low-pressure fraction from the turbine bowl [p.u.]
        T5,    ///< \f$T_5\f$ Reheater time constant [s]
        K3,    ///< \f$K_3\f$ High-pressure fraction from the reheater [p.u.]
        K4,    ///< \f$K_4\f$ Low-pressure fraction from the reheater [p.u.]
        T6,    ///< \f$T_6\f$ Crossover time constant [s]
        K5,    ///< \f$K_5\f$ High-pressure fraction from the crossover [p.u.]
        K6,    ///< \f$K_6\f$ Low-pressure fraction from the crossover [p.u.]
        T7,    ///< \f$T_7\f$ Double-reheat time constant [s]
        K7,    ///< \f$K_7\f$ High-pressure fraction from the double reheat [p.u.]
        K8,    ///< \f$K_8\f$ Low-pressure fraction from the double reheat [p.u.]
        db1,   ///< \f$D_{\omega}\f$ Type 1 speed deadband threshold [p.u.]
        Eps,   ///< \f$\epsilon\f$ Deadband hysteresis, which is not supported [p.u.]
        db2,   ///< \f$D_{\mathrm{gv}}\f$ Governor-output backlash, which is not supported [p.u.]
        Gv1,   ///< \f$G_V^{(1)}\f$ Governor-output point 1 of the gain curve [p.u.]
        Gv2,   ///< \f$G_V^{(2)}\f$ Governor-output point 2 of the gain curve [p.u.]
        Gv3,   ///< \f$G_V^{(3)}\f$ Governor-output point 3 of the gain curve [p.u.]
        Gv4,   ///< \f$G_V^{(4)}\f$ Governor-output point 4 of the gain curve [p.u.]
        Gv5,   ///< \f$G_V^{(5)}\f$ Governor-output point 5 of the gain curve [p.u.]
        Gv6,   ///< \f$G_V^{(6)}\f$ Governor-output point 6 of the gain curve [p.u.]
        Pgv1,  ///< \f$P_{\mathrm{GV}}^{(1)}\f$ Flow point 1 of the gain curve [p.u.]
        Pgv2,  ///< \f$P_{\mathrm{GV}}^{(2)}\f$ Flow point 2 of the gain curve [p.u.]
        Pgv3,  ///< \f$P_{\mathrm{GV}}^{(3)}\f$ Flow point 3 of the gain curve [p.u.]
        Pgv4,  ///< \f$P_{\mathrm{GV}}^{(4)}\f$ Flow point 4 of the gain curve [p.u.]
        Pgv5,  ///< \f$P_{\mathrm{GV}}^{(5)}\f$ Flow point 5 of the gain curve [p.u.]
        Pgv6,  ///< \f$P_{\mathrm{GV}}^{(6)}\f$ Flow point 6 of the gain curve [p.u.]
      };

      /// Inputs of an `Ieeeg1`, each in per unit
      enum class Ieeeg1Inputs : size_t
      {
        omega, ///< \f$\omega\f$ Rotor speed deviation
        pref,  ///< \f$P_{\mathrm{ref}}\f$ Load reference on the turbine rating
        paux,  ///< \f$P_{\mathrm{aux}}\f$ Auxiliary reference on the turbine rating
      };

      /// Internal variables of an `Ieeeg1`, each in per unit
      enum class Ieeeg1InternalVariables : size_t
      {
        pgv,      ///< \f$P_{\mathrm{GV}}\f$ Governor output on the turbine rating
        xll,      ///< \f$x_{\mathrm{LL}}\f$ Governor lead-lag state
        x4,       ///< \f$x_4\f$ Turbine bowl state on the turbine rating
        x5,       ///< \f$x_5\f$ Reheater state on the turbine rating
        x6,       ///< \f$x_6\f$ Crossover state on the turbine rating
        x7,       ///< \f$x_7\f$ Double-reheat state on the turbine rating
        omegadb,  ///< \f$\omega_{\mathrm{db}}\f$ Deadbanded speed deviation
        yomega,   ///< \f$y_{\omega}\f$ Lead-lag speed signal
        eg,       ///< \f$e_G\f$ Governor command error on the turbine rating
        rg,       ///< \f$r_G\f$ Rate-limited governor derivative target [p.u./s]
        pgvnl,    ///< \f$P_{\mathrm{GV}}^{\mathrm{nl}}\f$ Gain curve output on the turbine rating
        pmech_hp, ///< \f$P_\mathrm{m}^{\mathrm{HP}}\f$ High-pressure mechanical power on the turbine rating
        pmech_lp, ///< \f$P_\mathrm{m}^{\mathrm{LP}}\f$ Low-pressure mechanical power on the turbine rating
      };

      /// IEEE type 1 steam turbine governor on the turbine rating
      template <typename RealT>
      struct Ieeeg1
      {
        using Parameters        = Ieeeg1Parameters;
        using Inputs            = Ieeeg1Inputs;
        using InternalVariables = Ieeeg1InternalVariables;

        RealT Trate{ZERO<RealT>};
        RealT K{20.0};
        RealT T1{ZERO<RealT>};
        RealT T2{ZERO<RealT>};
        RealT T3{0.1};
        RealT Uo{0.1};
        RealT Uc{-0.1};
        RealT Pmax{ONE<RealT>};
        RealT Pmin{ZERO<RealT>};
        RealT T4{0.3};
        RealT K1{0.2};
        RealT K2{ZERO<RealT>};
        RealT T5{5.0};
        RealT K3{0.3};
        RealT K4{ZERO<RealT>};
        RealT T6{0.5};
        RealT K5{0.5};
        RealT K6{ZERO<RealT>};
        RealT T7{0.5};
        RealT K7{ZERO<RealT>};
        RealT K8{ZERO<RealT>};
        RealT db1{ZERO<RealT>};
        RealT Eps{ZERO<RealT>};
        RealT db2{ZERO<RealT>};
        RealT Gv1{ZERO<RealT>};
        RealT Gv2{ZERO<RealT>};
        RealT Gv3{ZERO<RealT>};
        RealT Gv4{ZERO<RealT>};
        RealT Gv5{ZERO<RealT>};
        RealT Gv6{ZERO<RealT>};
        RealT Pgv1{ZERO<RealT>};
        RealT Pgv2{ZERO<RealT>};
        RealT Pgv3{ZERO<RealT>};
        RealT Pgv4{ZERO<RealT>};
        RealT Pgv5{ZERO<RealT>};
        RealT Pgv6{ZERO<RealT>};

        static constexpr std::tuple PARAMETERS{Parameter{Parameters::Trate, &Ieeeg1::Trate},
                                               Parameter{Parameters::K, &Ieeeg1::K},
                                               Parameter{Parameters::T1, &Ieeeg1::T1},
                                               Parameter{Parameters::T2, &Ieeeg1::T2},
                                               Parameter{Parameters::T3, &Ieeeg1::T3},
                                               Parameter{Parameters::Uo, &Ieeeg1::Uo},
                                               Parameter{Parameters::Uc, &Ieeeg1::Uc},
                                               Parameter{Parameters::Pmax, &Ieeeg1::Pmax},
                                               Parameter{Parameters::Pmin, &Ieeeg1::Pmin},
                                               Parameter{Parameters::T4, &Ieeeg1::T4},
                                               Parameter{Parameters::K1, &Ieeeg1::K1},
                                               Parameter{Parameters::K2, &Ieeeg1::K2},
                                               Parameter{Parameters::T5, &Ieeeg1::T5},
                                               Parameter{Parameters::K3, &Ieeeg1::K3},
                                               Parameter{Parameters::K4, &Ieeeg1::K4},
                                               Parameter{Parameters::T6, &Ieeeg1::T6},
                                               Parameter{Parameters::K5, &Ieeeg1::K5},
                                               Parameter{Parameters::K6, &Ieeeg1::K6},
                                               Parameter{Parameters::T7, &Ieeeg1::T7},
                                               Parameter{Parameters::K7, &Ieeeg1::K7},
                                               Parameter{Parameters::K8, &Ieeeg1::K8},
                                               Parameter{Parameters::db1, &Ieeeg1::db1},
                                               Parameter{Parameters::Eps, &Ieeeg1::Eps},
                                               Parameter{Parameters::db2, &Ieeeg1::db2},
                                               Parameter{Parameters::Gv1, &Ieeeg1::Gv1},
                                               Parameter{Parameters::Gv2, &Ieeeg1::Gv2},
                                               Parameter{Parameters::Gv3, &Ieeeg1::Gv3},
                                               Parameter{Parameters::Gv4, &Ieeeg1::Gv4},
                                               Parameter{Parameters::Gv5, &Ieeeg1::Gv5},
                                               Parameter{Parameters::Gv6, &Ieeeg1::Gv6},
                                               Parameter{Parameters::Pgv1, &Ieeeg1::Pgv1},
                                               Parameter{Parameters::Pgv2, &Ieeeg1::Pgv2},
                                               Parameter{Parameters::Pgv3, &Ieeeg1::Pgv3},
                                               Parameter{Parameters::Pgv4, &Ieeeg1::Pgv4},
                                               Parameter{Parameters::Pgv5, &Ieeeg1::Pgv5},
                                               Parameter{Parameters::Pgv6, &Ieeeg1::Pgv6}};

        static constexpr RealT  TIME_CONSTANT_MINIMUM{1.0e-3}; ///< Floor of `T1`, `T3`, `T4`, `T5`, `T6` and `T7` [s]
        static constexpr size_t CURVE_POINTS{6};

        std::array<RealT, CURVE_POINTS>     Gv{};                      ///< Governor-output points of the gain curve
        std::array<RealT, CURVE_POINTS>     Pgv{};                     ///< Flow points of the gain curve
        std::array<RealT, CURVE_POINTS - 1> slope{};                   ///< Slopes of the segments of the gain curve
        RealT                               curve_on{ZERO<RealT>};     ///< One with the gain curve
        RealT                               leadlag_gain{ZERO<RealT>}; ///< Lead over lag time constant of the speed lead-lag

        void setDerivedParameters();

        void verify(ConfigurationChecks& checks) const;

        template <typename T>
        [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* u, T* f) const;

      protected:
        // Indices of the internal variables, in Ieeeg1InternalVariables order
        enum : size_t
        {
          PGV      = static_cast<size_t>(InternalVariables::pgv),
          XLL      = static_cast<size_t>(InternalVariables::xll),
          X4       = static_cast<size_t>(InternalVariables::x4),
          X5       = static_cast<size_t>(InternalVariables::x5),
          X6       = static_cast<size_t>(InternalVariables::x6),
          X7       = static_cast<size_t>(InternalVariables::x7),
          OMEGADB  = static_cast<size_t>(InternalVariables::omegadb),
          YOMEGA   = static_cast<size_t>(InternalVariables::yomega),
          EG       = static_cast<size_t>(InternalVariables::eg),
          RG       = static_cast<size_t>(InternalVariables::rg),
          PGVNL    = static_cast<size_t>(InternalVariables::pgvnl),
          PMECH_HP = static_cast<size_t>(InternalVariables::pmech_hp),
          PMECH_LP = static_cast<size_t>(InternalVariables::pmech_lp),
        };

        // Indices of the inputs, in Ieeeg1Inputs order
        enum : size_t
        {
          OMEGA = static_cast<size_t>(Inputs::omega),
          PREF  = static_cast<size_t>(Inputs::pref),
          PAUX  = static_cast<size_t>(Inputs::paux),
        };

        template <typename T>
        [[gnu::always_inline]] T gainCurve(T pgv) const;
      };
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
