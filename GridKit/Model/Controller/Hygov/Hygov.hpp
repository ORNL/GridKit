/**
 * @file Hygov.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of a hydro turbine governor.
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
      /// Parameters of a `Hygov`
      enum class HygovParameters : size_t
      {
        Rperm, ///< \f$R_{\mathrm{perm}}\f$ Permanent droop [p.u.]
        Rtemp, ///< \f$R_{\mathrm{temp}}\f$ Temporary droop [p.u.]
        Tr,    ///< \f$T_\mathrm{r}\f$ Temporary-droop reset time constant [s]
        Tf,    ///< \f$T_\mathrm{f}\f$ Governor error filter time constant [s]
        Tg,    ///< \f$T_\mathrm{g}\f$ Gate servo time constant [s]
        Velm,  ///< \f$V_{\mathrm{elm}}\f$ Maximum desired-gate velocity magnitude [p.u./s]
        Gmax,  ///< \f$G^{\max}\f$ Upper gate limit [p.u.]
        Gmin,  ///< \f$G^{\min}\f$ Lower gate limit [p.u.]
        Tw,    ///< \f$T_\mathrm{w}\f$ Water inertia time constant [s]
        At,    ///< \f$A_\mathrm{t}\f$ Turbine gain [p.u.]
        Dturb, ///< \f$D_{\mathrm{turb}}\f$ Turbine damping coefficient [p.u.]
        Qnl,   ///< \f$q_{\mathrm{NL}}\f$ No-load flow at nominal head [p.u.]
        Tn,    ///< \f$T_\mathrm{n}\f$ Speed lead-lag numerator time constant [s]
        Tnp,   ///< \f$T_{\mathrm{np}}\f$ Speed lead-lag denominator time constant [s]
        db1,   ///< \f$D_{\omega}\f$ Type 1 speed deadband threshold [p.u.]
        db2,   ///< \f$D_2\f$ Mechanical backlash, which is not supported [p.u.]
        Hdam,  ///< \f$H_{\mathrm{dam}}\f$ Dam head [p.u.]
        Gv0,   ///< \f$G_V^{(0)}\f$ Gate point 0 of the gain curve [p.u.]
        Gv1,   ///< \f$G_V^{(1)}\f$ Gate point 1 of the gain curve [p.u.]
        Gv2,   ///< \f$G_V^{(2)}\f$ Gate point 2 of the gain curve [p.u.]
        Gv3,   ///< \f$G_V^{(3)}\f$ Gate point 3 of the gain curve [p.u.]
        Gv4,   ///< \f$G_V^{(4)}\f$ Gate point 4 of the gain curve [p.u.]
        Gv5,   ///< \f$G_V^{(5)}\f$ Gate point 5 of the gain curve [p.u.]
        Pgv0,  ///< \f$P_{\mathrm{GV}}^{(0)}\f$ Power point 0 of the gain curve [p.u.]
        Pgv1,  ///< \f$P_{\mathrm{GV}}^{(1)}\f$ Power point 1 of the gain curve [p.u.]
        Pgv2,  ///< \f$P_{\mathrm{GV}}^{(2)}\f$ Power point 2 of the gain curve [p.u.]
        Pgv3,  ///< \f$P_{\mathrm{GV}}^{(3)}\f$ Power point 3 of the gain curve [p.u.]
        Pgv4,  ///< \f$P_{\mathrm{GV}}^{(4)}\f$ Power point 4 of the gain curve [p.u.]
        Pgv5,  ///< \f$P_{\mathrm{GV}}^{(5)}\f$ Power point 5 of the gain curve [p.u.]
        Trate, ///< \f$T^\mathrm{rate}\f$ Turbine rating [MW]
      };

      /// Inputs of a `Hygov`, each in per unit
      enum class HygovInputs : size_t
      {
        omega, ///< \f$\omega\f$ Rotor speed deviation
        pref,  ///< \f$P^\mathrm{ref}\f$ Load reference on the turbine rating
        paux,  ///< \f$P^\mathrm{aux}\f$ Auxiliary reference on the turbine rating
      };

      /// Internal variables of a `Hygov`, each in per unit
      enum class HygovInternalVariables : size_t
      {
        xn,      ///< \f$x_n\f$ Speed lead-lag denominator state
        xf,      ///< \f$x_f\f$ Governor error filter output on the turbine rating
        c,       ///< \f$c\f$ Desired-gate position on the turbine rating
        g,       ///< \f$g\f$ Gate position on the turbine rating
        q,       ///< \f$q\f$ Turbine flow on the turbine rating
        omegadb, ///< \f$\omega_{\mathrm{db}}\f$ Deadbanded speed deviation
        ef,      ///< \f$e_f\f$ Governor error on the turbine rating
        fc,      ///< \f$f_c\f$ Desired-gate derivative target
        rc,      ///< \f$r_c\f$ Rate-limited desired-gate derivative target
        pgv,     ///< \f$P_{\mathrm{GV}}\f$ Gate-to-power curve output on the turbine rating
        h,       ///< \f$H\f$ Turbine head on the turbine rating
        pmech,   ///< \f$P_{\mathrm{m}}\f$ Mechanical power on the turbine rating
      };

      /// Hydro turbine governor on the turbine rating
      template <typename RealT>
      struct Hygov
      {
        using Parameters        = HygovParameters;
        using Inputs            = HygovInputs;
        using InternalVariables = HygovInternalVariables;

        RealT Rperm{0.04};
        RealT Rtemp{0.3};
        RealT Tr{5.0};
        RealT Tf{0.05};
        RealT Tg{0.5};
        RealT Velm{0.2};
        RealT Gmax{ONE<RealT>};
        RealT Gmin{ZERO<RealT>};
        RealT Tw{ONE<RealT>};
        RealT At{1.2};
        RealT Dturb{0.5};
        RealT Qnl{0.05};
        RealT Tn{ZERO<RealT>};
        RealT Tnp{ZERO<RealT>};
        RealT db1{ZERO<RealT>};
        RealT db2{ZERO<RealT>};
        RealT Hdam{ONE<RealT>};
        RealT Gv0{ZERO<RealT>};
        RealT Gv1{ZERO<RealT>};
        RealT Gv2{ZERO<RealT>};
        RealT Gv3{ZERO<RealT>};
        RealT Gv4{ZERO<RealT>};
        RealT Gv5{ZERO<RealT>};
        RealT Pgv0{ZERO<RealT>};
        RealT Pgv1{ZERO<RealT>};
        RealT Pgv2{ZERO<RealT>};
        RealT Pgv3{ZERO<RealT>};
        RealT Pgv4{ZERO<RealT>};
        RealT Pgv5{ZERO<RealT>};
        RealT Trate{ZERO<RealT>};

        static constexpr std::tuple PARAMETERS{Parameter{Parameters::Rperm, &Hygov::Rperm},
                                               Parameter{Parameters::Rtemp, &Hygov::Rtemp},
                                               Parameter{Parameters::Tr, &Hygov::Tr},
                                               Parameter{Parameters::Tf, &Hygov::Tf},
                                               Parameter{Parameters::Tg, &Hygov::Tg},
                                               Parameter{Parameters::Velm, &Hygov::Velm},
                                               Parameter{Parameters::Gmax, &Hygov::Gmax},
                                               Parameter{Parameters::Gmin, &Hygov::Gmin},
                                               Parameter{Parameters::Tw, &Hygov::Tw},
                                               Parameter{Parameters::At, &Hygov::At},
                                               Parameter{Parameters::Dturb, &Hygov::Dturb},
                                               Parameter{Parameters::Qnl, &Hygov::Qnl},
                                               Parameter{Parameters::Tn, &Hygov::Tn},
                                               Parameter{Parameters::Tnp, &Hygov::Tnp},
                                               Parameter{Parameters::db1, &Hygov::db1},
                                               Parameter{Parameters::db2, &Hygov::db2},
                                               Parameter{Parameters::Hdam, &Hygov::Hdam},
                                               Parameter{Parameters::Gv0, &Hygov::Gv0},
                                               Parameter{Parameters::Gv1, &Hygov::Gv1},
                                               Parameter{Parameters::Gv2, &Hygov::Gv2},
                                               Parameter{Parameters::Gv3, &Hygov::Gv3},
                                               Parameter{Parameters::Gv4, &Hygov::Gv4},
                                               Parameter{Parameters::Gv5, &Hygov::Gv5},
                                               Parameter{Parameters::Pgv0, &Hygov::Pgv0},
                                               Parameter{Parameters::Pgv1, &Hygov::Pgv1},
                                               Parameter{Parameters::Pgv2, &Hygov::Pgv2},
                                               Parameter{Parameters::Pgv3, &Hygov::Pgv3},
                                               Parameter{Parameters::Pgv4, &Hygov::Pgv4},
                                               Parameter{Parameters::Pgv5, &Hygov::Pgv5},
                                               Parameter{Parameters::Trate, &Hygov::Trate}};

        static constexpr RealT                           TIME_CONSTANT_MINIMUM{1.0e-3}; ///< Floor of `Tr`, `Tf`, `Tg`, `Tw` and `Tnp` [s]
        static constexpr size_t                          CURVE_POINTS{6};
        static constexpr std::array<RealT, CURVE_POINTS> DEFAULT_CURVE{0.0, 0.2, 0.4, 0.6, 0.8, 1.0};

        std::array<RealT, CURVE_POINTS> Gv{};                      ///< Gate points of the gain curve
        std::array<RealT, CURVE_POINTS> Pgv{};                     ///< Power points of the gain curve
        RealT                           leadlag_gain{ZERO<RealT>}; ///< Lead over lag time constant of the speed lead-lag

        void setDerivedParameters();

        void verify(ConfigurationChecks& checks) const;

        template <typename T>
        [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* u, T* f) const;

      protected:
        // Indices of the internal variables, in HygovInternalVariables order
        enum : size_t
        {
          XN      = static_cast<size_t>(InternalVariables::xn),
          XF      = static_cast<size_t>(InternalVariables::xf),
          C       = static_cast<size_t>(InternalVariables::c),
          G       = static_cast<size_t>(InternalVariables::g),
          Q       = static_cast<size_t>(InternalVariables::q),
          OMEGADB = static_cast<size_t>(InternalVariables::omegadb),
          EF      = static_cast<size_t>(InternalVariables::ef),
          FC      = static_cast<size_t>(InternalVariables::fc),
          RC      = static_cast<size_t>(InternalVariables::rc),
          PGV     = static_cast<size_t>(InternalVariables::pgv),
          H       = static_cast<size_t>(InternalVariables::h),
          PMECH   = static_cast<size_t>(InternalVariables::pmech),
        };

        // Indices of the inputs, in HygovInputs order
        enum : size_t
        {
          OMEGA = static_cast<size_t>(Inputs::omega),
          PREF  = static_cast<size_t>(Inputs::pref),
          PAUX  = static_cast<size_t>(Inputs::paux),
        };

        template <typename T>
        [[gnu::always_inline]] T gatePower(T gate) const;
      };
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
