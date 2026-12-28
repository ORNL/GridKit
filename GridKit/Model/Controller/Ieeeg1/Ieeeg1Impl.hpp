/**
 * @file Ieeeg1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the IEEEG1 turbine-governor model.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/Constants.hpp>
#include <GridKit/Model/Controller/Ieeeg1/Ieeeg1.hpp>
#include <GridKit/Model/Controller/Initialization.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      template <typename real_type>
      template <ParameterData data_type>
      Ieeeg1<real_type>::Ieeeg1(const data_type& data)
      {
        using ParameterT = Ieeeg1Parameters;

        const ParameterReader reader(data, "Ieeeg1");

        Trate_  = reader.readReal(ParameterT::Trate).value_or(Trate_);
        K_      = reader.readReal(ParameterT::K).value_or(K_);
        T1_     = reader.readNonNegative(ParameterT::T1).value_or(T1_);
        T2_     = reader.readReal(ParameterT::T2).value_or(T2_);
        T3_     = reader.readNonNegative(ParameterT::T3).value_or(T3_);
        Uo_     = reader.readReal(ParameterT::Uo).value_or(Uo_);
        Uc_     = reader.readReal(ParameterT::Uc).value_or(Uc_);
        Pmax_   = reader.readReal(ParameterT::Pmax).value_or(Pmax_);
        Pmin_   = reader.readReal(ParameterT::Pmin).value_or(Pmin_);
        T4_     = reader.readNonNegative(ParameterT::T4).value_or(T4_);
        K1_     = reader.readReal(ParameterT::K1).value_or(K1_);
        K2_     = reader.readReal(ParameterT::K2).value_or(K2_);
        T5_     = reader.readNonNegative(ParameterT::T5).value_or(T5_);
        K3_     = reader.readReal(ParameterT::K3).value_or(K3_);
        K4_     = reader.readReal(ParameterT::K4).value_or(K4_);
        T6_     = reader.readNonNegative(ParameterT::T6).value_or(T6_);
        K5_     = reader.readReal(ParameterT::K5).value_or(K5_);
        K6_     = reader.readReal(ParameterT::K6).value_or(K6_);
        T7_     = reader.readNonNegative(ParameterT::T7).value_or(T7_);
        K7_     = reader.readReal(ParameterT::K7).value_or(K7_);
        K8_     = reader.readReal(ParameterT::K8).value_or(K8_);
        db1_    = reader.readReal(ParameterT::db1).value_or(db1_);
        Eps_    = reader.readReal(ParameterT::Eps).value_or(Eps_);
        db2_    = reader.readReal(ParameterT::db2).value_or(db2_);
        Gv_[0]  = reader.readReal(ParameterT::Gv1).value_or(Gv_[0]);
        Gv_[1]  = reader.readReal(ParameterT::Gv2).value_or(Gv_[1]);
        Gv_[2]  = reader.readReal(ParameterT::Gv3).value_or(Gv_[2]);
        Gv_[3]  = reader.readReal(ParameterT::Gv4).value_or(Gv_[3]);
        Gv_[4]  = reader.readReal(ParameterT::Gv5).value_or(Gv_[4]);
        Gv_[5]  = reader.readReal(ParameterT::Gv6).value_or(Gv_[5]);
        Pgv_[0] = reader.readReal(ParameterT::Pgv1).value_or(Pgv_[0]);
        Pgv_[1] = reader.readReal(ParameterT::Pgv2).value_or(Pgv_[1]);
        Pgv_[2] = reader.readReal(ParameterT::Pgv3).value_or(Pgv_[2]);
        Pgv_[3] = reader.readReal(ParameterT::Pgv4).value_or(Pgv_[3]);
        Pgv_[4] = reader.readReal(ParameterT::Pgv5).value_or(Pgv_[4]);
        Pgv_[5] = reader.readReal(ParameterT::Pgv6).value_or(Pgv_[5]);

        setDerivedParameters();
      }

      template <typename real_type>
      void Ieeeg1<real_type>::setDerivedParameters()
      {
        if (T1_ < TIME_CONSTANT_MINIMUM<RealT> || T3_ < TIME_CONSTANT_MINIMUM<RealT> || T4_ < TIME_CONSTANT_MINIMUM<RealT> || T5_ < TIME_CONSTANT_MINIMUM<RealT> || T6_ < TIME_CONSTANT_MINIMUM<RealT> || T7_ < TIME_CONSTANT_MINIMUM<RealT>)
        {
          static std::atomic<bool> warned{false};
          if (!warned.exchange(true))
          {
            Utilities::Logger::warning() << "Ieeeg1: T1, T3, T4, T5, T6 and T7 below " << TIME_CONSTANT_MINIMUM<RealT>
                                         << " s are raised to that floor\n";
          }
        }

        T1_ = std::max(T1_, TIME_CONSTANT_MINIMUM<RealT>);
        T3_ = std::max(T3_, TIME_CONSTANT_MINIMUM<RealT>);
        T4_ = std::max(T4_, TIME_CONSTANT_MINIMUM<RealT>);
        T5_ = std::max(T5_, TIME_CONSTANT_MINIMUM<RealT>);
        T6_ = std::max(T6_, TIME_CONSTANT_MINIMUM<RealT>);
        T7_ = std::max(T7_, TIME_CONSTANT_MINIMUM<RealT>);

        // All points at zero mean that no curve is given. The points then only keep the segments finite
        const auto nonzero = [](RealT value)
        { return value != ZERO<RealT>; };
        curve_on_ = ONE<RealT>;
        if (std::ranges::none_of(Gv_, nonzero) && std::ranges::none_of(Pgv_, nonzero))
        {
          curve_on_ = ZERO<RealT>;
          Gv_       = {0.0, 0.2, 0.4, 0.6, 0.8, 1.0};
          Pgv_      = Gv_;
        }
      }

      template <typename real_type>
      ConfigurationChecks Ieeeg1<real_type>::verify() const
      {
        ConfigurationChecks checks("Ieeeg1");
        checks.check(Trate_ > ZERO<RealT>, "Trate must be positive");
        checks.check(T2_ >= ZERO<RealT>, "T2 must be non-negative");
        checks.check(Uc_ < ZERO<RealT> && ZERO<RealT> < Uo_, "Uc must be negative and Uo positive");
        checks.check(Pmin_ <= Pmax_, "Pmin must be less than or equal to Pmax");
        checks.check(db1_ >= ZERO<RealT>, "db1 must be non-negative");
        checks.check(Eps_ == ZERO<RealT>, "Eps must be zero, since hysteresis is not supported");
        checks.check(db2_ == ZERO<RealT>, "db2 must be zero, since backlash is not supported");
        for (size_t i = 1; i < Gv_.size(); ++i)
        {
          checks.check(Gv_[i - 1] < Gv_[i], "Gv points must be strictly increasing");
          checks.check(Pgv_[i - 1] <= Pgv_[i], "Pgv points must be non-decreasing");
        }
        checks.check(Pgv_.front() >= ZERO<RealT>, "Pgv points must be non-negative");
        return checks;
      }

      template <typename real_type>
      template <typename value_type>
      [[gnu::always_inline]] inline value_type Ieeeg1<real_type>::turbineFlow(value_type pgv) const
      {
        value_type flow = Pgv_[0];
#ifdef __clang__
#pragma clang loop unroll(full)
#endif
        for (size_t i = 1; i < Gv_.size(); ++i)
        {
          flow += Math::linseg(pgv, Gv_[i - 1], Gv_[i], Pgv_[i] - Pgv_[i - 1]);
        }
        return curve_on_ * flow + (ONE<RealT> - curve_on_) * pgv;
      }

      /**
       * @brief Initialize Ieeeg1 from the supplied operating point.
       * @param[out] y Internal variables in equation order.
       * @param[in] w Signal inputs in external variable order.
       * @param[in] pmech_hp High-pressure power on the system base.
       * @param[in] pmech_lp Low-pressure power on the system base.
       * @param[in] va_system_base System power base in VA.
       * @pre The parameters have passed verification.
       * @return 0 on success, negative for an infeasible initial state.
       */
      template <typename real_type>
      int Ieeeg1<real_type>::initialize(RealT* y, const RealT* w, RealT pmech_hp, RealT pmech_lp, RealT va_system_base) const
      {
        const RealT scale = va_system_base / (MEGA<RealT> * Trate_);

        // The limited rate of the governor output is zero
        const RealT eg = T3_ * inverseClamp(ZERO<RealT>, Uc_, Uo_);

        const RealT omegadb         = Math::deadband1(w[OMEGA], -db1_, db1_);
        const RealT pgv             = scale * (w[PREF] + w[PAUX]) - K_ * omegadb - eg;
        const RealT limit_tolerance = FOUR<RealT> * std::numeric_limits<RealT>::epsilon();
        if (pgv < Pmin_ - limit_tolerance || pgv > Pmax_ + limit_tolerance)
        {
          Utilities::Logger::error() << "Ieeeg1: initial governor output is outside [Pmin, Pmax]. "
                                        "Check initial dispatch and valve limits\n";
          return -1;
        }

        const RealT pgvnl = turbineFlow(pgv);

        y[PGV]      = pgv;
        y[XLL]      = K_ * omegadb;
        y[X4]       = pgvnl;
        y[X5]       = pgvnl;
        y[X6]       = pgvnl;
        y[X7]       = pgvnl;
        y[OMEGADB]  = omegadb;
        y[YOMEGA]   = K_ * omegadb;
        y[EG]       = eg;
        y[RG]       = ZERO<RealT>;
        y[PGVNL]    = pgvnl;
        y[PMECH_HP] = pmech_hp;
        y[PMECH_LP] = pmech_lp;

        return 0;
      }

      /**
       * @brief Evaluate the Ieeeg1 equations.
       * @tparam value_type Scalar used to evaluate the residual.
       * @param[in] y Internal variables in equation order.
       * @param[in] yp Time derivatives of the internal variables.
       * @param[in] w Signal inputs in external variable order.
       * @param[out] f Residuals in internal variable order.
       * @param[in] va_system_base System power base in VA.
       * @return 0 on success.
       */
      template <typename real_type>
      template <typename value_type>
      [[gnu::always_inline]] inline int Ieeeg1<real_type>::evaluateInternalResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* f, RealT va_system_base) const
      {
        const RealT scale = va_system_base / (MEGA<RealT> * Trate_);

        const value_type pgv     = y[PGV];
        const value_type xll     = y[XLL];
        const value_type x4      = y[X4];
        const value_type x5      = y[X5];
        const value_type x6      = y[X6];
        const value_type x7      = y[X7];
        const value_type omegadb = y[OMEGADB];
        const value_type yomega  = y[YOMEGA];
        const value_type eg      = y[EG];
        const value_type rg      = y[RG];
        const value_type pgvnl   = y[PGVNL];
        const value_type omega   = w[OMEGA];
        const value_type pref    = scale * w[PREF];
        const value_type paux    = scale * w[PAUX];

        f[PGV]      = -yp[PGV] + Math::antiwindup(pgv, rg, Pmin_, Pmax_);
        f[XLL]      = -yp[XLL] + (K_ * omegadb - xll) / T1_;
        f[X4]       = -yp[X4] + (pgvnl - x4) / T4_;
        f[X5]       = -yp[X5] + (x4 - x5) / T5_;
        f[X6]       = -yp[X6] + (x5 - x6) / T6_;
        f[X7]       = -yp[X7] + (x6 - x7) / T7_;
        f[OMEGADB]  = -omegadb + Math::deadband1(omega, -db1_, db1_);
        f[YOMEGA]   = -yomega + Math::leadlag(K_ * omegadb, xll, T2_, T1_);
        f[EG]       = -eg + pref + paux - yomega - pgv;
        f[RG]       = -rg + Math::clamp(eg / T3_, Uc_, Uo_);
        f[PGVNL]    = -pgvnl + turbineFlow(pgv);
        f[PMECH_HP] = -y[PMECH_HP] + (K1_ * x4 + K3_ * x5 + K5_ * x6 + K7_ * x7) / scale;
        f[PMECH_LP] = -y[PMECH_LP] + (K2_ * x4 + K4_ * x5 + K6_ * x6 + K8_ * x7) / scale;

        return 0;
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
