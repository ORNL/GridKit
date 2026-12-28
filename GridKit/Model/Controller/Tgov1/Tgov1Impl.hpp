/**
 * @file Tgov1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @author Adam Birchfield (abirchfield@tamu.edu)
 * @author Wiktoria Zielinska (zielinskawa@ORNL.gov)
 * @brief Definition of the TGOV1 turbine-governor model.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Governor/Tgov1`.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <limits>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/Constants.hpp>
#include <GridKit/Model/Controller/Tgov1/Tgov1.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      template <typename real_type>
      template <ParameterData data_type>
      Tgov1<real_type>::Tgov1(const data_type& data)
      {
        using ParameterT = Tgov1Parameters;

        const ParameterReader reader(data, "Tgov1");

        Trate_ = reader.readReal(ParameterT::Trate).value_or(Trate_);
        R_     = reader.readReal(ParameterT::R).value_or(R_);
        Pvmin_ = reader.readReal(ParameterT::Pvmin).value_or(Pvmin_);
        Pvmax_ = reader.readReal(ParameterT::Pvmax).value_or(Pvmax_);
        T1_    = reader.readNonNegative(ParameterT::T1).value_or(T1_);
        T2_    = reader.readReal(ParameterT::T2).value_or(T2_);
        T3_    = reader.readNonNegative(ParameterT::T3).value_or(T3_);
        Dt_    = reader.readReal(ParameterT::Dt).value_or(Dt_);

        setDerivedParameters();
      }

      template <typename real_type>
      void Tgov1<real_type>::setDerivedParameters()
      {
        if (T1_ < TIME_CONSTANT_MINIMUM<RealT> || T3_ < TIME_CONSTANT_MINIMUM<RealT>)
        {
          static std::atomic<bool> warned{false};
          if (!warned.exchange(true))
          {
            Utilities::Logger::warning() << "Tgov1: T1 and T3 below " << TIME_CONSTANT_MINIMUM<RealT>
                                         << " s are raised to that floor\n";
          }
        }

        T1_ = std::max(T1_, TIME_CONSTANT_MINIMUM<RealT>);
        T3_ = std::max(T3_, TIME_CONSTANT_MINIMUM<RealT>);
      }

      template <typename real_type>
      ConfigurationChecks Tgov1<real_type>::verify() const
      {
        ConfigurationChecks checks("Tgov1");
        checks.check(Trate_ > ZERO<RealT>, "Trate must be positive");
        checks.check(R_ != ZERO<RealT>, "R must be nonzero");
        checks.check(Pvmin_ <= Pvmax_, "Pvmin must be less than or equal to Pvmax");
        return checks;
      }

      /**
       * @brief Initialize Tgov1 from the supplied operating point.
       * @param[out] y Internal variables in equation order.
       * @param[in] w Signal inputs in external variable order.
       * @param[in] pmech Mechanical power on the system base.
       * @param[in] va_system_base System power base in VA.
       * @pre The parameters have passed verification.
       * @return 0 on success, negative for an infeasible initial state.
       */
      template <typename real_type>
      int Tgov1<real_type>::initialize(RealT* y, const RealT* w, RealT pmech, RealT va_system_base) const
      {
        const RealT scale = va_system_base / (MEGA<RealT> * Trate_);

        const RealT pv              = scale * pmech + Dt_ * w[DELTAOMEGA];
        const RealT limit_tolerance = FOUR<RealT> * std::numeric_limits<RealT>::epsilon();
        if (pv < Pvmin_ - limit_tolerance || pv > Pvmax_ + limit_tolerance)
        {
          Utilities::Logger::error() << "Tgov1: initial valve position is outside [Pvmin, Pvmax]. "
                                        "Check initial dispatch and valve limits\n";
          return -1;
        }

        y[XTURB] = pv;
        y[PV]    = pv;
        y[PMECH] = pmech;

        return 0;
      }

      /**
       * @brief Evaluate the Tgov1 equations.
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
      [[gnu::always_inline]] inline int Tgov1<real_type>::evaluateInternalResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* f, RealT va_system_base) const
      {
        const RealT scale = va_system_base / (MEGA<RealT> * Trate_);

        const value_type xturb = y[XTURB];
        const value_type pv    = y[PV];
        const value_type omega = w[DELTAOMEGA];
        const value_type pref  = scale * w[PREF];

        f[XTURB] = -yp[XTURB] + (pv - xturb) / T3_;
        f[PV]    = -yp[PV] + Math::antiwindup(pv, -pv + (pref - omega) / R_, Pvmin_, Pvmax_) / T1_;
        f[PMECH] = -y[PMECH] + (Math::leadlag(pv, xturb, T2_, T3_) - Dt_ * omega) / scale;

        return 0;
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
