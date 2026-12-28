/**
 * @file Exst1PtiImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EXST1-PTI exciter model.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <algorithm>
#include <atomic>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/Constants.hpp>
#include <GridKit/Model/Controller/Exst1Pti/Exst1Pti.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      template <typename real_type>
      template <ParameterData data_type>
      Exst1Pti<real_type>::Exst1Pti(const data_type& data)
      {
        using ParameterT = Exst1PtiParameters;

        const ParameterReader reader(data, "Exst1Pti");

        Tr_    = reader.readNonNegative(ParameterT::Tr).value_or(Tr_);
        Vimax_ = reader.readReal(ParameterT::Vimax).value_or(Vimax_);
        Vimin_ = reader.readReal(ParameterT::Vimin).value_or(Vimin_);
        Tc_    = reader.readReal(ParameterT::Tc).value_or(Tc_);
        Tb_    = reader.readNonNegative(ParameterT::Tb).value_or(Tb_);
        Ka_    = reader.readReal(ParameterT::Ka).value_or(Ka_);
        Ta_    = reader.readNonNegative(ParameterT::Ta).value_or(Ta_);
        Vrmax_ = reader.readReal(ParameterT::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(ParameterT::Vrmin).value_or(Vrmin_);
        Kc_    = reader.readReal(ParameterT::Kc).value_or(Kc_);
        Kf_    = reader.readReal(ParameterT::Kf).value_or(Kf_);
        Tf_    = reader.readNonNegative(ParameterT::Tf).value_or(Tf_);

        setDerivedParameters();
      }

      template <typename real_type>
      void Exst1Pti<real_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM<RealT> || Tb_ < TIME_CONSTANT_MINIMUM<RealT> || Ta_ < TIME_CONSTANT_MINIMUM<RealT> || Tf_ < TIME_CONSTANT_MINIMUM<RealT>)
        {
          static std::atomic<bool> warned{false};
          if (!warned.exchange(true))
          {
            Utilities::Logger::warning() << "Exst1Pti: Tr, Tb, Ta and Tf below " << TIME_CONSTANT_MINIMUM<RealT>
                                         << " s are raised to that floor\n";
          }
        }

        Tr_ = std::max(Tr_, TIME_CONSTANT_MINIMUM<RealT>);
        Tb_ = std::max(Tb_, TIME_CONSTANT_MINIMUM<RealT>);
        Ta_ = std::max(Ta_, TIME_CONSTANT_MINIMUM<RealT>);
        Tf_ = std::max(Tf_, TIME_CONSTANT_MINIMUM<RealT>);
      }

      template <typename real_type>
      ConfigurationChecks Exst1Pti<real_type>::verify() const
      {
        ConfigurationChecks checks("Exst1Pti");
        checks.check(Vimin_ <= Vimax_, "Vimin must be less than or equal to Vimax");
        checks.check(Tc_ >= ZERO<RealT>, "Tc must be non-negative");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin_ <= Vrmax_, "Vrmin must be less than or equal to Vrmax");
        checks.check(Kc_ >= ZERO<RealT> && Kf_ >= ZERO<RealT>, "Kc and Kf must be non-negative");
        return checks;
      }

      /**
       * @brief Initialize Exst1Pti from the supplied operating point.
       * @param[out] y Internal variables in equation order.
       * @param[in] w Signal inputs in external variable order.
       * @param[in] efd Field voltage on the exciter base.
       * @pre The parameters have passed verification.
       * @return 0 on success, negative for an infeasible initial state.
       */
      template <typename real_type>
      int Exst1Pti<real_type>::initialize(RealT* y, const RealT* w, RealT efd) const
      {
        const RealT vi = Math::clamp(w[VREF] + w[VS] + w[VUEL] + w[VOEL] - w[EC], Vimin_, Vimax_);

        y[VC]  = w[EC];
        y[XLL] = vi;
        y[VA]  = Ka_ * vi;
        y[XF]  = Ka_ * vi;
        y[VI]  = vi;
        y[EFD] = efd;

        return 0;
      }

      /**
       * @brief Evaluate the Exst1Pti equations.
       * @tparam value_type Scalar used to evaluate the residual.
       * @param[in] y Internal variables in equation order.
       * @param[in] yp Time derivatives of the internal variables.
       * @param[in] w Signal inputs in external variable order.
       * @param[out] f Residuals in internal variable order.
       * @return 0 on success.
       */
      template <typename real_type>
      template <typename value_type>
      [[gnu::always_inline]] inline int Exst1Pti<real_type>::evaluateInternalResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* f) const
      {
        const value_type vc   = y[VC];
        const value_type xll  = y[XLL];
        const value_type va   = y[VA];
        const value_type xf   = y[XF];
        const value_type vi   = y[VI];
        const value_type ec   = w[EC];
        const value_type vref = w[VREF];
        const value_type vs   = w[VS];
        const value_type vuel = w[VUEL];
        const value_type voel = w[VOEL];

        const value_type vf   = Kf_ / Tf_ * (va - xf);
        const value_type drop = Kc_ * w[IFD];

        f[VC]  = -yp[VC] + (ec - vc) / Tr_;
        f[XLL] = -yp[XLL] + (vi - xll) / Tb_;
        f[VA]  = -yp[VA] + (Ka_ * Math::leadlag(vi, xll, Tc_, Tb_) - va) / Ta_;
        f[XF]  = -yp[XF] + (va - xf) / Tf_;
        f[VI]  = -vi + Math::clamp(vref + vs + vuel + voel - vc - vf, Vimin_, Vimax_);
        f[EFD] = -y[EFD] + Math::max(ec * Vrmin_ - drop, Math::min(va, ec * Vrmax_ - drop));

        return 0;
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
