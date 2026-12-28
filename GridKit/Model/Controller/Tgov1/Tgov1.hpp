/**
 * @file Tgov1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @author Adam Birchfield (abirchfield@tamu.edu)
 * @author Wiktoria Zielinska (zielinskawa@ORNL.gov)
 * @brief Declaration of the TGOV1 turbine-governor model.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/Controller/Tgov1/Tgov1Data.hpp>
#include <GridKit/Model/DataReader.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /// Internal variables of a `Tgov1`
      enum class Tgov1InternalVariables : size_t
      {
        XTURB, ///< Turbine lead-lag state
        PV,    ///< Valve position
        PMECH, ///< Mechanical power
      };

      /// External variables of a `Tgov1`
      enum class Tgov1ExternalVariables : size_t
      {
        DELTAOMEGA, ///< Machine speed deviation
        PREF,       ///< Governor reference
      };

      /// Parameters and equations of the TGOV1 turbine governor.
      template <typename real_type>
      class Tgov1
      {
        using RealT = real_type;

      public:
        static constexpr auto XTURB = static_cast<size_t>(Tgov1InternalVariables::XTURB);
        static constexpr auto PV    = static_cast<size_t>(Tgov1InternalVariables::PV);
        static constexpr auto PMECH = static_cast<size_t>(Tgov1InternalVariables::PMECH);

        static constexpr auto DELTAOMEGA = static_cast<size_t>(Tgov1ExternalVariables::DELTAOMEGA);
        static constexpr auto PREF       = static_cast<size_t>(Tgov1ExternalVariables::PREF);

        /// Read model parameters and compute the coefficients of the equations.
        template <ParameterData data_type>
        explicit Tgov1(const data_type& data);

        /// Check the configured parameters independently of signal connections.
        ConfigurationChecks verify() const;

        int initialize(RealT* y, const RealT* w, RealT pmech, RealT va_system_base) const;

        template <typename value_type>
        [[gnu::always_inline]] inline int evaluateInternalResidual(
            const value_type* y, const value_type* yp, const value_type* w, value_type* f, RealT va_system_base) const;

      private:
        void setDerivedParameters();

        RealT Trate_{100.0};
        RealT R_{0.05};
        RealT Pvmin_{0.0};
        RealT Pvmax_{1.0};
        RealT T1_{0.5};
        RealT T2_{2.5};
        RealT T3_{7.5};
        RealT Dt_{0.0};
      };
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

#include "Tgov1Impl.hpp"
