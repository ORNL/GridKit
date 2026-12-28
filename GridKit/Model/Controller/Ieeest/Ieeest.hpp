/**
 * @file Ieeest.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the IEEEST stabilizer model.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/Controller/Ieeest/IeeestData.hpp>
#include <GridKit/Model/DataReader.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /// Internal variables of an `Ieeest`
      enum class IeeestInternalVariables : size_t
      {
        X1,  ///< Notch-filter signal state
        X2,  ///< First derivative of the filtered signal
        X3,  ///< Second derivative of the filtered signal
        X4,  ///< Third derivative of the filtered signal
        X5,  ///< Lead-lag 1 state
        X6,  ///< Lead-lag 2 state
        X7,  ///< Washout state
        V4,  ///< Notch-filter output
        V5,  ///< Lead-lag 1 output
        V6,  ///< Lead-lag 2 output
        V7,  ///< Unlimited stabilizer signal
        VSS, ///< Limited stabilizer signal
      };

      /// External variables of an `Ieeest`
      enum class IeeestExternalVariables : size_t
      {
        U, ///< Stabilizer input signal
      };

      /// Parameters and equations of the IEEEST stabilizer.
      template <typename real_type>
      class Ieeest
      {
        using RealT = real_type;

      public:
        static constexpr auto X1  = static_cast<size_t>(IeeestInternalVariables::X1);
        static constexpr auto X2  = static_cast<size_t>(IeeestInternalVariables::X2);
        static constexpr auto X3  = static_cast<size_t>(IeeestInternalVariables::X3);
        static constexpr auto X4  = static_cast<size_t>(IeeestInternalVariables::X4);
        static constexpr auto X5  = static_cast<size_t>(IeeestInternalVariables::X5);
        static constexpr auto X6  = static_cast<size_t>(IeeestInternalVariables::X6);
        static constexpr auto X7  = static_cast<size_t>(IeeestInternalVariables::X7);
        static constexpr auto V4  = static_cast<size_t>(IeeestInternalVariables::V4);
        static constexpr auto V5  = static_cast<size_t>(IeeestInternalVariables::V5);
        static constexpr auto V6  = static_cast<size_t>(IeeestInternalVariables::V6);
        static constexpr auto V7  = static_cast<size_t>(IeeestInternalVariables::V7);
        static constexpr auto VSS = static_cast<size_t>(IeeestInternalVariables::VSS);

        static constexpr auto U = static_cast<size_t>(IeeestExternalVariables::U);

        /// Read model parameters and compute the coefficients of the equations.
        template <ParameterData data_type>
        explicit Ieeest(const data_type& data);

        /// Check the configured parameters independently of signal connections.
        ConfigurationChecks verify() const;

        int initialize(RealT* y, const RealT* w, RealT output) const;

        template <typename value_type>
        [[gnu::always_inline]] inline int evaluateInternalResidual(
            const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

      private:
        void setDerivedParameters();

        RealT A1_{0.0};
        RealT A2_{0.0};
        RealT A3_{0.0};
        RealT A4_{0.0};
        RealT A5_{0.0};
        RealT A6_{0.0};
        RealT T1_{0.0};
        RealT T2_{1.0};
        RealT T3_{0.0};
        RealT T4_{1.0};
        RealT T5_{0.0};
        RealT T6_{1.0};
        RealT Ks_{1.0};
        RealT Lsmin_{-0.1};
        RealT Lsmax_{0.1};
        RealT Vcl_{0.0};
        RealT Vcu_{0.0};
        RealT Tdelay_{0.0};

        RealT a1_{0.0}; ///< Coefficients of the notch denominator
        RealT a2_{0.0};
        RealT a3_{0.0};
        RealT a4_{0.0};
        RealT use_notch_{0.0}; ///< One with the notch filter
        RealT bypass_notch_{0.0};
        RealT use_4th_order_{0.0}; ///< One for the order of the notch filter
        RealT use_3rd_order_{0.0};
        RealT use_2nd_order_{0.0};
        RealT safe_inv_a4_{0.0}; ///< Inverse of the leading coefficient, zero for the other orders
        RealT safe_inv_a3_{0.0};
        RealT safe_inv_a2_{0.0};
        RealT use_T2_block_{0.0}; ///< One if the block has its time constant, zero if it passes its input
        RealT bypass_T2_block_{0.0};
        RealT use_T4_block_{0.0};
        RealT bypass_T4_block_{0.0};
        RealT use_T6_block_{0.0};
        RealT bypass_T6_block_{0.0};
      };
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

#include "IeeestImpl.hpp"
