/**
 * @file SexsPti.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the SEXS-PTI exciter model.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/Controller/SexsPti/SexsPtiData.hpp>
#include <GridKit/Model/DataReader.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /// Internal variables of a `SexsPti`
      enum class SexsPtiInternalVariables : size_t
      {
        XLL, ///< Lead-lag state
        EFD, ///< Field voltage
        VTR, ///< Terminal voltage error
      };

      /// External variables of a `SexsPti`
      enum class SexsPtiExternalVariables : size_t
      {
        EC,   ///< Terminal-voltage magnitude
        VREF, ///< Voltage-control reference
        VS,   ///< Stabilizer signal
        VUEL, ///< Under-excitation limiter signal
        VOEL, ///< Over-excitation limiter signal
      };

      /// Parameters and equations of the SEXS-PTI exciter.
      template <typename real_type>
      class SexsPti
      {
        using RealT = real_type;

      public:
        static constexpr auto XLL = static_cast<size_t>(SexsPtiInternalVariables::XLL);
        static constexpr auto EFD = static_cast<size_t>(SexsPtiInternalVariables::EFD);
        static constexpr auto VTR = static_cast<size_t>(SexsPtiInternalVariables::VTR);

        static constexpr auto EC   = static_cast<size_t>(SexsPtiExternalVariables::EC);
        static constexpr auto VREF = static_cast<size_t>(SexsPtiExternalVariables::VREF);
        static constexpr auto VS   = static_cast<size_t>(SexsPtiExternalVariables::VS);
        static constexpr auto VUEL = static_cast<size_t>(SexsPtiExternalVariables::VUEL);
        static constexpr auto VOEL = static_cast<size_t>(SexsPtiExternalVariables::VOEL);

        /// Read model parameters and compute the coefficients of the equations.
        template <ParameterData data_type>
        explicit SexsPti(const data_type& data);

        /// Check the configured parameters independently of signal connections.
        ConfigurationChecks verify() const;

        int initialize(RealT* y, RealT efd) const;

        template <typename value_type>
        [[gnu::always_inline]] inline int evaluateInternalResidual(
            const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

      private:
        RealT Ta_{0.0};
        RealT Tb_{0.0};
        RealT Te_{0.0};
        RealT K_{0.0};
        RealT Efdmax_{0.0};
        RealT Efdmin_{0.0};
      };
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

#include "SexsPtiImpl.hpp"
