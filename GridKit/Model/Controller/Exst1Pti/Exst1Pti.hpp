/**
 * @file Exst1Pti.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the EXST1-PTI exciter model.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/Controller/Exst1Pti/Exst1PtiData.hpp>
#include <GridKit/Model/DataReader.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /// Internal variables of an `Exst1Pti`
      enum class Exst1PtiInternalVariables : size_t
      {
        VC,  ///< Sensed terminal voltage
        XLL, ///< Lead-lag state
        VA,  ///< Voltage regulator output
        XF,  ///< Stabilizing feedback state
        VI,  ///< Limited voltage error
        EFD, ///< Field voltage
      };

      /// External variables of an `Exst1Pti`
      enum class Exst1PtiExternalVariables : size_t
      {
        EC,   ///< Terminal-voltage magnitude
        IFD,  ///< Field current on the exciter base
        VREF, ///< Voltage-control reference
        VS,   ///< Stabilizer signal
        VUEL, ///< Under-excitation limiter signal
        VOEL, ///< Over-excitation limiter signal
      };

      /// Parameters and equations of the EXST1-PTI exciter.
      template <typename real_type>
      class Exst1Pti
      {
        using RealT = real_type;

      public:
        static constexpr auto VC  = static_cast<size_t>(Exst1PtiInternalVariables::VC);
        static constexpr auto XLL = static_cast<size_t>(Exst1PtiInternalVariables::XLL);
        static constexpr auto VA  = static_cast<size_t>(Exst1PtiInternalVariables::VA);
        static constexpr auto XF  = static_cast<size_t>(Exst1PtiInternalVariables::XF);
        static constexpr auto VI  = static_cast<size_t>(Exst1PtiInternalVariables::VI);
        static constexpr auto EFD = static_cast<size_t>(Exst1PtiInternalVariables::EFD);

        static constexpr auto EC   = static_cast<size_t>(Exst1PtiExternalVariables::EC);
        static constexpr auto IFD  = static_cast<size_t>(Exst1PtiExternalVariables::IFD);
        static constexpr auto VREF = static_cast<size_t>(Exst1PtiExternalVariables::VREF);
        static constexpr auto VS   = static_cast<size_t>(Exst1PtiExternalVariables::VS);
        static constexpr auto VUEL = static_cast<size_t>(Exst1PtiExternalVariables::VUEL);
        static constexpr auto VOEL = static_cast<size_t>(Exst1PtiExternalVariables::VOEL);

        /// Read model parameters and compute the coefficients of the equations.
        template <ParameterData data_type>
        explicit Exst1Pti(const data_type& data);

        /// Check the configured parameters independently of signal connections.
        ConfigurationChecks verify() const;

        int initialize(RealT* y, const RealT* w, RealT efd) const;

        template <typename value_type>
        [[gnu::always_inline]] inline int evaluateInternalResidual(
            const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

      private:
        void setDerivedParameters();

        RealT Tr_{0.02};
        RealT Vimax_{0.2};
        RealT Vimin_{-0.2};
        RealT Tc_{1.0};
        RealT Tb_{10.0};
        RealT Ka_{200.0};
        RealT Ta_{0.02};
        RealT Vrmax_{5.0};
        RealT Vrmin_{-5.0};
        RealT Kc_{0.05};
        RealT Kf_{0.0};
        RealT Tf_{1.0};
      };
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

#include "Exst1PtiImpl.hpp"
