/**
 * @file Ieeet1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @author Adam Birchfield (abirchfield@tamu.edu)
 * @brief Declaration of the IEEET1 exciter model.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/Controller/Ieeet1/Ieeet1Data.hpp>
#include <GridKit/Model/DataReader.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /// Internal variables of an `Ieeet1`
      enum class Ieeet1InternalVariables : size_t
      {
        VTS,  ///< Sensed terminal voltage
        VR,   ///< Voltage regulator output
        EFDP, ///< Field voltage before the speed multiplier
        VFX,  ///< Exciter feedback state
        VTR,  ///< Terminal voltage error
        VF,   ///< Feedback voltage
        VE,   ///< Exciter control voltage
        KSAT, ///< Scaled-quadratic saturation contribution
        EFD,  ///< Field voltage
      };

      /// External variables of an `Ieeet1`
      enum class Ieeet1ExternalVariables : size_t
      {
        EC,    ///< Terminal-voltage magnitude
        OMEGA, ///< Machine speed deviation
        VREF,  ///< Voltage-control reference
        VS,    ///< Stabilizer signal
        VUEL,  ///< Under-excitation limiter signal
        VOEL,  ///< Over-excitation limiter signal
      };

      /// Parameters and equations of the IEEET1 exciter.
      template <typename real_type>
      class Ieeet1
      {
        using RealT = real_type;

      public:
        static constexpr auto VTS  = static_cast<size_t>(Ieeet1InternalVariables::VTS);
        static constexpr auto VR   = static_cast<size_t>(Ieeet1InternalVariables::VR);
        static constexpr auto EFDP = static_cast<size_t>(Ieeet1InternalVariables::EFDP);
        static constexpr auto VFX  = static_cast<size_t>(Ieeet1InternalVariables::VFX);
        static constexpr auto VTR  = static_cast<size_t>(Ieeet1InternalVariables::VTR);
        static constexpr auto VF   = static_cast<size_t>(Ieeet1InternalVariables::VF);
        static constexpr auto VE   = static_cast<size_t>(Ieeet1InternalVariables::VE);
        static constexpr auto KSAT = static_cast<size_t>(Ieeet1InternalVariables::KSAT);
        static constexpr auto EFD  = static_cast<size_t>(Ieeet1InternalVariables::EFD);

        static constexpr auto EC    = static_cast<size_t>(Ieeet1ExternalVariables::EC);
        static constexpr auto OMEGA = static_cast<size_t>(Ieeet1ExternalVariables::OMEGA);
        static constexpr auto VREF  = static_cast<size_t>(Ieeet1ExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Ieeet1ExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Ieeet1ExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Ieeet1ExternalVariables::VOEL);

        /// Read model parameters and compute the coefficients of the equations.
        template <ParameterData data_type>
        explicit Ieeet1(const data_type& data);

        /// Check the configured parameters independently of signal connections.
        ConfigurationChecks verify() const;

        int initialize(RealT* y, const RealT* w, RealT efd);

        template <typename value_type>
        [[gnu::always_inline]] inline int evaluateInternalResidual(
            const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

      private:
        void setDerivedParameters();

        RealT Tr_{0.0};
        RealT Ka_{50.0};
        RealT Ta_{0.04};
        RealT Ke_{-0.06};
        RealT Te_{0.6};
        RealT Kf_{0.09};
        RealT Tf_{1.46};
        RealT Vrmin_{-1.0};
        RealT Vrmax_{1.0};
        RealT E1_{2.8};
        RealT E2_{3.73};
        RealT Se1_{0.04};
        RealT Se2_{0.33};
        RealT Ispdlim_{0.0};

        RealT Ke_eff_{0.0}; ///< `Ke`, or its automatic value
        RealT SA_{0.0};     ///< Field voltage at which saturation starts
        RealT SB_{0.0};     ///< Coefficient of the quadratic saturation
      };
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

#include "Ieeet1Impl.hpp"
