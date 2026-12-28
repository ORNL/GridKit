/**
 * @file Esst4b.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the ESST4B exciter model.
 */

#pragma once

#include <cstddef>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/Controller/Esst4b/Esst4bData.hpp>
#include <GridKit/Model/DataReader.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /// Internal variables of an `Esst4b`
      enum class Esst4bInternalVariables : size_t
      {
        VC,  ///< Sensed terminal voltage
        XR,  ///< Voltage regulator integral state
        VA,  ///< Voltage regulator output
        XM,  ///< Field regulator integral state
        VE,  ///< Potential and current source voltage
        VB,  ///< Rectifier source voltage
        EFD, ///< Field voltage
      };

      /// External variables of an `Esst4b`
      enum class Esst4bExternalVariables : size_t
      {
        EC,   ///< Terminal-voltage magnitude
        P,    ///< Active power of the machine on system base
        Q,    ///< Reactive power of the machine on system base
        IFD,  ///< Field current on the exciter base
        VREF, ///< Voltage-control reference
        VS,   ///< Stabilizer signal
        VUEL, ///< Under-excitation limiter signal
        VOEL, ///< Over-excitation limiter signal
      };

      /// Parameters and equations of the ESST4B exciter.
      template <typename real_type>
      class Esst4b
      {
        using RealT = real_type;

      public:
        static constexpr auto VC  = static_cast<size_t>(Esst4bInternalVariables::VC);
        static constexpr auto XR  = static_cast<size_t>(Esst4bInternalVariables::XR);
        static constexpr auto VA  = static_cast<size_t>(Esst4bInternalVariables::VA);
        static constexpr auto XM  = static_cast<size_t>(Esst4bInternalVariables::XM);
        static constexpr auto VE  = static_cast<size_t>(Esst4bInternalVariables::VE);
        static constexpr auto VB  = static_cast<size_t>(Esst4bInternalVariables::VB);
        static constexpr auto EFD = static_cast<size_t>(Esst4bInternalVariables::EFD);

        static constexpr auto EC   = static_cast<size_t>(Esst4bExternalVariables::EC);
        static constexpr auto P    = static_cast<size_t>(Esst4bExternalVariables::P);
        static constexpr auto Q    = static_cast<size_t>(Esst4bExternalVariables::Q);
        static constexpr auto IFD  = static_cast<size_t>(Esst4bExternalVariables::IFD);
        static constexpr auto VREF = static_cast<size_t>(Esst4bExternalVariables::VREF);
        static constexpr auto VS   = static_cast<size_t>(Esst4bExternalVariables::VS);
        static constexpr auto VUEL = static_cast<size_t>(Esst4bExternalVariables::VUEL);
        static constexpr auto VOEL = static_cast<size_t>(Esst4bExternalVariables::VOEL);

        /// Read model parameters and compute the coefficients of the equations.
        template <ParameterData data_type>
        explicit Esst4b(const data_type& data);

        /// Check the configured parameters independently of signal connections.
        ConfigurationChecks verify() const;

        int initialize(RealT* y, const RealT* w, RealT efd, RealT va_system_base) const;

        template <typename value_type>
        [[gnu::always_inline]] inline int evaluateInternalResidual(
            const value_type* y, const value_type* yp, const value_type* w, value_type* f, RealT va_system_base) const;

      private:
        template <typename value_type>
        [[gnu::always_inline]] inline value_type sourceVoltage(value_type ec, value_type p, value_type q) const;

        template <typename value_type>
        [[gnu::always_inline]] inline value_type rectifierVoltage(value_type ve, value_type ifd) const;

        void setDerivedParameters();

        RealT mva_{100.0};
        RealT Tr_{0.0};
        RealT Kpr_{1.0};
        RealT Kir_{0.0};
        RealT Vrmax_{1.0};
        RealT Vrmin_{-1.0};
        RealT Ta_{0.0};
        RealT Kpm_{1.0};
        RealT Kim_{0.0};
        RealT Vmmax_{1.0};
        RealT Vmmin_{0.0};
        RealT Kg_{0.0};
        RealT Kp_{1.0};
        RealT Ki_{0.0};
        RealT Vbmax_{999.0};
        RealT Kc_{0.0};
        RealT Xl_{0.0};
        RealT ThetaP_{0.0};
        RealT Vgmax_{999.0};

        RealT kp_r_{0.0}; ///< Real part of the potential source gain
        RealT kp_i_{0.0}; ///< Imaginary part of the potential source gain

        static constexpr RealT V_MINIMUM{0.01};                                        ///< Floor of the terminal voltage that divides the power [p.u.]
        static constexpr RealT RADIANS_PER_DEGREE = std::numbers::pi_v<RealT> / 180.0; ///< Unit of `ThetaP`
        /// Loading current, per unit of the source voltage, at which the rectifier leaves its first line
        static constexpr RealT ARC_START          = std::numbers::sqrt3_v<RealT> / FOUR<RealT>;
        /// Loading current, per unit of the source voltage, at which it enters its last line
        static constexpr RealT ARC_END{0.75};
      };
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

#include "Esst4bImpl.hpp"
