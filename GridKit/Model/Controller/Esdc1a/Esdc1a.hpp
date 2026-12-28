/**
 * @file Esdc1a.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the ESDC1A exciter model.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/Controller/Esdc1a/Esdc1aData.hpp>
#include <GridKit/Model/DataReader.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /// Internal variables of an `Esdc1a`
      enum class Esdc1aInternalVariables : size_t
      {
        EFDP, ///< Field voltage before the speed multiplier
        VC,   ///< Filtered terminal-voltage magnitude
        VR,   ///< Voltage-regulator output
        VF,   ///< Stabilizing feedback state
        XLL,  ///< Input lead-lag state
        EV,   ///< Voltage error
        VLL,  ///< Input lead-lag output
        VHV,  ///< High-value gate output
        SE,   ///< Scaled-quadratic saturation contribution
        VFE,  ///< Exciter feedback drive
        EFD,  ///< Field voltage
      };

      /// External variables of an `Esdc1a`
      enum class Esdc1aExternalVariables : size_t
      {
        EC,    ///< Terminal-voltage magnitude
        OMEGA, ///< Machine speed deviation
        VREF,  ///< Voltage-control reference
        VS,    ///< Stabilizer signal
        VUEL,  ///< Under-excitation limiter signal
      };

      /// Parameters and equations of the ESDC1A exciter.
      template <typename real_type>
      class Esdc1a
      {
        using RealT = real_type;

      public:
        static constexpr auto EFDP = static_cast<size_t>(Esdc1aInternalVariables::EFDP);
        static constexpr auto VC   = static_cast<size_t>(Esdc1aInternalVariables::VC);
        static constexpr auto VR   = static_cast<size_t>(Esdc1aInternalVariables::VR);
        static constexpr auto VF   = static_cast<size_t>(Esdc1aInternalVariables::VF);
        static constexpr auto XLL  = static_cast<size_t>(Esdc1aInternalVariables::XLL);
        static constexpr auto EV   = static_cast<size_t>(Esdc1aInternalVariables::EV);
        static constexpr auto VLL  = static_cast<size_t>(Esdc1aInternalVariables::VLL);
        static constexpr auto VHV  = static_cast<size_t>(Esdc1aInternalVariables::VHV);
        static constexpr auto SE   = static_cast<size_t>(Esdc1aInternalVariables::SE);
        static constexpr auto VFE  = static_cast<size_t>(Esdc1aInternalVariables::VFE);
        static constexpr auto EFD  = static_cast<size_t>(Esdc1aInternalVariables::EFD);

        static constexpr auto EC    = static_cast<size_t>(Esdc1aExternalVariables::EC);
        static constexpr auto OMEGA = static_cast<size_t>(Esdc1aExternalVariables::OMEGA);
        static constexpr auto VREF  = static_cast<size_t>(Esdc1aExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Esdc1aExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Esdc1aExternalVariables::VUEL);

        /// Read model parameters and compute the coefficients of the equations.
        template <ParameterData data_type>
        explicit Esdc1a(const data_type& data);

        /// Check the configured parameters independently of signal connections.
        ConfigurationChecks verify() const;

        bool speedRequired() const
        {
          return Spdmlt_;
        }

        int initialize(RealT* y, const RealT* w, RealT efd);

        template <typename value_type>
        [[gnu::always_inline]] inline int evaluateInternalResidual(
            const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

      private:
        void setDerivedParameters();

        RealT  Tr_{0.0};
        RealT  Ka_{40.0};
        RealT  Ta_{0.1};
        RealT  Tb_{0.0};
        RealT  Tc_{0.0};
        RealT  Vrmax_{1.0};
        RealT  Vrmin_{-1.0};
        RealT  Ke_{0.1};
        RealT  Te_{0.5};
        RealT  Kf_{0.05};
        RealT  Tf1_{0.7};
        bool   Spdmlt_{false};
        RealT  E1_{2.8};
        RealT  Se1_{0.08};
        RealT  E2_{3.7};
        RealT  Se2_{0.33};
        size_t UEL_{0};
        bool   exclim_{true};

        RealT spd_on_{0.0}; ///< One with the speed multiplier
        RealT uel_on_{0.0}; ///< One if the limiter signal is added to the voltage error, zero if it feeds the high-value gate
        RealT lim_on_{0.0}; ///< One with the lower limit of the field voltage
        RealT Ke_eff_{0.0}; ///< `Ke`, or its automatic value
        RealT SA_{0.0};     ///< Field voltage at which saturation starts
        RealT SB_{0.0};     ///< Coefficient of the quadratic saturation
      };
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

#include "Esdc1aImpl.hpp"
