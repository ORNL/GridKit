/**
 * @file Esst1a.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the ESST1A exciter model.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/Controller/Esst1a/Esst1aData.hpp>
#include <GridKit/Model/DataReader.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /// Internal variables of an `Esst1a`
      enum class Esst1aInternalVariables : size_t
      {
        VC,   ///< Sensed terminal voltage
        XLL,  ///< First lead-lag state
        XLL1, ///< Second lead-lag state
        VA,   ///< Voltage regulator output
        XF,   ///< Stabilizing feedback state
        VI,   ///< Limited voltage error
        VLL,  ///< First lead-lag output
        VG,   ///< Regulator output after the limiters
        EFD,  ///< Field voltage
      };

      /// External variables of an `Esst1a`
      enum class Esst1aExternalVariables : size_t
      {
        EC,   ///< Terminal-voltage magnitude
        IFD,  ///< Field current on the exciter base
        VREF, ///< Voltage-control reference
        VS,   ///< Stabilizer signal
        VUEL, ///< Under-excitation limiter signal
        VOEL, ///< Over-excitation limiter signal
      };

      /// Parameters and equations of the ESST1A exciter.
      template <typename real_type>
      class Esst1a
      {
        using RealT = real_type;

      public:
        static constexpr auto VC   = static_cast<size_t>(Esst1aInternalVariables::VC);
        static constexpr auto XLL  = static_cast<size_t>(Esst1aInternalVariables::XLL);
        static constexpr auto XLL1 = static_cast<size_t>(Esst1aInternalVariables::XLL1);
        static constexpr auto VA   = static_cast<size_t>(Esst1aInternalVariables::VA);
        static constexpr auto XF   = static_cast<size_t>(Esst1aInternalVariables::XF);
        static constexpr auto VI   = static_cast<size_t>(Esst1aInternalVariables::VI);
        static constexpr auto VLL  = static_cast<size_t>(Esst1aInternalVariables::VLL);
        static constexpr auto VG   = static_cast<size_t>(Esst1aInternalVariables::VG);
        static constexpr auto EFD  = static_cast<size_t>(Esst1aInternalVariables::EFD);

        static constexpr auto EC   = static_cast<size_t>(Esst1aExternalVariables::EC);
        static constexpr auto IFD  = static_cast<size_t>(Esst1aExternalVariables::IFD);
        static constexpr auto VREF = static_cast<size_t>(Esst1aExternalVariables::VREF);
        static constexpr auto VS   = static_cast<size_t>(Esst1aExternalVariables::VS);
        static constexpr auto VUEL = static_cast<size_t>(Esst1aExternalVariables::VUEL);
        static constexpr auto VOEL = static_cast<size_t>(Esst1aExternalVariables::VOEL);

        /// Read model parameters and compute the coefficients of the equations.
        template <ParameterData data_type>
        explicit Esst1a(const data_type& data);

        /// Check the configured parameters independently of signal connections.
        ConfigurationChecks verify() const;

        int initialize(RealT* y, const RealT* w, RealT efd) const;

        template <typename value_type>
        [[gnu::always_inline]] inline int evaluateInternalResidual(
            const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

      private:
        void setDerivedParameters();

        size_t UEL_{1};
        size_t VOS_{1};
        RealT  Tr_{0.0};
        RealT  Vimax_{1.0};
        RealT  Vimin_{-1.0};
        RealT  Tc_{1.0};
        RealT  Tb_{10.0};
        RealT  Tc1_{0.0};
        RealT  Tb1_{0.0};
        RealT  Ka_{200.0};
        RealT  Ta_{0.02};
        RealT  Vamax_{10.0};
        RealT  Vamin_{-10.0};
        RealT  Vrmax_{5.0};
        RealT  Vrmin_{-5.0};
        RealT  Kc_{0.05};
        RealT  Kf_{0.0};
        RealT  Tf_{1.0};
        RealT  Klr_{0.0};
        RealT  Ilr_{0.0};

        RealT uel_on_{0.0};     ///< One if the limiter signal is added to the voltage error
        RealT uel_in_on_{0.0};  ///< One if it gates the voltage error
        RealT uel_out_on_{0.0}; ///< One if it gates the regulator output
        RealT vs_on_{0.0};      ///< One if the stabilizer signal is added to the voltage error
        RealT vs_out_on_{0.0};  ///< One if it is added to the regulator output
      };
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

#include "Esst1aImpl.hpp"
