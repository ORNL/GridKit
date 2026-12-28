/**
 * @file Hygov.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the HYGOV turbine-governor model.
 */

#pragma once

#include <array>
#include <cstddef>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/Controller/Hygov/HygovData.hpp>
#include <GridKit/Model/DataReader.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /// Internal variables of a `Hygov`
      enum class HygovInternalVariables : size_t
      {
        XN,      ///< Speed lead-lag denominator state
        XF,      ///< Governor error filter output on component base
        C,       ///< Desired-gate position on component base
        G,       ///< Gate position on component base
        Q,       ///< Turbine flow on component base
        OMEGADB, ///< Deadbanded speed deviation
        EF,      ///< Governor error on component base
        FC,      ///< Desired-gate derivative target
        RC,      ///< Rate-limited desired-gate derivative target
        PGV,     ///< Gate-to-power curve output on component base
        H,       ///< Turbine head on component base
        PMECH,   ///< Mechanical power on system base
      };

      /// External variables of a `Hygov`
      enum class HygovExternalVariables : size_t
      {
        OMEGA, ///< Machine speed deviation
        PREF,  ///< Active-power/load reference on system base
        PAUX,  ///< Auxiliary power on system base
      };

      /// Parameters and equations of the HYGOV turbine governor.
      template <typename real_type>
      class Hygov
      {
        using RealT = real_type;

      public:
        static constexpr auto XN      = static_cast<size_t>(HygovInternalVariables::XN);
        static constexpr auto XF      = static_cast<size_t>(HygovInternalVariables::XF);
        static constexpr auto C       = static_cast<size_t>(HygovInternalVariables::C);
        static constexpr auto G       = static_cast<size_t>(HygovInternalVariables::G);
        static constexpr auto Q       = static_cast<size_t>(HygovInternalVariables::Q);
        static constexpr auto OMEGADB = static_cast<size_t>(HygovInternalVariables::OMEGADB);
        static constexpr auto EF      = static_cast<size_t>(HygovInternalVariables::EF);
        static constexpr auto FC      = static_cast<size_t>(HygovInternalVariables::FC);
        static constexpr auto RC      = static_cast<size_t>(HygovInternalVariables::RC);
        static constexpr auto PGV     = static_cast<size_t>(HygovInternalVariables::PGV);
        static constexpr auto H       = static_cast<size_t>(HygovInternalVariables::H);
        static constexpr auto PMECH   = static_cast<size_t>(HygovInternalVariables::PMECH);

        static constexpr auto OMEGA = static_cast<size_t>(HygovExternalVariables::OMEGA);
        static constexpr auto PREF  = static_cast<size_t>(HygovExternalVariables::PREF);
        static constexpr auto PAUX  = static_cast<size_t>(HygovExternalVariables::PAUX);

        /// Read model parameters and compute the coefficients of the equations.
        template <ParameterData data_type>
        explicit Hygov(const data_type& data);

        /// Check the configured parameters independently of signal connections.
        ConfigurationChecks verify() const;

        int initialize(RealT* y, const RealT* w, RealT pmech, RealT gate) const;

        template <typename value_type>
        [[gnu::always_inline]] inline int evaluateInternalResidual(
            const value_type* y, const value_type* yp, const value_type* w, value_type* f, RealT va_system_base) const;

      private:
        template <typename value_type>
        [[gnu::always_inline]] inline value_type gatePower(value_type gate) const;

        void setDerivedParameters();

        RealT                Trate_{0.0};
        RealT                Rperm_{0.04};
        RealT                Rtemp_{0.3};
        RealT                Tr_{5.0};
        RealT                Tf_{0.05};
        RealT                Tg_{0.5};
        RealT                Velm_{0.2};
        RealT                Gmax_{1.0};
        RealT                Gmin_{0.0};
        RealT                Tw_{1.0};
        RealT                At_{1.2};
        RealT                Dturb_{0.5};
        RealT                Qnl_{0.05};
        RealT                Tn_{0.0};
        RealT                Tnp_{0.0};
        RealT                db1_{0.0};
        RealT                db2_{0.0};
        RealT                Hdam_{1.0};
        std::array<RealT, 6> Gv_{};
        std::array<RealT, 6> Pgv_{};
      };
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

#include "HygovImpl.hpp"
