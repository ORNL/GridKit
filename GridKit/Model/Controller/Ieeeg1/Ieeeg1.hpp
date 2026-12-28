/**
 * @file Ieeeg1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the IEEEG1 turbine-governor model.
 */

#pragma once

#include <array>
#include <cstddef>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/Controller/Ieeeg1/Ieeeg1Data.hpp>
#include <GridKit/Model/DataReader.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /// Internal variables of an `Ieeeg1`
      enum class Ieeeg1InternalVariables : size_t
      {
        PGV,      ///< Governor output on component base
        XLL,      ///< Governor lead-lag state
        X4,       ///< Turbine bowl state on component base
        X5,       ///< Reheater state on component base
        X6,       ///< Crossover state on component base
        X7,       ///< Double-reheat state on component base
        OMEGADB,  ///< Deadbanded speed deviation
        YOMEGA,   ///< Lead-lag speed signal
        EG,       ///< Governor command error on component base
        RG,       ///< Rate-limited governor derivative target
        PGVNL,    ///< Gain curve output on component base
        PMECH_HP, ///< High-pressure mechanical power on system base
        PMECH_LP, ///< Low-pressure mechanical power on system base
      };

      /// External variables of an `Ieeeg1`
      enum class Ieeeg1ExternalVariables : size_t
      {
        OMEGA, ///< Machine speed deviation
        PREF,  ///< Load reference on system base
        PAUX,  ///< Auxiliary power on system base
      };

      /// Parameters and equations of the IEEEG1 turbine governor.
      template <typename real_type>
      class Ieeeg1
      {
        using RealT = real_type;

      public:
        static constexpr auto PGV      = static_cast<size_t>(Ieeeg1InternalVariables::PGV);
        static constexpr auto XLL      = static_cast<size_t>(Ieeeg1InternalVariables::XLL);
        static constexpr auto X4       = static_cast<size_t>(Ieeeg1InternalVariables::X4);
        static constexpr auto X5       = static_cast<size_t>(Ieeeg1InternalVariables::X5);
        static constexpr auto X6       = static_cast<size_t>(Ieeeg1InternalVariables::X6);
        static constexpr auto X7       = static_cast<size_t>(Ieeeg1InternalVariables::X7);
        static constexpr auto OMEGADB  = static_cast<size_t>(Ieeeg1InternalVariables::OMEGADB);
        static constexpr auto YOMEGA   = static_cast<size_t>(Ieeeg1InternalVariables::YOMEGA);
        static constexpr auto EG       = static_cast<size_t>(Ieeeg1InternalVariables::EG);
        static constexpr auto RG       = static_cast<size_t>(Ieeeg1InternalVariables::RG);
        static constexpr auto PGVNL    = static_cast<size_t>(Ieeeg1InternalVariables::PGVNL);
        static constexpr auto PMECH_HP = static_cast<size_t>(Ieeeg1InternalVariables::PMECH_HP);
        static constexpr auto PMECH_LP = static_cast<size_t>(Ieeeg1InternalVariables::PMECH_LP);

        static constexpr auto OMEGA = static_cast<size_t>(Ieeeg1ExternalVariables::OMEGA);
        static constexpr auto PREF  = static_cast<size_t>(Ieeeg1ExternalVariables::PREF);
        static constexpr auto PAUX  = static_cast<size_t>(Ieeeg1ExternalVariables::PAUX);

        /// Read model parameters and compute the coefficients of the equations.
        template <ParameterData data_type>
        explicit Ieeeg1(const data_type& data);

        /// Check the configured parameters independently of signal connections.
        ConfigurationChecks verify() const;

        int initialize(RealT* y, const RealT* w, RealT pmech_hp, RealT pmech_lp, RealT va_system_base) const;

        template <typename value_type>
        [[gnu::always_inline]] inline int evaluateInternalResidual(
            const value_type* y, const value_type* yp, const value_type* w, value_type* f, RealT va_system_base) const;

      private:
        template <typename value_type>
        [[gnu::always_inline]] inline value_type turbineFlow(value_type pgv) const;

        void setDerivedParameters();

        RealT                Trate_{0.0};
        RealT                K_{20.0};
        RealT                T1_{0.0};
        RealT                T2_{0.0};
        RealT                T3_{0.1};
        RealT                Uo_{0.1};
        RealT                Uc_{-0.1};
        RealT                Pmax_{1.0};
        RealT                Pmin_{0.0};
        RealT                T4_{0.3};
        RealT                K1_{0.2};
        RealT                K2_{0.0};
        RealT                T5_{5.0};
        RealT                K3_{0.3};
        RealT                K4_{0.0};
        RealT                T6_{0.5};
        RealT                K5_{0.5};
        RealT                K6_{0.0};
        RealT                T7_{0.5};
        RealT                K7_{0.0};
        RealT                K8_{0.0};
        RealT                db1_{0.0};
        RealT                Eps_{0.0};
        RealT                db2_{0.0};
        std::array<RealT, 6> Gv_{};
        std::array<RealT, 6> Pgv_{};

        RealT curve_on_{0.0}; ///< One with a gain curve, zero if the flow is the governor output
      };
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

#include "Ieeeg1Impl.hpp"
