/**
 * @file GastPti.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the GASTPTI turbine-governor model.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/Controller/GastPti/GastPtiData.hpp>
#include <GridKit/Model/DataReader.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /// Internal variables of a `GastPti`
      enum class GastPtiInternalVariables : size_t
      {
        XVALVE, ///< Fuel-valve state on component base
        XFLOW,  ///< Fuel-flow state on component base
        XTEMP,  ///< Exhaust-temperature feedback state on component base
        VLOAD,  ///< Speed/load fuel demand on component base
        VTEMP,  ///< Temperature-limit fuel demand on component base
        VLV,    ///< Low-value selector output on component base
        PMECH,  ///< Mechanical power on system base
      };

      /// External variables of a `GastPti`
      enum class GastPtiExternalVariables : size_t
      {
        OMEGA, ///< Machine speed deviation
        PREF,  ///< Load reference on system base
      };

      /// Parameters and equations of the GASTPTI turbine governor.
      template <typename real_type>
      class GastPti
      {
        using RealT = real_type;

      public:
        static constexpr auto XVALVE = static_cast<size_t>(GastPtiInternalVariables::XVALVE);
        static constexpr auto XFLOW  = static_cast<size_t>(GastPtiInternalVariables::XFLOW);
        static constexpr auto XTEMP  = static_cast<size_t>(GastPtiInternalVariables::XTEMP);
        static constexpr auto VLOAD  = static_cast<size_t>(GastPtiInternalVariables::VLOAD);
        static constexpr auto VTEMP  = static_cast<size_t>(GastPtiInternalVariables::VTEMP);
        static constexpr auto VLV    = static_cast<size_t>(GastPtiInternalVariables::VLV);
        static constexpr auto PMECH  = static_cast<size_t>(GastPtiInternalVariables::PMECH);

        static constexpr auto OMEGA = static_cast<size_t>(GastPtiExternalVariables::OMEGA);
        static constexpr auto PREF  = static_cast<size_t>(GastPtiExternalVariables::PREF);

        /// Read model parameters and compute the coefficients of the equations.
        template <ParameterData data_type>
        explicit GastPti(const data_type& data);

        /// Check the configured parameters independently of signal connections.
        ConfigurationChecks verify() const;

        int initialize(RealT* y, const RealT* w, RealT pmech, RealT va_system_base) const;

        template <typename value_type>
        [[gnu::always_inline]] inline int evaluateInternalResidual(
            const value_type* y, const value_type* yp, const value_type* w, value_type* f, RealT va_system_base) const;

      private:
        void setDerivedParameters();

        RealT R_{0.05};
        RealT T1_{0.4};
        RealT T2_{0.1};
        RealT T3_{3.0};
        RealT At_{1.0};
        RealT Kt_{2.0};
        RealT Vmax_{1.0};
        RealT Vmin_{0.0};
        RealT Dturb_{0.0};
        RealT Trate_{0.0};

        RealT s_valve_{1.0}; ///< Zero if equal limits fix the valve
      };
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

#include "GastPtiImpl.hpp"
