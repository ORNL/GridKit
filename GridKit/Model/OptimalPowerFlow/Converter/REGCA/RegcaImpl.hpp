/**
 * @file RegcaImpl.hpp
 * @brief Definition of an optimal power flow REGCA converter.
 */

#pragma once

#include <algorithm>
#include <type_traits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/Converter/REGCA/Regca.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      Regca<scalar_type, index_type>::Regca(const ModelDataT& data)
        : ComponentT(std::type_identity<Regca>{}, data.disambiguation_string)
      {
        initializeParameters(data);
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Regca<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Regca");
        checks.check(mva_ > ZERO<RealT>, "mva must be positive");
        checks.check(IL1_ >= ZERO<RealT>, "IL1 must be non-negative");
        checks.check(ZERO<RealT> <= VA1_ && VA1_ < Vhvmax_, "VA1/Vhvmax must satisfy 0 <= VA1 < Vhvmax");
        return checks;
      }

      template <typename scalar_type, typename index_type>
      int Regca<scalar_type, index_type>::tagInequality()
      {
        const auto VOLTAGE           = static_cast<size_t>(RegcaInternalConstraints::VOLTAGE);
        const auto ACTIVE_POWER      = static_cast<size_t>(RegcaInternalConstraints::ACTIVE_POWER);
        const auto REACTIVE_POWER    = static_cast<size_t>(RegcaInternalConstraints::REACTIVE_POWER);
        const auto ACTIVE_CURRENT    = static_cast<size_t>(RegcaInternalConstraints::ACTIVE_CURRENT);
        const auto REACTIVE_CURRENT  = static_cast<size_t>(RegcaInternalConstraints::REACTIVE_CURRENT);
        const auto REAL_CURRENT      = static_cast<size_t>(RegcaInternalConstraints::REAL_CURRENT);
        const auto IMAGINARY_CURRENT = static_cast<size_t>(RegcaInternalConstraints::IMAGINARY_CURRENT);
        const auto IM2               = static_cast<size_t>(RegcaInternalConstraints::IM2);

        tag_[VOLTAGE]           = false;
        tag_[ACTIVE_POWER]      = false;
        tag_[REACTIVE_POWER]    = false;
        tag_[ACTIVE_CURRENT]    = false;
        tag_[REACTIVE_CURRENT]  = false;
        tag_[REAL_CURRENT]      = false;
        tag_[IMAGINARY_CURRENT] = false;
        tag_[IM2]               = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Regca<scalar_type, index_type>::initialize()
      {
        const auto IR    = static_cast<size_t>(RegcaInternalVariables::IR);
        const auto II    = static_cast<size_t>(RegcaInternalVariables::II);
        const auto VT    = static_cast<size_t>(RegcaInternalVariables::VT);
        const auto IPCMD = static_cast<size_t>(RegcaInternalVariables::IPCMD);
        const auto IM2   = static_cast<size_t>(RegcaInternalConstraints::IM2);

        ScalarT* x       = x_.getData();
        RealT*   x_lower = x_lower_.getData();
        RealT*   x_upper = x_upper_.getData();
        RealT*   g_upper = g_upper_.getData();

        x[VT] = ONE<RealT>;

        g_upper[IM2] = IMAX * IMAX;
        x_lower[VT]  = ZERO<RealT>;

        // An out-of-service converter does not hold the voltage of its bus
        if (!in_service_)
        {
          x_lower[IR] = ZERO<RealT>;
          x_upper[IR] = ZERO<RealT>;
          x_lower[II] = ZERO<RealT>;
          x_upper[II] = ZERO<RealT>;
          return 0;
        }

        x_lower[VT] = VA1_;
        x_upper[VT] = Vhvmax_;
        if (sL_)
        {
          x_lower[VT]    = std::max(VA1_, VL1_);
          x_upper[IPCMD] = this->toSystemBase(IL1_);
        }
        return 0;
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] typename Regca<scalar_type, index_type>::ScalarT
      Regca<scalar_type, index_type>::objective(const ScalarT* x, [[maybe_unused]] const ScalarT* external) const
      {
        const auto IR = static_cast<size_t>(RegcaInternalVariables::IR);
        const auto II = static_cast<size_t>(RegcaInternalVariables::II);

        return u_ * this->toSystemBase(x[IR] * x[IR] + x[II] * x[II]);
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      Regca<scalar_type, index_type>::internalConstraints(const ScalarT* x,
                                                          const ScalarT* external,
                                                          ScalarT*       g) const
      {
        const auto IR                = static_cast<size_t>(RegcaInternalVariables::IR);
        const auto II                = static_cast<size_t>(RegcaInternalVariables::II);
        const auto VT                = static_cast<size_t>(RegcaInternalVariables::VT);
        const auto PBR               = static_cast<size_t>(RegcaInternalVariables::PBR);
        const auto QBR               = static_cast<size_t>(RegcaInternalVariables::QBR);
        const auto IPCMD             = static_cast<size_t>(RegcaInternalVariables::IPCMD);
        const auto IQCMD             = static_cast<size_t>(RegcaInternalVariables::IQCMD);
        const auto IRBR              = static_cast<size_t>(RegcaInternalVariables::IRBR);
        const auto IIBR              = static_cast<size_t>(RegcaInternalVariables::IIBR);
        const auto VR                = static_cast<size_t>(RegcaExternalVariables::VR);
        const auto VI                = static_cast<size_t>(RegcaExternalVariables::VI);
        const auto VOLTAGE           = static_cast<size_t>(RegcaInternalConstraints::VOLTAGE);
        const auto ACTIVE_POWER      = static_cast<size_t>(RegcaInternalConstraints::ACTIVE_POWER);
        const auto REACTIVE_POWER    = static_cast<size_t>(RegcaInternalConstraints::REACTIVE_POWER);
        const auto ACTIVE_CURRENT    = static_cast<size_t>(RegcaInternalConstraints::ACTIVE_CURRENT);
        const auto REACTIVE_CURRENT  = static_cast<size_t>(RegcaInternalConstraints::REACTIVE_CURRENT);
        const auto REAL_CURRENT      = static_cast<size_t>(RegcaInternalConstraints::REAL_CURRENT);
        const auto IMAGINARY_CURRENT = static_cast<size_t>(RegcaInternalConstraints::IMAGINARY_CURRENT);
        const auto IM2               = static_cast<size_t>(RegcaInternalConstraints::IM2);

        const ScalarT ir = x[IR];
        const ScalarT ii = x[II];
        const ScalarT vt = x[VT];
        const ScalarT vr = external[VR];
        const ScalarT vi = external[VI];

        g[VOLTAGE]           = -vt * vt + vr * vr + vi * vi;
        g[ACTIVE_POWER]      = -x[PBR] + this->toSystemBase(vr * ir + vi * ii);
        g[REACTIVE_POWER]    = -x[QBR] + this->toSystemBase(vi * ir - vr * ii);
        g[ACTIVE_CURRENT]    = -vt * x[IPCMD] + x[PBR];
        g[REACTIVE_CURRENT]  = -vt * x[IQCMD] + x[QBR];
        g[REAL_CURRENT]      = -x[IRBR] + this->toSystemBase(ir);
        g[IMAGINARY_CURRENT] = -x[IIBR] + this->toSystemBase(ii);
        g[IM2]               = ir * ir + ii * ii;
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      Regca<scalar_type, index_type>::externalConstraints(const ScalarT*                  x,
                                                          [[maybe_unused]] const ScalarT* external,
                                                          ScalarT*                        g) const
      {
        const auto PBR = static_cast<size_t>(RegcaInternalVariables::PBR);
        const auto QBR = static_cast<size_t>(RegcaInternalVariables::QBR);
        const auto DP  = static_cast<size_t>(RegcaExternalConstraints::DP);
        const auto DQ  = static_cast<size_t>(RegcaExternalConstraints::DQ);

        g[DP] = x[PBR];
        g[DQ] = x[QBR];
      }

      template <typename scalar_type, typename index_type>
      void Regca<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = PhasorDynamics::Converter::RegcaParameters;
        using InitialValue = PhasorDynamics::Converter::RegcaInitialValues;

        const Model::ParameterReader    parameters(data, "Regca");
        const Model::InitialValueReader initial_values(data, "Regca");

        mva_        = parameters.readReal(Params::mva).value_or(mva_);
        sL_         = parameters.readBool(Params::sL).value_or(sL_);
        IL1_        = parameters.readReal(Params::IL1).value_or(IL1_);
        VL1_        = parameters.readReal(Params::VL1).value_or(VL1_);
        VA1_        = parameters.readReal(Params::VA1).value_or(VA1_);
        Vhvmax_     = parameters.readReal(Params::Vhvmax).value_or(Vhvmax_);
        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(in_service_);
        setDerivedParameters();
      }

      template <typename scalar_type, typename index_type>
      void Regca<scalar_type, index_type>::setDerivedParameters()
      {
        u_ = ZERO<RealT>;
        if (in_service_)
        {
          u_ = ONE<RealT>;
        }

        this->setComponentBase(MEGA<RealT> * mva_);
      }
    } // namespace Converter
  } // namespace OptimalPowerFlow
} // namespace GridKit
