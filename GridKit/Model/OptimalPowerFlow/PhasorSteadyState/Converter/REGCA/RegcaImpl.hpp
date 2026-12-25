/**
 * @file RegcaImpl.hpp
 * @brief Definition of the steady state of Regca.
 */

#pragma once

#include <cmath>
#include <type_traits>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Converter/REGCA/Regca.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      template <typename scalar_type, typename index_type>
      Regca<scalar_type, index_type>::Regca(const ModelDataT& data)
        : ComponentT(std::type_identity<Regca>{}, data.id)
      {
        using Params = RegcaParameters;
        const Model::ParameterReader reader(data, "Regca");

        this->setComponentBase(reader.readReal(Params::mva).value_or(0.0) * static_cast<RealT>(1.0e6));
        sL_         = reader.readBool(Params::sL).value_or(sL_);
        IL1_        = reader.readReal(Params::IL1).value_or(IL1_);
        VL0_        = reader.readReal(Params::VL0).value_or(VL0_);
        VL1_        = reader.readReal(Params::VL1).value_or(VL1_);
        VA0_        = reader.readReal(Params::VA0).value_or(VA0_);
        VA1_        = reader.readReal(Params::VA1).value_or(VA1_);
        Vhvmax_     = reader.readReal(Params::Vhvmax).value_or(Vhvmax_);
        in_service_ = reader.readBool(Params::in_service).value_or(true);
        u_          = static_cast<RealT>(in_service_);
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Regca<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Regca");
        checks.check(std::isfinite(this->va_component_base_) && this->va_component_base_ > ZERO<RealT>, "mva must be finite and positive");
        checks.check(IL1_ >= ZERO<RealT>, "IL1 must be non-negative");
        checks.check(ZERO<RealT> <= VL0_ && VL0_ < VL1_, "VL0 and VL1 must satisfy 0 <= VL0 < VL1");
        checks.check(ZERO<RealT> <= VA0_ && VA0_ < VA1_ && VA1_ < Vhvmax_, "Voltage limits must satisfy 0 <= VA0 < VA1 < Vhvmax");
        return checks;
      }

      template <typename scalar_type, typename index_type>
      int Regca<scalar_type, index_type>::tagInequality()
      {
        const auto VOLTAGE = static_cast<size_t>(RegcaInternalConstraints::VOLTAGE);
        const auto LVPL    = static_cast<size_t>(RegcaInternalConstraints::LVPL);

        this->tag_[VOLTAGE] = true;
        this->tag_[LVPL]    = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Regca<scalar_type, index_type>::initialize()
      {
        const auto VOLTAGE = static_cast<size_t>(RegcaInternalConstraints::VOLTAGE);
        const auto LVPL    = static_cast<size_t>(RegcaInternalConstraints::LVPL);

        if (!in_service_)
        {
          this->fixVariable(static_cast<IdxT>(InternalVariablesT::IR), ZERO<RealT>);
          this->fixVariable(static_cast<IdxT>(InternalVariablesT::II), ZERO<RealT>);
        }
        this->g_lower_.getData()[VOLTAGE] = VA1_;
        this->g_upper_.getData()[VOLTAGE] = std::nextafter(Vhvmax_, ZERO<RealT>);
        if (sL_)
        {
          this->g_upper_.getData()[LVPL] = ZERO<RealT>;
        }
        return 0;
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] typename Regca<scalar_type, index_type>::ScalarT
      Regca<scalar_type, index_type>::objective(const ScalarT* x, [[maybe_unused]] const ScalarT* external) const
      {
        const auto IR = static_cast<size_t>(RegcaInternalVariables::IR);
        const auto II = static_cast<size_t>(RegcaInternalVariables::II);

        return u_ * this->toComponentBase(x[IR] * x[IR] + x[II] * x[II]);
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      Regca<scalar_type, index_type>::internalConstraints(const ScalarT* x,
                                                          const ScalarT* external,
                                                          ScalarT*       g) const
      {
        const auto IR             = static_cast<size_t>(RegcaInternalVariables::IR);
        const auto II             = static_cast<size_t>(RegcaInternalVariables::II);
        const auto PBR            = static_cast<size_t>(RegcaInternalVariables::PBR);
        const auto QBR            = static_cast<size_t>(RegcaInternalVariables::QBR);
        const auto VR             = static_cast<size_t>(RegcaExternalVariables::VR);
        const auto VI             = static_cast<size_t>(RegcaExternalVariables::VI);
        const auto IPCMD          = static_cast<size_t>(RegcaExternalVariables::IPCMD);
        const auto IQCMD          = static_cast<size_t>(RegcaExternalVariables::IQCMD);
        const auto ACTIVE_POWER   = static_cast<size_t>(RegcaInternalConstraints::ACTIVE_POWER);
        const auto REACTIVE_POWER = static_cast<size_t>(RegcaInternalConstraints::REACTIVE_POWER);
        const auto ACTIVE_CURRENT = static_cast<size_t>(RegcaInternalConstraints::ACTIVE_CURRENT);
        const auto HVRCM          = static_cast<size_t>(RegcaInternalConstraints::HVRCM);
        const auto VOLTAGE        = static_cast<size_t>(RegcaInternalConstraints::VOLTAGE);
        const auto LVPL           = static_cast<size_t>(RegcaInternalConstraints::LVPL);

        const ScalarT v = std::sqrt(external[VR] * external[VR] + external[VI] * external[VI]);

        const ScalarT ip      = this->toComponentBase(external[IPCMD]);
        const ScalarT iq      = this->toComponentBase(external[IQCMD]);
        const ScalarT lvacm   = Math::linseg(v, VA0_, VA1_, ONE<RealT>);
        const ScalarT il      = Math::linseg(v, VL0_, VL1_, IL1_) + KL_ * Math::ramp(v - VL1_);
        const ScalarT iqextra = iq - this->toComponentBase(x[QBR]) / v;

        g[ACTIVE_POWER]   = -x[PBR] + external[VR] * x[IR] + external[VI] * x[II];
        g[REACTIVE_POWER] = -x[QBR] + external[VI] * x[IR] - external[VR] * x[II];
        g[ACTIVE_CURRENT] = -this->toComponentBase(x[PBR]) + v * ip * lvacm;
        g[HVRCM]          = Math::min(iqextra, Vhvmax_ - v);
        g[VOLTAGE]        = v;
        g[LVPL]           = ip - il;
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

        g[DP] = u_ * x[PBR];
        g[DQ] = u_ * x[QBR];
      }

    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
