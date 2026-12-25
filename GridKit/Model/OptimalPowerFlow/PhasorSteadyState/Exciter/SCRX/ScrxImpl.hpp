/**
 * @file ScrxImpl.hpp
 * @brief Definition of the steady state of Scrx.
 */

#pragma once

#include <cmath>
#include <type_traits>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Exciter/SCRX/Scrx.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      template <typename scalar_type, typename index_type>
      Scrx<scalar_type, index_type>::Scrx(const ModelDataT& data)
        : ComponentT(std::type_identity<Scrx>{}, data.id)
      {
        using Params = ScrxParameters;
        const Model::ParameterReader reader(data, "Scrx");

        K_            = reader.readReal(Params::K).value_or(K_);
        Te_           = reader.readNonNegative(Params::Te).value_or(Te_);
        Efdmin_       = reader.readReal(Params::Efdmin).value_or(Efdmin_);
        Efdmax_       = reader.readReal(Params::Efdmax).value_or(Efdmax_);
        Cswitch_      = reader.readReal(Params::Cswitch).value_or(Cswitch_);
        uel_on_       = static_cast<RealT>(data.signal_inputs.contains(ScrxSignalInputs::vuel));
        oel_on_       = static_cast<RealT>(data.signal_inputs.contains(ScrxSignalInputs::voel));
        ec_connected_ = data.signal_inputs.contains(ScrxSignalInputs::ec);
        et_connected_ = data.signal_inputs.contains(ScrxSignalInputs::et);
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Scrx<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Scrx");
        checks.check(K_ != ZERO<RealT>, "K must be nonzero");
        checks.check(Efdmin_ < Efdmax_, "Efdmin must be less than Efdmax");
        checks.check(Cswitch_ == ZERO<RealT> || Cswitch_ == ONE<RealT>, "Cswitch must be 0 or 1");
        return checks;
      }

      template <typename scalar_type, typename index_type>
      int Scrx<scalar_type, index_type>::tagInequality()
      {
        const auto COMPENSATED = static_cast<size_t>(ScrxInternalConstraints::COMPENSATED);
        const auto TERMINAL    = static_cast<size_t>(ScrxInternalConstraints::TERMINAL);

        // A connected voltage replaces the bus measurement.
        this->tag_[COMPENSATED] = ec_connected_;
        this->tag_[TERMINAL]    = et_connected_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Scrx<scalar_type, index_type>::initialize()
      {
        const auto EFDP = static_cast<size_t>(ScrxInternalVariables::EFDP);

        this->x_lower_.getData()[EFDP] = Efdmin_;
        this->x_upper_.getData()[EFDP] = Efdmax_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      Scrx<scalar_type, index_type>::internalConstraints(const ScalarT* x,
                                                         const ScalarT* external,
                                                         ScalarT*       g) const
      {
        const auto EFD         = static_cast<size_t>(ScrxInternalVariables::EFD);
        const auto EFDP        = static_cast<size_t>(ScrxInternalVariables::EFDP);
        const auto DRIVE       = static_cast<size_t>(ScrxInternalVariables::DRIVE);
        const auto VR          = static_cast<size_t>(ScrxExternalVariables::VR);
        const auto VI          = static_cast<size_t>(ScrxExternalVariables::VI);
        const auto EC          = static_cast<size_t>(ScrxExternalVariables::EC);
        const auto ET          = static_cast<size_t>(ScrxExternalVariables::ET);
        const auto VREF        = static_cast<size_t>(ScrxExternalVariables::VREF);
        const auto VUEL        = static_cast<size_t>(ScrxExternalVariables::VUEL);
        const auto VS          = static_cast<size_t>(ScrxExternalVariables::VS);
        const auto VOEL        = static_cast<size_t>(ScrxExternalVariables::VOEL);
        const auto FIELD       = static_cast<size_t>(ScrxInternalConstraints::FIELD);
        const auto REGULATOR   = static_cast<size_t>(ScrxInternalConstraints::REGULATOR);
        const auto REFERENCE   = static_cast<size_t>(ScrxInternalConstraints::REFERENCE);
        const auto COMPENSATED = static_cast<size_t>(ScrxInternalConstraints::COMPENSATED);
        const auto TERMINAL    = static_cast<size_t>(ScrxInternalConstraints::TERMINAL);

        const ScalarT v = std::sqrt(external[VR] * external[VR] + external[VI] * external[VI]);

        const ScalarT msrc  = (ONE<RealT> - Cswitch_) * external[ET] + Cswitch_;
        const ScalarT ev    = external[VREF] + external[VS] + uel_on_ * external[VUEL] + oel_on_ * external[VOEL] - external[EC];
        const ScalarT drive = x[DRIVE];
        g[REFERENCE]        = -drive + K_ * ev;

        g[FIELD]       = -x[EFD] + msrc * x[EFDP];
        g[REGULATOR]   = -x[EFDP] + static_cast<RealT>(Te_ > ZERO<RealT>) * drive + static_cast<RealT>(Te_ == ZERO<RealT>) * Math::clamp(drive, Efdmin_, Efdmax_);
        g[COMPENSATED] = -external[EC] + v;
        g[TERMINAL]    = -external[ET] + v;
      }

    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
