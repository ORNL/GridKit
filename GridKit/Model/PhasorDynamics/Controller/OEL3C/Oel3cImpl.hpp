/**
 * @file Oel3cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the OEL3C limiter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL3C/Oel3c.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL3C/Oel3cData.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a OEL3C limiter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Oel3c<scalar_type, index_type>::Oel3c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Oel3cInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Oel3cExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Oel3cCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Oel3c<scalar_type, index_type>::~Oel3c() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Oel3c<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Oel3cSignalOutputs::voel>())
        {
          port.link(&y[VOEL], &indices[VOEL]);
        }
        return 0;
      }

      /**
       * @brief Validate the OEL3C configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Oel3c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Oel3c");

        checks.check(OELInput_ >= static_cast<IdxT>(0) && OELInput_ <= static_cast<IdxT>(2), "OELInput must be 0, 1, or 2");
        checks.check(K1_ >= static_cast<IdxT>(1) && K1_ <= static_cast<IdxT>(4), "K1 must be 1, 2, 3, or 4");
        checks.check(ITFpu_ > ZERO<RealT> && Kscale_ > ZERO<RealT> && Koel_ > ZERO<RealT>, "ITFpu, Kscale, and Koel must be positive");
        checks.check(VOELmin1_ < ZERO<RealT> && VOELmin2_ < ZERO<RealT>, "VOELmin1 and VOELmin2 must be negative");
        checks.check(OELInput_ != static_cast<IdxT>(0) || ports_.in.template get<Oel3cSignalInputs::ifd>().connected(), "ifd signal is required when OELInput is 0");
        checks.check(OELInput_ != static_cast<IdxT>(1) || ports_.in.template get<Oel3cSignalInputs::efd>().connected(), "efd signal is required when OELInput is 1");
        checks.check(OELInput_ != static_cast<IdxT>(2) || ports_.in.template get<Oel3cSignalInputs::vfe>().connected(), "vfe signal is required when OELInput is 2");
        checks.check(ports_.out.template get<Oel3cSignalOutputs::voel>().connected(), "voel output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Oel3c<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Oel3c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT ifd{ifd_};
        const ScalarT efd{efd_};
        const ScalarT vfe{vfe_};

        const ScalarT uf  = ifd_on_ * ifd + efd_on_ * efd + vfe_on_ * vfe;
        const ScalarT xtf = Kscale_ * uf;

        // Distance beyond a limit at which the smooth limiter is closed to rounding
        const ScalarT closed{static_cast<RealT>(36.0) / Math::MU<RealT>};

        y[XTF]   = xtf;
        y[VIOEL] = VOELmax1_ + closed;
        y[EF]    = Koel_ * (powerK1(static_cast<ScalarT>(ITFpu_)) - powerK1(xtf));
        y[VOEL]  = voel_;

        w[IFD] = ScalarT{ifd_};
        w[EFD] = ScalarT{efd_};
        w[VFE] = ScalarT{vfe_};

        w_.setDataUpdated();
        y_.setDataUpdated();
        yp_.setToConst(static_cast<ScalarT>(ZERO<RealT>));

        // For DependencyTracking::Variable, set variable numbers
        if constexpr (std::is_same_v<scalar_type, DependencyTracking::Variable>)
        {
          this->initializeDependencyTrackingVariableNumbers();
        }

        return 0;
      }

      /**
       * @brief Identify the differential variables
       */
      template <typename scalar_type, typename index_type>
      int Oel3c<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XTF]   = true;
        tag_[VIOEL] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Oel3c<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Oel3c<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Oel3c<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Oel3c<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Oel3c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xtf   = y[XTF];
        const ScalarT vioel = y[VIOEL];
        const ScalarT ef    = y[EF];
        const ScalarT voel  = y[VOEL];

        const ScalarT xtf_dot   = yp[XTF];
        const ScalarT vioel_dot = yp[VIOEL];

        const ScalarT ifd = w[IFD];
        const ScalarT efd = w[EFD];
        const ScalarT vfe = w[VFE];

        const ScalarT uf  = ifd_on_ * ifd + efd_on_ * efd + vfe_on_ * vfe;
        const ScalarT sw1 = Math::below(vioel, ZERO<RealT>);
        const ScalarT vi  = vioel + cap_on_ * (Math::min(vioel, VOELmax1_) - vioel);

        f[XTF]   = -xtf_dot + (Kscale_ * uf - xtf) / TF_;
        f[VIOEL] = -vioel_dot + Math::antiwindup(vioel, ef, VOELmin1_, VOELmax1_) / Toel_;
        f[EF]    = -ef + Koel_ * (powerK1(static_cast<ScalarT>(ITFpu_)) - powerK1(xtf));
        f[VOEL]  = -voel + Math::clamp(vi + KPoel_ * sw1 * ef, VOELmin2_, VOELmax2_);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Raise a signal to the integer exponent K1
       *
       * @param[in] u Signal.
       * @return Signal to the power K1.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Oel3c<scalar_type, index_type>::powerK1(ScalarT u) const
      {
        const ScalarT du = u - ONE<RealT>;
        return u * (ONE<RealT> + k2_ * du) * (ONE<RealT> + k3_ * du) * (ONE<RealT> + k4_ * du);
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Oel3c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Oel3c");
        const Model::ParameterReader    reader(data, "Oel3c");

        voel_ = initial_values.requireReal(InitialValue::voel);
        ifd_  = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        efd_  = initial_values.readReal(InitialValue::efd).value_or(efd_);
        vfe_  = initial_values.readReal(InitialValue::vfe).value_or(vfe_);

        OELInput_ = reader.readInteger(Params::OELInput).value_or(OELInput_);
        ITFpu_    = reader.readReal(Params::ITFpu).value_or(ITFpu_);
        Kscale_   = reader.readReal(Params::Kscale).value_or(Kscale_);
        TF_       = reader.readNonNegative(Params::TF).value_or(TF_);
        K1_       = reader.readInteger(Params::K1).value_or(K1_);
        Koel_     = reader.readReal(Params::Koel).value_or(Koel_);
        Toel_     = reader.readNonNegative(Params::Toel).value_or(Toel_);
        KPoel_    = reader.readNonNegative(Params::KPoel).value_or(KPoel_);
        VOELmax1_ = reader.readNonNegative(Params::VOELmax1).value_or(VOELmax1_);
        VOELmin1_ = reader.readReal(Params::VOELmin1).value_or(VOELmin1_);
        VOELmax2_ = reader.readNonNegative(Params::VOELmax2).value_or(VOELmax2_);
        VOELmin2_ = reader.readReal(Params::VOELmin2).value_or(VOELmin2_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Oel3c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::voel, [this]
                      { return y_.getData()[VOEL]; });
        monitor_->set(Variable::vioel, [this]
                      { return y_.getData()[VIOEL]; });
        monitor_->set(Variable::ef, [this]
                      { return y_.getData()[EF]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Oel3c<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<OEL3C_MANIFEST>({&TF_, &Toel_});

        if (OELInput_ == static_cast<IdxT>(0))
        {
          ifd_on_ = ONE<RealT>;
        }
        if (OELInput_ == static_cast<IdxT>(1))
        {
          efd_on_ = ONE<RealT>;
        }
        if (OELInput_ == static_cast<IdxT>(2))
        {
          vfe_on_ = ONE<RealT>;
        }
        if (K1_ >= static_cast<IdxT>(2))
        {
          k2_ = ONE<RealT>;
        }
        if (K1_ >= static_cast<IdxT>(3))
        {
          k3_ = ONE<RealT>;
        }
        if (K1_ >= static_cast<IdxT>(4))
        {
          k4_ = ONE<RealT>;
        }
        if (VOELmax1_ < VOELmax2_)
        {
          cap_on_ = ONE<RealT>;
        }
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
