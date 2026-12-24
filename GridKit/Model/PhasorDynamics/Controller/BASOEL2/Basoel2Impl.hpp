/**
 * @file Basoel2Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the BASOEL2 limiter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/BASOEL2/Basoel2.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/BASOEL2/Basoel2Data.hpp>
#include <GridKit/Model/PhasorDynamics/ModelMath.hpp>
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
       * @brief Construct a BASOEL2 limiter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Basoel2<scalar_type, index_type>::Basoel2(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Basoel2InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Basoel2ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Basoel2CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Basoel2<scalar_type, index_type>::~Basoel2() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Basoel2<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Basoel2SignalOutputs::voel>())
        {
          port.link(&y[VOEL], &indices[VOEL]);
        }
        return 0;
      }

      /**
       * @brief Validate the BASOEL2 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Basoel2<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Basoel2");

        bus_ports_.verify(checks, this->parent_);

        checks.check(OELIn_ >= static_cast<IdxT>(0) && OELIn_ <= static_cast<IdxT>(2), "OELIn must be 0, 1, or 2");
        checks.check(Kp_ > ZERO<RealT>, "Kp must be positive");
        checks.check(OEL3_ > ZERO<RealT> && OEL2_ >= OEL3_ && OEL1_ >= OEL2_, "OEL1, OEL2, and OEL3 must be positive and in decreasing order");
        checks.check(oel_on_ == ZERO<RealT> || OELIn_ != static_cast<IdxT>(0) || ports_.in.template get<Basoel2SignalInputs::efd>().connected(), "efd signal is required when OELIn is 0");
        checks.check(oel_on_ == ZERO<RealT> || OELIn_ != static_cast<IdxT>(1) || ports_.in.template get<Basoel2SignalInputs::ifd>().connected(), "ifd signal is required when OELIn is 1");
        checks.check(oel_on_ == ZERO<RealT> || OELIn_ != static_cast<IdxT>(2) || ports_.in.template get<Basoel2SignalInputs::vfe>().connected(), "vfe signal is required when OELIn is 2");
        checks.check(ports_.out.template get<Basoel2SignalOutputs::voel>().connected(), "voel output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Basoel2<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Basoel2: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT efd{efd_};
        const ScalarT ifd{ifd_};
        const ScalarT vfe{vfe_};
        const ScalarT freq{freq_};
        const ScalarT vref{vref_};

        const ScalarT uf = efd_on_ * efd + ifd_on_ * ifd + vfe_on_ * vfe;

        // Distance beyond a limit at which the sharp limiter is closed to rounding
        const ScalarT closed{static_cast<RealT>(0.01)};
        const ScalarT lim1 = Math::sigmoid(sharp_ * (uf - DROP_ * OEL1_));
        const ScalarT lim2 = Math::sigmoid(sharp_ * (uf - DROP_ * OEL2_));
        const ScalarT lim3 = Math::sigmoid(sharp_ * (uf - DROP_ * OEL3_));

        // Only a disabled limiter can start above a level
        ScalarT timer1 = -closed;
        ScalarT timer2 = -closed;
        ScalarT timer3 = -closed;
        if (lim1 > HALF<RealT>)
        {
          timer1 = TWO<RealT> + closed;
        }
        if (lim2 > HALF<RealT>)
        {
          timer2 = TWO<RealT> + closed;
        }
        if (lim3 > HALF<RealT>)
        {
          timer3 = TWO<RealT> + closed;
        }

        const ScalarT act3{Math::sigmoid(sharp_ * (timer3 - static_cast<RealT>(0.99)))};
        const ScalarT act2{Math::sigmoid(sharp_ * (timer2 - static_cast<RealT>(0.99)))};
        const ScalarT ref2 = OEL1_ + act2 * (OEL2_ - OEL1_);
        const ScalarT iref = ref2 + act3 * (OEL3_ - ref2);
        const ScalarT ef   = Kp_ * (uf - iref);

        ScalarT integral{ZERO<RealT>};
        if (Ki_ > ZERO<RealT> && ef < ZERO<RealT>)
        {
          integral = -closed;
        }
        if (Ki_ > ZERO<RealT> && ef > ZERO<RealT>)
        {
          integral = vref + closed;
        }

        y[OELS] = uf;
        y[XI]   = integral;
        y[FS]   = freq;
        y[X1]   = timer1;
        y[X2]   = timer2;
        y[X3]   = timer3;
        y[VTF]  = ec;
        y[EF]   = ef;
        y[VTOP] = vref;
        y[VOEL] = voel_;

        w[EFD]  = ScalarT{efd_};
        w[IFD]  = ScalarT{ifd_};
        w[VFE]  = ScalarT{vfe_};
        w[FREQ] = ScalarT{freq_};
        w[VREF] = ScalarT{vref_};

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
      int Basoel2<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[OELS] = true;
        tag_[XI]   = true;
        tag_[FS]   = true;
        tag_[X1]   = true;
        tag_[X2]   = true;
        tag_[X3]   = true;
        tag_[VTF]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Basoel2<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Basoel2<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Basoel2<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Basoel2<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Basoel2<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT oels = y[OELS];
        const ScalarT xi   = y[XI];
        const ScalarT fs   = y[FS];
        const ScalarT x1   = y[X1];
        const ScalarT x2   = y[X2];
        const ScalarT x3   = y[X3];
        const ScalarT vtf  = y[VTF];
        const ScalarT ef   = y[EF];
        const ScalarT vtop = y[VTOP];
        const ScalarT voel = y[VOEL];

        const ScalarT oels_dot = yp[OELS];
        const ScalarT xi_dot   = yp[XI];
        const ScalarT fs_dot   = yp[FS];
        const ScalarT x1_dot   = yp[X1];
        const ScalarT x2_dot   = yp[X2];
        const ScalarT x3_dot   = yp[X3];
        const ScalarT vtf_dot  = yp[VTF];

        const ScalarT efd  = w[EFD];
        const ScalarT ifd  = w[IFD];
        const ScalarT vfe  = w[VFE];
        const ScalarT freq = w[FREQ];
        const ScalarT vref = w[VREF];

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);

        const ScalarT uf   = efd_on_ * efd + ifd_on_ * ifd + vfe_on_ * vfe;
        const ScalarT lim1 = Math::sigmoid(sharp_ * (oels - DROP_ * OEL1_));
        const ScalarT lim2 = Math::sigmoid(sharp_ * (oels - DROP_ * OEL2_));
        const ScalarT lim3 = Math::sigmoid(sharp_ * (oels - DROP_ * OEL3_));
        const ScalarT act1 = Math::sigmoid(sharp_ * (x1 - static_cast<RealT>(0.99)));
        const ScalarT act2 = Math::sigmoid(sharp_ * (x2 - static_cast<RealT>(0.99)));
        const ScalarT act3 = Math::sigmoid(sharp_ * (x3 - static_cast<RealT>(0.99)));
        const ScalarT ref2 = OEL1_ + act2 * (OEL2_ - OEL1_);
        const ScalarT iref = ref2 + act3 * (OEL3_ - ref2);
        const ScalarT gate = oel_on_ * (ONE<RealT> - (ONE<RealT> - act1) * (ONE<RealT> - act2) * (ONE<RealT> - act3));
        const ScalarT vlim = Math::min(Math::ramp(ef + xi), vtop);
        const ScalarT vhz  = vhz_on_ * Math::min(Math::max(KVHz_ * fs, VHzmin_) - vtf, ZERO<RealT>);

        f[OELS] = -oels_dot + (uf - oels) / TRoel_;
        f[XI]   = -xi_dot + Ki_ * integratorRate(xi, ef, vtop);
        f[FS]   = -fs_dot + (freq - fs) / TRVHz_;
        f[X1]   = -x1_dot + sharpAntiwindup<ScalarT>(x1, (TWO<RealT> * lim1 - ONE<RealT>) / Tsum1_, ZERO<RealT>, TWO<RealT>);
        f[X2]   = -x2_dot + sharpAntiwindup<ScalarT>(x2, (TWO<RealT> * lim2 - ONE<RealT>) / Tsum2_, ZERO<RealT>, TWO<RealT>);
        f[X3]   = -x3_dot + sharpAntiwindup<ScalarT>(x3, (TWO<RealT> * lim3 - ONE<RealT>) / Tsum3_, ZERO<RealT>, TWO<RealT>);
        f[VTF]  = -vtf_dot + (ec - vtf) / Tm_;
        f[EF]   = -ef + Kp_ * (oels - iref);
        f[VTOP] = -vtop + vref;
        f[VOEL] = -voel + vhz - gate * vlim;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Smooth anti-windup derivative between 0 and a signal
       *
       * Same rule as sharpAntiwindup<ScalarT>() with a variable upper limit.
       *
       * @param[in] x Limited state.
       * @param[in] f Unconstrained derivative of @p x.
       * @param[in] upper Upper limit.
       * @return Anti-windup-limited derivative.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Basoel2<scalar_type, index_type>::integratorRate(ScalarT x, ScalarT f, ScalarT upper)
      {
        const RealT   sharp = static_cast<RealT>(15.0);
        const ScalarT above = Math::sigmoid(sharp * x);
        const ScalarT below = Math::sigmoid(sharp * (upper - x));
        return (above * below + (ONE<RealT> - below) * Math::sigmoid(-sharp * f) + (ONE<RealT> - above) * Math::sigmoid(sharp * f)) * f;
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Basoel2<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Basoel2");
        const Model::ParameterReader    reader(data, "Basoel2");

        voel_ = initial_values.requireReal(InitialValue::voel);
        efd_  = initial_values.readReal(InitialValue::efd).value_or(efd_);
        ifd_  = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vfe_  = initial_values.readReal(InitialValue::vfe).value_or(vfe_);
        freq_ = initial_values.readReal(InitialValue::freq).value_or(freq_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);

        OELFlag_ = reader.readInteger(Params::OELFlag).value_or(OELFlag_);
        VHzFlag_ = reader.readInteger(Params::VHzFlag).value_or(VHzFlag_);
        OELIn_   = reader.readInteger(Params::OELIn).value_or(OELIn_);
        TRoel_   = reader.readNonNegative(Params::TRoel).value_or(TRoel_);
        Kp_      = reader.readReal(Params::Kp).value_or(Kp_);
        Ki_      = reader.readNonNegative(Params::Ki).value_or(Ki_);
        OEL1_    = reader.readReal(Params::OEL1).value_or(OEL1_);
        OET1_    = reader.readNonNegative(Params::OET1).value_or(OET1_);
        OEL2_    = reader.readReal(Params::OEL2).value_or(OEL2_);
        OET2_    = reader.readNonNegative(Params::OET2).value_or(OET2_);
        OEL3_    = reader.readReal(Params::OEL3).value_or(OEL3_);
        OET3_    = reader.readNonNegative(Params::OET3).value_or(OET3_);
        TRVHz_   = reader.readNonNegative(Params::TRVHz).value_or(TRVHz_);
        KVHz_    = reader.readReal(Params::KVHz).value_or(KVHz_);
        VHzmin_  = reader.readReal(Params::VHzmin).value_or(VHzmin_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Basoel2<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::voel, [this]
                      { return y_.getData()[VOEL]; });
        monitor_->set(Variable::oelsens, [this]
                      { return y_.getData()[OELS]; });
        monitor_->set(Variable::oel1timer, [this]
                      { return y_.getData()[X1]; });
        monitor_->set(Variable::oel2timer, [this]
                      { return y_.getData()[X2]; });
        monitor_->set(Variable::oel3timer, [this]
                      { return y_.getData()[X3]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Basoel2<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<BASOEL2_MANIFEST>({&TRoel_, &OET1_, &TRVHz_});

        if (OELIn_ == static_cast<IdxT>(0))
        {
          efd_on_ = ONE<RealT>;
        }
        if (OELIn_ == static_cast<IdxT>(1))
        {
          ifd_on_ = ONE<RealT>;
        }
        if (OELIn_ == static_cast<IdxT>(2))
        {
          vfe_on_ = ONE<RealT>;
        }
        if (OELFlag_ != static_cast<IdxT>(0))
        {
          oel_on_ = ONE<RealT>;
        }
        if (VHzFlag_ != static_cast<IdxT>(0))
        {
          vhz_on_ = ONE<RealT>;
        }
        Tsum1_ = OET1_;
        Tsum2_ = OET1_ + OET2_;
        Tsum3_ = OET1_ + OET2_ + OET3_;
        DROP_  = static_cast<RealT>(0.999);
        sharp_ = static_cast<RealT>(15.0);
        Tm_    = static_cast<RealT>(1.0e-3);
      }

    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
