/**
 * @file Scl1cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the SCL1C limiter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/SCL1C/Scl1c.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/SCL1C/Scl1cData.hpp>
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
       * @brief Construct a SCL1C limiter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Scl1c<scalar_type, index_type>::Scl1c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Scl1cInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Scl1cExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Scl1cCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Scl1c<scalar_type, index_type>::~Scl1c() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Scl1c<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Scl1cSignalOutputs::vscl>())
        {
          port.link(&y[VSCL], &indices[VSCL]);
        }
        return 0;
      }

      /**
       * @brief Validate the SCL1C configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Scl1c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Scl1c");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(SW1_ == static_cast<IdxT>(1) || SW1_ == static_cast<IdxT>(2), "SW1 must be 1 or 2");
        checks.check(SW1_ == static_cast<IdxT>(1) || SW2_ != static_cast<IdxT>(0) || TDSCL_ == ZERO<RealT>, "TDSCL must be 0 when SW1 is 2 and SW2 is 0");
        checks.check(ISCLim_ > ZERO<RealT> && K_ > ZERO<RealT>, "ISCLim and K must be positive");
        checks.check(KPoex_ + KIoex_ > ZERO<RealT> && KPuex_ + KIuex_ > ZERO<RealT>, "Each branch must have a positive gain");
        checks.check(VSCLmin_ <= ZERO<RealT> && VSCLmax_ > ZERO<RealT>, "VSCLmin must be at most 0 and VSCLmax must be positive");
        checks.check(ports_.out.template get<Scl1cSignalOutputs::vscl>().connected(), "vscl output signal must be assigned");
        checks.check(ports_.in.template get<Scl1cSignalInputs::ir>().connected(), "ir input signal must be assigned");
        checks.check(ports_.in.template get<Scl1cSignalInputs::ii>().connected(), "ii input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Scl1c<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Scl1c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT vtr = w[VR];
        const ScalarT vti = w[VI];
        const ScalarT ec  = std::sqrt(vtr * vtr + vti * vti);
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};

        const ScalarT iq    = (vti * ir - vtr * ii) / ec;
        const ScalarT it    = std::sqrt(ir * ir + ii * ii + Imin_ * Imin_);
        const ScalarT itinv = std::sqrt(ir * ir + ii * ii + Imin_ * Imin_);
        const ScalarT qtf   = vti * ir - vtr * ii;
        const ScalarT iserr = signedPower(it) - ISCLim_;
        const ScalarT act   = Math::above((ONE<RealT> - inv_on_) * iserr + inv_on_ * (itinv - ISCLim_), ZERO<RealT>);
        const ScalarT iqk   = signedPower(iq);
        const ScalarT eoex  = (ONE<RealT> - q_on_) * Math::min(iqk - IQmin_, iserr) + q_on_ * act * iserr * Math::above(qtf, VSCLdb_);
        const ScalarT euex  = (ONE<RealT> - q_on_) * Math::min(-iqk - IQmin_, iserr) + q_on_ * act * iserr * Math::above(-qtf, VSCLdb_);

        // Distance beyond a limit at which the sharp limiter is closed to rounding
        const ScalarT closed{static_cast<RealT>(0.01)};
        // Remainder of a smooth comparison that counts as zero
        const ScalarT residue{static_cast<RealT>(1.0e-5)};

        ScalarT xoex{ZERO<RealT>};
        if (KIoex_ > ZERO<RealT> && (q_on_ == ZERO<RealT> || eoex < -residue))
        {
          xoex = VSCLmin_ - closed - KPoex_ * eoex;
        }

        const ScalarT uoex = KPoex_ * eoex + xoex;

        ScalarT xuex{ZERO<RealT>};
        if (KIuex_ > ZERO<RealT> && (q_on_ == ZERO<RealT> || euex < -residue))
        {
          xuex = VSCLmin_ - closed - KPuex_ * euex;
        }

        const ScalarT uuex = KPuex_ * euex + xuex;

        y[IQ]    = iq;
        y[IT]    = it;
        y[ITINV] = itinv;
        y[XOEX]  = xoex;
        y[XUEX]  = xuex;
        y[QTF]   = qtf;
        y[EOEX]  = eoex;
        y[EUEX]  = euex;
        y[VOEX]  = sharpClamp(uoex, ZERO<RealT>, VSCLmax_);
        y[VUEX]  = sharpClamp(uuex, ZERO<RealT>, VSCLmax_);
        y[VSCL]  = vscl_;

        w[IR] = ScalarT{ir_};
        w[II] = ScalarT{ii_};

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
      int Scl1c<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[IQ]    = true;
        tag_[IT]    = true;
        tag_[ITINV] = true;
        tag_[XOEX]  = true;
        tag_[XUEX]  = true;
        tag_[QTF]   = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Scl1c<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Scl1c<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Scl1c<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Scl1c<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Scl1c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT iq    = y[IQ];
        const ScalarT it    = y[IT];
        const ScalarT itinv = y[ITINV];
        const ScalarT xoex  = y[XOEX];
        const ScalarT xuex  = y[XUEX];
        const ScalarT qtf   = y[QTF];
        const ScalarT eoex  = y[EOEX];
        const ScalarT euex  = y[EUEX];
        const ScalarT voex  = y[VOEX];
        const ScalarT vuex  = y[VUEX];
        const ScalarT vscl  = y[VSCL];

        const ScalarT iq_dot    = yp[IQ];
        const ScalarT it_dot    = yp[IT];
        const ScalarT itinv_dot = yp[ITINV];
        const ScalarT xoex_dot  = yp[XOEX];
        const ScalarT xuex_dot  = yp[XUEX];
        const ScalarT qtf_dot   = yp[QTF];

        const ScalarT ir = this->toComponentBase(w[IR]);
        const ScalarT ii = this->toComponentBase(w[II]);

        const ScalarT ec  = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vtr = w[VR];
        const ScalarT vti = w[VI];

        const ScalarT iqk   = signedPower(iq);
        const ScalarT iserr = signedPower(it) - ISCLim_;
        const ScalarT act   = Math::above((ONE<RealT> - inv_on_) * iserr + inv_on_ * (itinv - ISCLim_), ZERO<RealT>);
        const ScalarT uoex  = KPoex_ * eoex + xoex;
        const ScalarT uuex  = KPuex_ * euex + xuex;

        f[IQ]    = -iq_dot + ((vti * ir - vtr * ii) / ec - iq) / TQSL_;
        f[IT]    = -it_dot + (std::sqrt(ir * ir + ii * ii + Imin_ * Imin_) - it) / TIT_;
        f[ITINV] = -itinv_dot + (std::sqrt(ir * ir + ii * ii + Imin_ * Imin_) - itinv) / TINV_;
        f[XOEX]  = -xoex_dot + KIoex_ * sharpAntiwindup<ScalarT>(uoex, eoex, VSCLmin_, VSCLmax_);
        f[XUEX]  = -xuex_dot + KIuex_ * sharpAntiwindup<ScalarT>(uuex, euex, VSCLmin_, VSCLmax_);
        f[QTF]   = -qtf_dot + (vti * ir - vtr * ii - qtf) / Tq_;
        f[EOEX]  = -eoex + (ONE<RealT> - q_on_) * Math::min(iqk - IQmin_, iserr) + q_on_ * act * iserr * Math::above(qtf, VSCLdb_);
        f[EUEX]  = -euex + (ONE<RealT> - q_on_) * Math::min(-iqk - IQmin_, iserr) + q_on_ * act * iserr * Math::above(-qtf, VSCLdb_);
        f[VOEX]  = -voex + sharpClamp(uoex, ZERO<RealT>, VSCLmax_);
        f[VUEX]  = -vuex + sharpClamp(uuex, ZERO<RealT>, VSCLmax_);
        f[VSCL]  = -vscl + vuex - voex;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Raise a current to the exponent K and keep its sign
       *
       * @param[in] u Current.
       * @return Current to the power K with the sign of the current.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Scl1c<scalar_type, index_type>::signedPower(ScalarT u) const
      {
        const ScalarT magnitude = std::sqrt(u * u + Imin_ * Imin_);
        return u * std::exp((K_ - ONE<RealT>) *std::log(magnitude));
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Scl1c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Scl1c");
        const Model::ParameterReader    reader(data, "Scl1c");

        vscl_ = initial_values.requireReal(InitialValue::vscl);
        ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);

        mva_     = reader.readReal(Params::mva).value_or(mva_);
        ISCLim_  = reader.readReal(Params::ISCLim).value_or(ISCLim_);
        TIT_     = reader.readNonNegative(Params::TIT).value_or(TIT_);
        K_       = reader.readReal(Params::K).value_or(K_);
        TQSL_    = reader.readNonNegative(Params::TQSL).value_or(TQSL_);
        IQmin_   = reader.readNonNegative(Params::IQmin).value_or(IQmin_);
        VSCLdb_  = reader.readNonNegative(Params::VSCLdb).value_or(VSCLdb_);
        TINV_    = reader.readNonNegative(Params::TINV).value_or(TINV_);
        TDSCL_   = reader.readNonNegative(Params::TDSCL).value_or(TDSCL_);
        SW1_     = reader.readInteger(Params::SW1).value_or(SW1_);
        SW2_     = reader.readInteger(Params::SW2).value_or(SW2_);
        KPoex_   = reader.readNonNegative(Params::KPoex).value_or(KPoex_);
        KIoex_   = reader.readNonNegative(Params::KIoex).value_or(KIoex_);
        KPuex_   = reader.readNonNegative(Params::KPuex).value_or(KPuex_);
        KIuex_   = reader.readNonNegative(Params::KIuex).value_or(KIuex_);
        VSCLmax_ = reader.readReal(Params::VSCLmax).value_or(VSCLmax_);
        VSCLmin_ = reader.readReal(Params::VSCLmin).value_or(VSCLmin_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Scl1c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vscl, [this]
                      { return y_.getData()[VSCL]; });
        monitor_->set(Variable::voex, [this]
                      { return y_.getData()[VOEX]; });
        monitor_->set(Variable::vuex, [this]
                      { return y_.getData()[VUEX]; });
        monitor_->set(Variable::it, [this]
                      { return y_.getData()[IT]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Scl1c<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<SCL1C_MANIFEST>({&TIT_, &TQSL_, &TINV_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (SW1_ == static_cast<IdxT>(2))
        {
          q_on_ = ONE<RealT>;
        }
        if (SW2_ != static_cast<IdxT>(0))
        {
          inv_on_ = ONE<RealT>;
        }
        Imin_ = static_cast<RealT>(1.0e-3);
        Tq_   = static_cast<RealT>(1.0e-3);
      }

    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
