/**
 * @file CbestImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the CBEST converter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CBEST/Cbest.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CBEST/CbestData.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a CBEST converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Cbest<scalar_type, index_type>::Cbest(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<CbestInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<CbestExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<CbestCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Cbest<scalar_type, index_type>::~Cbest() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Cbest<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<CbestSignalOutputs::ir>())
        {
          port.link(&y[Y_IR], &indices[Y_IR]);
        }
        if (auto port = ports_.out.template get<CbestSignalOutputs::ii>())
        {
          port.link(&y[Y_II], &indices[Y_II]);
        }
        if (auto port = ports_.out.template get<CbestSignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &indices[PBR]);
        }
        if (auto port = ports_.out.template get<CbestSignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &indices[QBR]);
        }
        return 0;
      }

      /**
       * @brief Validate the CBEST configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Cbest<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Cbest");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Pmax_ > ZERO<RealT>, "Pmax must be positive");
        checks.check(OutEff_ >= ONE<RealT>, "OutEff must be at least 1");
        checks.check(InEff_ >= ZERO<RealT> && InEff_ <= ONE<RealT>, "InEff must be in [0, 1]");
        checks.check(Iacmaxpu_ > ZERO<RealT>, "Iacmaxpu must be positive");
        checks.check(Kavr_ > ZERO<RealT>, "Kavr must be positive");
        checks.check(Vmin_ < ZERO<RealT> && Vmax_ > ZERO<RealT>, "Vmin must be negative and Vmax positive");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Cbest<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Cbest: cannot initialize with invalid configuration\n";
          return 1;
        }
        if (!in_service_)
        {
          return this->initializeOutOfService();
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT qbr{qbranch_};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT paux{this->toComponentBase(paux_)};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};

        const ScalarT plim = Iacmaxpu_ * ec;
        const ScalarT pac  = Math::min(Math::max(Math::clamp(pref + paux, -Pmax_, Pmax_), -plim), plim);
        const ScalarT ip   = pac / ec;
        const ScalarT ipl  = Math::clamp(ip, -Iacmaxpu_, Iacmaxpu_);
        const ScalarT iq   = this->toComponentBase(qbr / ec);
        const ScalarT verr = vref - ec + vs - Droop_ * iq;

        y[X1]    = verr;
        y[X2]    = verr;
        y[IQ]    = iq;
        y[EOUT]  = ZERO<RealT>;
        y[EIN]   = ZERO<RealT>;
        y[PAC]   = pac;
        y[IQMAX] = std::sqrt(Math::max(Iacmaxpu_ * Iacmaxpu_ - ipl * ipl, ZERO<RealT>));
        y[Y_IR]  = ir_;
        y[Y_II]  = ii_;
        y[PBR]   = pbranch_;
        y[QBR]   = qbranch_;

        w[PREF] = ScalarT{pref_};
        w[PAUX] = ScalarT{paux_};
        w[VREF] = ScalarT{vref_};
        w[VS]   = ScalarT{vs_};

        w_.setDataUpdated();
        auto* h = h_.getData();
        h[H_IR] = y[Y_IR];
        h[H_II] = y[Y_II];
        h_.setDataUpdated();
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
      int Cbest<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1]   = in_service_;
        tag_[X2]   = in_service_;
        tag_[IQ]   = in_service_;
        tag_[EOUT] = in_service_;
        tag_[EIN]  = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Cbest<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        auto*       h_indices = h_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        bus.setCurrentIndices(&h_indices[H_IR], &h_.getData()[H_IR]);
        h_indices_.setDataUpdated();
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Cbest<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Cbest<scalar_type, index_type>::scatter()
      {
        const auto* h   = h_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        if (bus.canScatter())
        {
          bus->Ir() += h[H_IR];
          bus->Ii() += h[H_II];
        }
      }

      template <typename scalar_type, typename index_type>
      int Cbest<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Cbest<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Cbest<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        if (!in_service_)
        {
          return this->evaluateOutOfService(y, f);
        }

        const ScalarT x1    = y[X1];
        const ScalarT x2    = y[X2];
        const ScalarT iq    = y[IQ];
        const ScalarT pac   = y[PAC];
        const ScalarT iqmax = y[IQMAX];
        const ScalarT ir    = y[Y_IR];
        const ScalarT ii    = y[Y_II];
        const ScalarT pbr   = y[PBR];
        const ScalarT qbr   = y[QBR];

        const ScalarT x1_dot   = yp[X1];
        const ScalarT x2_dot   = yp[X2];
        const ScalarT iq_dot   = yp[IQ];
        const ScalarT eout_dot = yp[EOUT];
        const ScalarT ein_dot  = yp[EIN];

        const ScalarT pref = this->toComponentBase(w[PREF]);
        const ScalarT paux = this->toComponentBase(w[PAUX]);
        const ScalarT vref = w[VREF];
        const ScalarT vs   = w[VS];

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];

        const ScalarT plim     = Iacmaxpu_ * ec;
        const ScalarT ip       = pac / ec;
        const ScalarT ipl      = Math::clamp(ip, -Iacmaxpu_, Iacmaxpu_);
        const ScalarT verr     = vref - ec + vs - Droop_ * iq;
        const ScalarT y1       = Math::leadlag(verr, x1, T1_, T3_);
        const ScalarT y2       = Math::clamp(Math::leadlag(y1, x2, T2_, T4_), Vmin_, Vmax_);
        const ScalarT rate_max = (iqmax - iq) / TIME_CONSTANT_MINIMUM<RealT>;
        const ScalarT rate_min = (-iqmax - iq) / TIME_CONSTANT_MINIMUM<RealT>;

        f[X1]    = -x1_dot + (verr - x1) / T3_;
        f[X2]    = -x2_dot + (y1 - x2) / T4_;
        f[IQ]    = -iq_dot + Math::min(Math::max(Kavr_ * y2, rate_min), rate_max);
        f[EOUT]  = -eout_dot + OutEff_ * pbr * Math::above(pbr, ZERO<RealT>);
        f[EIN]   = -ein_dot + InEff_ * pbr * Math::below(pbr, ZERO<RealT>);
        f[PAC]   = -pac + Math::min(Math::max(Math::clamp(pref + paux, -Pmax_, Pmax_), -plim), plim);
        f[IQMAX] = -iqmax + std::sqrt(Math::max(Iacmaxpu_ * Iacmaxpu_ - ipl * ipl, ZERO<RealT>));
        f[Y_IR]  = -this->toComponentBase(ec * ir) + vr * ip + vi * iq;
        f[Y_II]  = -this->toComponentBase(ec * ii) + vi * ip - vr * iq;
        f[PBR]   = -pbr + vr * ir + vi * ii;
        f[QBR]   = -qbr + vi * ir - vr * ii;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Cbest<scalar_type, index_type>::evaluateCouplingResidual(
          const ScalarT* y,
          const ScalarT*,
          const ScalarT*,
          ScalarT* h)
      {
        h[H_IR] = in_service_ ? y[Y_IR] : ScalarT{0};
        h[H_II] = in_service_ ? y[Y_II] : ScalarT{0};
        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Cbest<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Cbest");
        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        const Model::ParameterReader reader(data, "Cbest");

        ir_      = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
        ii_      = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
        pbranch_ = initial_values.requireReal(InitialValue::pbranch);
        qbranch_ = initial_values.requireReal(InitialValue::qbranch);
        pref_    = initial_values.readReal(InitialValue::pref).value_or(pref_);
        paux_    = initial_values.readReal(InitialValue::paux).value_or(paux_);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_      = initial_values.readReal(InitialValue::vs).value_or(vs_);

        mva_      = reader.readReal(Params::mva).value_or(mva_);
        Pmax_     = reader.readReal(Params::Pmax).value_or(Pmax_);
        OutEff_   = reader.readReal(Params::OutEff).value_or(OutEff_);
        InEff_    = reader.readReal(Params::InEff).value_or(InEff_);
        Iacmaxpu_ = reader.readReal(Params::Iacmaxpu).value_or(Iacmaxpu_);
        Kavr_     = reader.readReal(Params::Kavr).value_or(Kavr_);
        T1_       = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_       = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_       = reader.readNonNegative(Params::T3).value_or(T3_);
        T4_       = reader.readNonNegative(Params::T4).value_or(T4_);
        Vmax_     = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_     = reader.readReal(Params::Vmin).value_or(Vmin_);
        Droop_    = reader.readNonNegative(Params::Droop).value_or(Droop_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Cbest<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[Y_IR]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[Y_II]; });
        monitor_->set(Variable::p, [this]
                      { return y_.getData()[PBR]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[QBR]; });
        monitor_->set(Variable::e, [this]
                      { return y_.getData()[EOUT] + y_.getData()[EIN]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Cbest<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<CBEST_MANIFEST>({&T3_, &T4_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }

    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
