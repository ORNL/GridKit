/**
 * @file Svsmo1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the SVSMO1 converter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/SVSMO1/Svsmo1.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/SVSMO1/Svsmo1Data.hpp>
#include <GridKit/Model/PhasorDynamics/ModelMath.hpp>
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
       * @brief Construct a SVSMO1 converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Svsmo1<scalar_type, index_type>::Svsmo1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Svsmo1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Svsmo1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Svsmo1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Svsmo1<scalar_type, index_type>::~Svsmo1() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Svsmo1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Svsmo1SignalOutputs::ir>())
        {
          port.link(&y[Y_IR], &indices[Y_IR]);
        }
        if (auto port = ports_.out.template get<Svsmo1SignalOutputs::ii>())
        {
          port.link(&y[Y_II], &indices[Y_II]);
        }
        if (auto port = ports_.out.template get<Svsmo1SignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &indices[QBR]);
        }
        return 0;
      }

      /**
       * @brief Validate the SVSMO1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Svsmo1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Svsmo1");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(!Flag1_, "Flag1 must be 0; mechanically switched shunts are not modeled");
        checks.check(Tshrt_ == ZERO<RealT>, "Tshrt must be zero; the short-term rating is not modeled");
        checks.check(Vdbd1_ == ZERO<RealT>, "Vdbd1 must be zero; the voltage deadband is not modeled");
        checks.check(PLLdelay_ == ZERO<RealT>, "PLLdelay must be zero; the PLL delay is not modeled");
        checks.check(Kiv_ > ZERO<RealT>, "Kiv must be positive");
        checks.check(Vlow_ < Vup_, "Vlow must be less than Vup");
        checks.check(Vemin_ < ZERO<RealT> && Vemax_ > ZERO<RealT>, "Vemin must be negative and Vemax positive");
        checks.check(Bmin_ < UVSBmax_ && UVSBmax_ <= Bmax_, "UVSBmax must be above Bmin and not above Bmax");
        checks.check(Vrmin_ < ZERO<RealT> && Vrmax_ > ZERO<RealT>, "Vrmin must be negative and Vrmax positive");
        checks.check(Bsis_ < Bscs_, "Bsis must be less than Bscs");
        checks.check(Vrefmin_ < Vrefmax_, "Vrefmin must be less than Vrefmax");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Svsmo1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Svsmo1: cannot initialize with invalid configuration\n";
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
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};

        const ScalarT blim  = UVSBmax_ + (Bmax_ - UVSBmax_) * Math::above(ec, UV1_);
        const ScalarT bsvc  = this->toComponentBase(qbr) / (ec * ec);
        const ScalarT vcomp = ec + ec * bsvc * (Xc1_ + nl_on_ * ((Xc3_ - Xc2_) * Math::below(ec, Vlow_) + (Xc2_ - Xc1_) * Math::below(ec, Vup_)));
        const ScalarT berr  = -Math::deadband2(bsvc, blo_, bhi_);
        const ScalarT vrefc = vref + slow_on_ * (Math::clamp(vref + Math::clamp(Kps_ * berr, Vrmin_, Vrmax_), Vrefmin_, Vrefmax_) - vref);
        const ScalarT verr  = Math::clamp(vrefc + vs - vcomp, Vemin_, Vemax_);

        y[X1]    = ec;
        y[X2]    = bsvc;
        y[BSVC]  = bsvc;
        y[X4]    = ZERO<RealT>;
        y[X5]    = verr;
        y[VM]    = ec;
        y[VCOMP] = vcomp;
        y[VREFC] = vrefc;
        y[BLIM]  = blim;
        y[BORD]  = Math::clamp(Kpv_ * verr + bsvc, static_cast<ScalarT>(Bmin_), blim);
        y[Y_IR]  = ir_;
        y[Y_II]  = ii_;
        y[QBR]   = qbranch_;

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
      int Svsmo1<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1]   = in_service_;
        tag_[X2]   = in_service_;
        tag_[BSVC] = in_service_;
        tag_[X4]   = in_service_;
        tag_[X5]   = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Svsmo1<scalar_type, index_type>::setIndices()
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
      void Svsmo1<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Svsmo1<scalar_type, index_type>::scatter()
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
      int Svsmo1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Svsmo1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Svsmo1<scalar_type, index_type>::evaluateInternalResidual(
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
        const ScalarT bsvc  = y[BSVC];
        const ScalarT x4    = y[X4];
        const ScalarT x5    = y[X5];
        const ScalarT vm    = y[VM];
        const ScalarT vcomp = y[VCOMP];
        const ScalarT vrefc = y[VREFC];
        const ScalarT blim  = y[BLIM];
        const ScalarT bord  = y[BORD];
        const ScalarT ir    = y[Y_IR];
        const ScalarT ii    = y[Y_II];
        const ScalarT qbr   = y[QBR];

        const ScalarT x1_dot   = yp[X1];
        const ScalarT x2_dot   = yp[X2];
        const ScalarT bsvc_dot = yp[BSVC];
        const ScalarT x4_dot   = yp[X4];
        const ScalarT x5_dot   = yp[X5];

        const ScalarT vref = w[VREF];
        const ScalarT vs   = w[VS];

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];

        const ScalarT berr     = -Math::deadband2(bsvc, blo_, bhi_);
        const ScalarT verr     = Math::clamp(vrefc + vs - vcomp, Vemin_, Vemax_);
        const ScalarT y5       = Math::leadlag(verr, x5, Tc2_, Tb2_);
        const ScalarT rate_max = (blim - x2) / TIME_CONSTANT_MINIMUM<RealT>;
        const ScalarT rate_min = (Bmin_ - x2) / TIME_CONSTANT_MINIMUM<RealT>;

        f[X1]    = -x1_dot + (ec - x1) / Tb1_;
        f[X2]    = -x2_dot + Math::min(Math::max(Kiv_ * y5, rate_min), rate_max);
        f[BSVC]  = -bsvc_dot + (bord - bsvc) / T2_;
        f[X4]    = -x4_dot + slow_on_ * Math::antiwindup(x4, Kis_ * berr, Vrmin_, Vrmax_);
        f[X5]    = -x5_dot + (verr - x5) / Tb2_;
        f[VM]    = -vm + Math::leadlag(ec, x1, Tc1_, Tb1_);
        f[VCOMP] = -vcomp + vm + vm * bsvc * (Xc1_ + nl_on_ * ((Xc3_ - Xc2_) * Math::below(vm, Vlow_) + (Xc2_ - Xc1_) * Math::below(vm, Vup_)));
        f[VREFC] = -vrefc + vref + slow_on_ * (Math::clamp(vref + Math::clamp(Kps_ * berr + x4, Vrmin_, Vrmax_), Vrefmin_, Vrefmax_) - vref);
        f[BLIM]  = -blim + UVSBmax_ + (Bmax_ - UVSBmax_) * Math::above(vm, UV1_);
        f[BORD]  = -bord + Math::clamp(Kpv_ * y5 + x2, static_cast<ScalarT>(Bmin_), blim);
        f[Y_IR]  = -this->toComponentBase(ir) + vi * bsvc;
        f[Y_II]  = -this->toComponentBase(ii) - vr * bsvc;
        f[QBR]   = -qbr + vi * ir - vr * ii;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Svsmo1<scalar_type, index_type>::evaluateCouplingResidual(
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
      void Svsmo1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Svsmo1");
        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        const Model::ParameterReader reader(data, "Svsmo1");

        ir_      = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
        ii_      = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
        qbranch_ = initial_values.requireReal(InitialValue::qbranch);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_      = initial_values.readReal(InitialValue::vs).value_or(vs_);

        mva_      = reader.readReal(Params::mva).value_or(mva_);
        UVSBmax_  = reader.readReal(Params::UVSBmax).value_or(UVSBmax_);
        UV1_      = reader.readNonNegative(Params::UV1).value_or(UV1_);
        Flag1_    = reader.readBool(Params::Flag1).value_or(Flag1_);
        Flag2_    = reader.readBool(Params::Flag2).value_or(Flag2_);
        Xc1_      = reader.readNonNegative(Params::Xc1).value_or(Xc1_);
        Xc2_      = reader.readNonNegative(Params::Xc2).value_or(Xc2_);
        Xc3_      = reader.readNonNegative(Params::Xc3).value_or(Xc3_);
        Vup_      = reader.readReal(Params::Vup).value_or(Vup_);
        Vlow_     = reader.readReal(Params::Vlow).value_or(Vlow_);
        Tc1_      = reader.readNonNegative(Params::Tc1).value_or(Tc1_);
        Tb1_      = reader.readNonNegative(Params::Tb1).value_or(Tb1_);
        Tc2_      = reader.readNonNegative(Params::Tc2).value_or(Tc2_);
        Tb2_      = reader.readNonNegative(Params::Tb2).value_or(Tb2_);
        Kpv_      = reader.readNonNegative(Params::Kpv).value_or(Kpv_);
        Kiv_      = reader.readReal(Params::Kiv).value_or(Kiv_);
        Vemax_    = reader.readReal(Params::Vemax).value_or(Vemax_);
        Vemin_    = reader.readReal(Params::Vemin).value_or(Vemin_);
        T2_       = reader.readNonNegative(Params::T2).value_or(T2_);
        Bmax_     = reader.readReal(Params::Bmax).value_or(Bmax_);
        Bmin_     = reader.readReal(Params::Bmin).value_or(Bmin_);
        Tshrt_    = reader.readNonNegative(Params::Tshrt).value_or(Tshrt_);
        Kps_      = reader.readNonNegative(Params::Kps).value_or(Kps_);
        Kis_      = reader.readNonNegative(Params::Kis).value_or(Kis_);
        Vrmax_    = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_    = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Vdbd1_    = reader.readNonNegative(Params::Vdbd1).value_or(Vdbd1_);
        PLLdelay_ = reader.readNonNegative(Params::PLLdelay).value_or(PLLdelay_);
        Eps_      = reader.readNonNegative(Params::Eps).value_or(Eps_);
        Bscs_     = reader.readReal(Params::Bscs).value_or(Bscs_);
        Bsis_     = reader.readReal(Params::Bsis).value_or(Bsis_);
        Vrefmin_  = reader.readReal(Params::Vrefmin).value_or(Vrefmin_);
        Vrefmax_  = reader.readReal(Params::Vrefmax).value_or(Vrefmax_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Svsmo1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[Y_IR]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[Y_II]; });
        monitor_->set(Variable::p, [this]
                      { return w_.getData()[VR] * y_.getData()[Y_IR] + w_.getData()[VI] * y_.getData()[Y_II]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[QBR]; });
        monitor_->set(Variable::b, [this]
                      { return y_.getData()[BSVC]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Svsmo1<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<SVSMO1_MANIFEST>({&Tb1_, &Tb2_, &T2_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        nl_on_   = static_cast<RealT>(Flag2_);
        slow_on_ = static_cast<RealT>(Kps_ > ZERO<RealT> || Kis_ > ZERO<RealT>);
        bhi_     = (Bscs_ + Eps_) / mva_;
        blo_     = (Bsis_ - Eps_) / mva_;
      }

    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
