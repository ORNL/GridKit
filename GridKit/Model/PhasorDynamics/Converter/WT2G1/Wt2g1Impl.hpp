/**
 * @file Wt2g1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WT2G1 induction generator model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT2G1/Wt2g1.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT2G1/Wt2g1Data.hpp>
#include <GridKit/Model/PhasorDynamics/ModelMath.hpp>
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
       * @brief Construct a WT2G1 induction generator from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wt2g1<scalar_type, index_type>::Wt2g1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Wt2g1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Wt2g1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Wt2g1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Wt2g1<scalar_type, index_type>::~Wt2g1() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wt2g1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Wt2g1SignalOutputs::ir>())
        {
          port.link(&y[Y_IR], &indices[Y_IR]);
        }
        if (auto port = ports_.out.template get<Wt2g1SignalOutputs::ii>())
        {
          port.link(&y[Y_II], &indices[Y_II]);
        }
        if (auto port = ports_.out.template get<Wt2g1SignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &indices[PBR]);
        }
        if (auto port = ports_.out.template get<Wt2g1SignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &indices[QBR]);
        }
        return 0;
      }

      /**
       * @brief Validate the WT2G1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wt2g1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wt2g1");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Xa_ > ZERO<RealT> && Xm_ > ZERO<RealT> && X1_ > ZERO<RealT>, "Xa, Xm, and X1 must be positive");
        checks.check(R_Rot_Mach_ > ZERO<RealT> && R_Rot_Mach_ <= R_Rot_Max_, "R_Rot_Mach must be positive and must not exceed R_Rot_Max");
        checks.check(Power_Ref_1_ <= Power_Ref_2_ && Power_Ref_2_ <= Power_Ref_3_ && Power_Ref_3_ <= Power_Ref_4_ && Power_Ref_4_ <= Power_Ref_5_, "Power_Ref_1 to Power_Ref_5 must not decrease");
        checks.check(Slip_1_ < Slip_2_ && Slip_2_ < Slip_3_ && Slip_3_ < Slip_4_ && Slip_4_ < Slip_5_, "Slip_1 to Slip_5 must be increasing");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wt2g1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Wt2g1: cannot initialize with invalid configuration\n";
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

        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];
        const ScalarT ir{ir_};
        const ScalarT ii{ii_};

        const ScalarT igi = this->toComponentBase(ii) + bsh_ * vr;
        const ScalarT igr = this->toComponentBase(ir) - bsh_ * vi;

        y[EPR]  = vr - Xp_ * igi;
        y[EPI]  = vi + Xp_ * igr;
        y[Y_IR] = ir_;
        y[Y_II] = ii_;
        y[PBR]  = pbranch_;
        y[QBR]  = qbranch_;

        w[OMEGA] = ScalarT{speed_};
        w[REXT]  = ScalarT{rext_};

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
      int Wt2g1<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EPR] = in_service_;
        tag_[EPI] = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wt2g1<scalar_type, index_type>::setIndices()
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
      void Wt2g1<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Wt2g1<scalar_type, index_type>::scatter()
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
      int Wt2g1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wt2g1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wt2g1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        if (!in_service_)
        {
          return this->evaluateOutOfService(y, f);
        }

        const ScalarT epr = y[EPR];
        const ScalarT epi = y[EPI];
        const ScalarT ir  = y[Y_IR];
        const ScalarT ii  = y[Y_II];
        const ScalarT pbr = y[PBR];
        const ScalarT qbr = y[QBR];

        const ScalarT epr_dot = yp[EPR];
        const ScalarT epi_dot = yp[EPI];

        const ScalarT omega = w[OMEGA];
        const ScalarT rext  = w[REXT];

        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];

        const ScalarT w0   = static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_);
        const ScalarT igr  = (epi - vi) / Xp_;
        const ScalarT igi  = (vr - epr) / Xp_;
        const ScalarT ep   = std::sqrt(epr * epr + epi * epi + std::numeric_limits<RealT>::epsilon());
        const ScalarT ksat = ONE<RealT> + SB_ * Math::qramp(ep - SA_) / ep;
        const ScalarT rho  = (R_Rot_Mach_ + rext) / Xr_;

        f[EPR]  = -epr_dot + w0 * (-rho * (ksat * epr - dX_ * igi) - omega * epi);
        f[EPI]  = -epi_dot + w0 * (-rho * (ksat * epi + dX_ * igr) + omega * epr);
        f[Y_IR] = -this->toComponentBase(ir) + igr + bsh_ * vi;
        f[Y_II] = -this->toComponentBase(ii) + igi - bsh_ * vr;
        f[PBR]  = -pbr + vr * ir + vi * ii;
        f[QBR]  = -qbr + vi * ir - vr * ii;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wt2g1<scalar_type, index_type>::evaluateCouplingResidual(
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
      void Wt2g1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wt2g1");
        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        const Model::ParameterReader reader(data, "Wt2g1");

        ir_      = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
        ii_      = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
        pbranch_ = initial_values.requireReal(InitialValue::pbranch);
        qbranch_ = initial_values.requireReal(InitialValue::qbranch);
        bsh_     = initial_values.requireReal(InitialValue::bsh);
        speed_   = initial_values.readReal(InitialValue::speed).value_or(speed_);
        rext_    = initial_values.readReal(InitialValue::rext).value_or(rext_);

        mva_         = reader.readReal(Params::mva).value_or(mva_);
        Xa_          = reader.readReal(Params::Xa).value_or(Xa_);
        Xm_          = reader.readReal(Params::Xm).value_or(Xm_);
        X1_          = reader.readReal(Params::X1).value_or(X1_);
        R_Rot_Mach_  = reader.readReal(Params::R_Rot_Mach).value_or(R_Rot_Mach_);
        R_Rot_Max_   = reader.readReal(Params::R_Rot_Max).value_or(R_Rot_Max_);
        E1_          = reader.readReal(Params::E1).value_or(E1_);
        SE1_         = reader.readNonNegative(Params::SE1).value_or(SE1_);
        E2_          = reader.readReal(Params::E2).value_or(E2_);
        SE2_         = reader.readNonNegative(Params::SE2).value_or(SE2_);
        Power_Ref_1_ = reader.readReal(Params::Power_Ref_1).value_or(Power_Ref_1_);
        Power_Ref_2_ = reader.readReal(Params::Power_Ref_2).value_or(Power_Ref_2_);
        Power_Ref_3_ = reader.readReal(Params::Power_Ref_3).value_or(Power_Ref_3_);
        Power_Ref_4_ = reader.readReal(Params::Power_Ref_4).value_or(Power_Ref_4_);
        Power_Ref_5_ = reader.readReal(Params::Power_Ref_5).value_or(Power_Ref_5_);
        Slip_1_      = reader.readReal(Params::Slip_1).value_or(Slip_1_);
        Slip_2_      = reader.readReal(Params::Slip_2).value_or(Slip_2_);
        Slip_3_      = reader.readReal(Params::Slip_3).value_or(Slip_3_);
        Slip_4_      = reader.readReal(Params::Slip_4).value_or(Slip_4_);
        Slip_5_      = reader.readReal(Params::Slip_5).value_or(Slip_5_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wt2g1<scalar_type, index_type>::initializeMonitor()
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
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wt2g1<scalar_type, index_type>::setDerivedParameters()
      {
        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        std::tie(SA_, SB_) = saturationCoefficients(E1_, SE1_, E2_, SE2_);

        Xr_ = X1_ + Xm_;
        Xp_ = Xa_ + X1_ * Xm_ / Xr_;
        dX_ = Xm_ * Xm_ / Xr_;
      }

    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
