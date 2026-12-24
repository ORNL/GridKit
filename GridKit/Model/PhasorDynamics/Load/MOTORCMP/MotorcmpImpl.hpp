/**
 * @file MotorcmpImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the MOTORCMP load model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Load/MOTORCMP/Motorcmp.hpp>
#include <GridKit/Model/PhasorDynamics/Load/MOTORCMP/MotorcmpData.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Construct a MOTORCMP load from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Motorcmp<scalar_type, index_type>::Motorcmp(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      size_   = static_cast<IdxT>(Utilities::enum_size<MotorcmpInternalVariables>());
      w_size_ = static_cast<IdxT>(Utilities::enum_size<MotorcmpExternalVariables>());
      h_size_ = static_cast<IdxT>(Utilities::enum_size<MotorcmpCouplingTerms>());

      initializeParameters(data);
      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    Motorcmp<scalar_type, index_type>::~Motorcmp() = default;

    /**
     * @brief Validate the MOTORCMP configuration
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Motorcmp<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Motorcmp");

      bus_ports_.verify(checks, this->parent_);

      checks.check(Lfm_ > ZERO<RealT>, "Lfm must be positive");
      checks.check(Lp_ > ZERO<RealT> && Lp_ < Ls_, "Lp must be positive and less than Ls");
      checks.check(Tppo_ == ZERO<RealT> || (Lpp_ > ZERO<RealT> && Lpp_ <= Lp_), "Lpp must be positive and must not exceed Lp with a double cage");
      checks.check(Tpo_ > ZERO<RealT>, "Tpo must be positive");
      checks.check(H_ > ZERO<RealT>, "H must be positive");
      checks.check(Ftr1_ == ZERO<RealT> && Ftr2_ == ZERO<RealT>, "Ftr1 and Ftr2 must be 0; undervoltage tripping is not modeled");

      return checks;
    }

    /**
     * @brief Initialize from the values of the state file
     *
     * @return Zero on success; nonzero when the configuration is invalid.
     */
    template <typename scalar_type, typename index_type>
    int Motorcmp<scalar_type, index_type>::initialize()
    {
      if (!this->verifyAndLog())
      {
        Log::error() << "Motorcmp: cannot initialize with invalid configuration\n";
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
      w_.setDataUpdated();

      const ScalarT vr = w[VR];
      const ScalarT vi = w[VI];
      const ScalarT ir{ir_};
      const ScalarT ii{ii_};
      const ScalarT omega{speed_};

      const ScalarT p     = -(vr * ir + vi * ii);
      const ScalarT mbase = p * va_system_base_ / Lfm_;
      if (mbase <= ZERO<RealT>)
      {
        Log::error() << "Motorcmp: the motor base needs active power drawn from the bus\n";
        return 1;
      }
      this->setComponentBase(static_cast<RealT>(mbase));

      const ScalarT w0{static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_)};
      const ScalarT a    = w0 * Tpo_ * omega;
      const ScalarT mii  = -bsh_ * vr - this->toComponentBase(ii);
      const ScalarT mir  = bsh_ * vi - this->toComponentBase(ir);
      const ScalarT eppi = vi - Ra_ * mii - Xsrc_ * mir;
      const ScalarT eppr = vr - Ra_ * mir + Xsrc_ * mii;
      const ScalarT te   = eppr * mir + eppi * mii;
      const ScalarT wr   = ONE<RealT> + omega;
      Tload_             = static_cast<RealT>(te / std::pow(static_cast<RealT>(wr), Etrq_));

      y[OMEGA] = speed_;
      y[EPR]   = -dXs_ * (mii + a * mir) / (ONE<RealT> + a * a);
      y[EPI]   = dXs_ * (mir - a * mii) / (ONE<RealT> + a * a);
      y[EPPR]  = eppr;
      y[EPPI]  = eppi;
      y[MIR]   = mir;
      y[MII]   = mii;
      y[Y_IR]  = ir_;
      y[Y_II]  = ii_;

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
    int Motorcmp<scalar_type, index_type>::tagDifferentiable()
    {
      std::fill(tag_.begin(), tag_.end(), false);
      tag_[OMEGA] = in_service_;
      tag_[EPR]   = in_service_;
      tag_[EPI]   = in_service_;
      tag_[EPPR]  = in_service_;
      tag_[EPPI]  = in_service_;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Motorcmp<scalar_type, index_type>::setIndices()
    {
      auto*       w_indices = w_indices_.getData();
      auto*       h_indices = h_indices_.getData();
      const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
      bus.setVoltageIndices(&w_indices[VR]);
      bus.setCurrentIndices(&h_indices[H_IR], &h_.getData()[H_IR]);
      h_indices_.setDataUpdated();
      return w_indices_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Motorcmp<scalar_type, index_type>::gather()
    {
      auto*       w   = w_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      w[VR]           = bus->Vr();
      w[VI]           = bus->Vi();
      w_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Motorcmp<scalar_type, index_type>::scatter()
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
    int Motorcmp<scalar_type, index_type>::evaluateResidual()
    {
      return this->evaluateResiduals(*this);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Motorcmp<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Motorcmp<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* w,
        ScalarT*       f)
    {
      if (!in_service_)
      {
        return this->evaluateOutOfService(y, f);
      }

      const ScalarT omega = y[OMEGA];
      const ScalarT epr   = y[EPR];
      const ScalarT epi   = y[EPI];
      const ScalarT eppr  = y[EPPR];
      const ScalarT eppi  = y[EPPI];
      const ScalarT mir   = y[MIR];
      const ScalarT mii   = y[MII];
      const ScalarT ir    = y[Y_IR];
      const ScalarT ii    = y[Y_II];

      const ScalarT omega_dot = yp[OMEGA];
      const ScalarT epr_dot   = yp[EPR];
      const ScalarT epi_dot   = yp[EPI];
      const ScalarT eppr_dot  = yp[EPPR];
      const ScalarT eppi_dot  = yp[EPPI];

      const ScalarT vr = w[VR];
      const ScalarT vi = w[VI];

      const ScalarT w0 = static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_);
      const ScalarT wr = ONE<RealT> + omega;
      const ScalarT fr = -(epr + dXs_ * mii) / Tpo_;
      const ScalarT fi = -(epi - dXs_ * mir) / Tpo_;
      const ScalarT te = eppr * mir + eppi * mii;
      const ScalarT tm = Tload_ * std::exp(HALF<RealT> * Etrq_ * std::log(wr * wr + std::numeric_limits<RealT>::epsilon()));

      f[OMEGA] = -omega_dot + (te - tm) / (TWO<RealT> * H_);
      f[EPR]   = -epr_dot + fr - w0 * omega * epi;
      f[EPI]   = -epi_dot + fi + w0 * omega * epr;
      f[EPPR]  = -eppr_dot + fr + (epr - eppr - dXp_ * mii) / Tk_ - w0 * omega * eppi;
      f[EPPI]  = -eppi_dot + fi + (epi - eppi + dXp_ * mir) / Tk_ + w0 * omega * eppr;
      f[MIR]   = -vr + eppr + Ra_ * mir - Xsrc_ * mii;
      f[MII]   = -vi + eppi + Ra_ * mii + Xsrc_ * mir;
      f[Y_IR]  = -this->toComponentBase(ir) - mir + bsh_ * vi;
      f[Y_II]  = -this->toComponentBase(ii) - mii - bsh_ * vr;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Motorcmp<scalar_type, index_type>::evaluateCouplingResidual(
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
    void Motorcmp<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Motorcmp");
      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
      const Model::ParameterReader reader(data, "Motorcmp");

      ir_    = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
      ii_    = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
      speed_ = initial_values.requireReal(InitialValue::speed);
      bsh_   = initial_values.requireReal(InitialValue::bsh);

      Lfm_  = reader.readReal(Params::Lfm).value_or(Lfm_);
      Ra_   = reader.readNonNegative(Params::Ra).value_or(Ra_);
      Ls_   = reader.readReal(Params::Ls).value_or(Ls_);
      Lp_   = reader.readReal(Params::Lp).value_or(Lp_);
      Lpp_  = reader.readReal(Params::Lpp).value_or(Lpp_);
      Tpo_  = reader.readReal(Params::Tpo).value_or(Tpo_);
      Tppo_ = reader.readNonNegative(Params::Tppo).value_or(Tppo_);
      H_    = reader.readReal(Params::H).value_or(H_);
      Etrq_ = reader.readNonNegative(Params::Etrq).value_or(Etrq_);
      Ftr1_ = reader.readReal(Params::Ftr1).value_or(Ftr1_);
      Ftr2_ = reader.readReal(Params::Ftr2).value_or(Ftr2_);

      setDerivedParameters();
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void Motorcmp<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(Variable::ir, [this]
                    { return y_.getData()[Y_IR]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[Y_II]; });
      monitor_->set(Variable::p, [this]
                    { return w_.getData()[VR] * y_.getData()[Y_IR] + w_.getData()[VI] * y_.getData()[Y_II]; });
      monitor_->set(Variable::q, [this]
                    { return w_.getData()[VI] * y_.getData()[Y_IR] - w_.getData()[VR] * y_.getData()[Y_II]; });
      monitor_->set(Variable::omega, [this]
                    { return y_.getData()[OMEGA]; });
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void Motorcmp<scalar_type, index_type>::setDerivedParameters()
    {
      dXs_  = Ls_ - Lp_;
      Xsrc_ = Lp_;
      Tk_   = static_cast<RealT>(1.0e-3);
      if (Tppo_ > ZERO<RealT>)
      {
        Xsrc_ = Lpp_;
        Tk_   = Tppo_;
      }
      dXp_ = Lp_ - Xsrc_;
    }

  } // namespace PhasorDynamics
} // namespace GridKit
