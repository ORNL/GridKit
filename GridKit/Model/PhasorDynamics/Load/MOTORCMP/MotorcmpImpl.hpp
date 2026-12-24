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
      initializeParameters(data);
      initializeMonitor();
      size_ = static_cast<IdxT>(Utilities::enum_size<MotorcmpInternalVariables>());
    }

    template <typename scalar_type, typename index_type>
    Motorcmp<scalar_type, index_type>::~Motorcmp()
    {
    }

    /**
     * @brief Set the component ID
     */
    template <typename scalar_type, typename index_type>
    int Motorcmp<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /**
     * @brief Allocate the model vectors
     */
    template <typename scalar_type, typename index_type>
    int Motorcmp<scalar_type, index_type>::allocate()
    {
      if (!allocated_)
      {
        this->allocateVectors(size_);
      }
      auto size = static_cast<size_t>(size_);

      tag_.assign(size, false);
      variable_indices_.resize(size);
      residual_indices_.resize(size);

      wb_.resize(2);
      wb_.setToZero();
      h_.resize(2);
      h_.setToZero();

      for (IdxT j = 0; j < size_; ++j)
      {
        this->setVariableIndex(j, j);
        this->setResidualIndex(j, j);
      }

      allocated_ = true;
      return 0;
    }

    /**
     * @brief Validate the MOTORCMP configuration
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Motorcmp<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Motorcmp");

      bus_ports_.verify(checks);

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
      const auto OMEGA = static_cast<size_t>(MotorcmpInternalVariables::OMEGA);
      const auto EPR   = static_cast<size_t>(MotorcmpInternalVariables::EPR);
      const auto EPI   = static_cast<size_t>(MotorcmpInternalVariables::EPI);
      const auto EPPR  = static_cast<size_t>(MotorcmpInternalVariables::EPPR);
      const auto EPPI  = static_cast<size_t>(MotorcmpInternalVariables::EPPI);
      const auto MIR   = static_cast<size_t>(MotorcmpInternalVariables::MIR);
      const auto MII   = static_cast<size_t>(MotorcmpInternalVariables::MII);
      const auto IR    = static_cast<size_t>(MotorcmpInternalVariables::IR);
      const auto II    = static_cast<size_t>(MotorcmpInternalVariables::II);

      if (!this->verifyAndLog())
      {
        Log::error() << "Motorcmp: cannot initialize with invalid configuration\n";
        return 1;
      }

      auto* y = y_.getData();

      const ScalarT vr = Vr();
      const ScalarT vi = Vi();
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
      y[IR]    = ir_;
      y[II]    = ii_;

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
      const auto OMEGA = static_cast<size_t>(MotorcmpInternalVariables::OMEGA);
      const auto EPR   = static_cast<size_t>(MotorcmpInternalVariables::EPR);
      const auto EPI   = static_cast<size_t>(MotorcmpInternalVariables::EPI);
      const auto EPPR  = static_cast<size_t>(MotorcmpInternalVariables::EPPR);
      const auto EPPI  = static_cast<size_t>(MotorcmpInternalVariables::EPPI);

      std::fill(tag_.begin(), tag_.end(), false);
      tag_[OMEGA] = true;
      tag_[EPR]   = true;
      tag_[EPI]   = true;
      tag_[EPPR]  = true;
      tag_[EPPI]  = true;
      return 0;
    }

    /**
     * @brief Set every absolute tolerance to the solver relative tolerance
     */
    template <typename scalar_type, typename index_type>
    int Motorcmp<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /**
     * @brief Refresh the interface values and evaluate the residuals
     */
    template <typename scalar_type, typename index_type>
    int Motorcmp<scalar_type, index_type>::evaluateResidual()
    {
      auto* wb = wb_.getData();
      wb[0]    = Vr();
      wb[1]    = Vi();

      const auto* y  = y_.getData();
      const auto* yp = yp_.getData();
      auto*       f  = f_.getData();

      evaluateInternalResidual(y, yp, wb, f);
      f_.setDataUpdated();

      auto* h = h_.getData();
      evaluateBusResidual(y, yp, wb, h);
      Ir() += h[0];
      Ii() += h[1];
      if (auto bus = bus_ports_.template get<ModelDataT::Buses::bus>(); bus->size() > 0)
      {
        bus->getResidual().setDataUpdated();
      }

      return 0;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Motorcmp<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    /**
     * @brief Evaluate the internal residual
     *
     * The body is free of branches so sparse automatic differentiation sees a fixed structure.
     *
     * @param[in] y Internal variables.
     * @param[in] yp Internal derivatives.
     * @param[in] wb Terminal-bus voltage components.
     * @param[out] f Internal residuals.
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Motorcmp<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* wb,
        ScalarT*       f)
    {
      const auto OMEGA = static_cast<size_t>(MotorcmpInternalVariables::OMEGA);
      const auto EPR   = static_cast<size_t>(MotorcmpInternalVariables::EPR);
      const auto EPI   = static_cast<size_t>(MotorcmpInternalVariables::EPI);
      const auto EPPR  = static_cast<size_t>(MotorcmpInternalVariables::EPPR);
      const auto EPPI  = static_cast<size_t>(MotorcmpInternalVariables::EPPI);
      const auto MIR   = static_cast<size_t>(MotorcmpInternalVariables::MIR);
      const auto MII   = static_cast<size_t>(MotorcmpInternalVariables::MII);
      const auto IR    = static_cast<size_t>(MotorcmpInternalVariables::IR);
      const auto II    = static_cast<size_t>(MotorcmpInternalVariables::II);

      const ScalarT omega = y[OMEGA];
      const ScalarT epr   = y[EPR];
      const ScalarT epi   = y[EPI];
      const ScalarT eppr  = y[EPPR];
      const ScalarT eppi  = y[EPPI];
      const ScalarT mir   = y[MIR];
      const ScalarT mii   = y[MII];
      const ScalarT ir    = y[IR];
      const ScalarT ii    = y[II];

      const ScalarT omega_dot = yp[OMEGA];
      const ScalarT epr_dot   = yp[EPR];
      const ScalarT epi_dot   = yp[EPI];
      const ScalarT eppr_dot  = yp[EPPR];
      const ScalarT eppi_dot  = yp[EPPI];

      const ScalarT vr = wb[0];
      const ScalarT vi = wb[1];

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
      f[IR]    = -this->toComponentBase(ir) - mir + bsh_ * vi;
      f[II]    = -this->toComponentBase(ii) - mii - bsh_ * vr;

      return 0;
    }

    /**
     * @brief Evaluate the terminal-current contribution to the bus
     *
     * @param[in] y Internal variables.
     * @param[in] yp Internal derivatives.
     * @param[in] wb Terminal-bus voltage components.
     * @param[out] h Bus-current contributions on system base.
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Motorcmp<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        [[maybe_unused]] const ScalarT* wb,
        ScalarT*                        h)
    {
      const auto IR = static_cast<size_t>(MotorcmpInternalVariables::IR);
      const auto II = static_cast<size_t>(MotorcmpInternalVariables::II);

      h[0] = y[IR];
      h[1] = y[II];

      return 0;
    }

    //
    //  Private methods
    //

    /**
     * @brief Read the parameters and initial values out of the model data
     *
     * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    void Motorcmp<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Motorcmp");
      const Model::ParameterReader    reader(data, "Motorcmp");

      ir_    = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_    = initial_values.readReal(InitialValue::ii).value_or(ii_);
      speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
      bsh_   = initial_values.readReal(InitialValue::bsh).value_or(bsh_);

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
                    { return y_.getData()[static_cast<size_t>(MotorcmpInternalVariables::IR)]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[static_cast<size_t>(MotorcmpInternalVariables::II)]; });
      monitor_->set(Variable::p, [this]
                    { return Vr() * y_.getData()[static_cast<size_t>(MotorcmpInternalVariables::IR)] + Vi() * y_.getData()[static_cast<size_t>(MotorcmpInternalVariables::II)]; });
      monitor_->set(Variable::q, [this]
                    { return Vi() * y_.getData()[static_cast<size_t>(MotorcmpInternalVariables::IR)] - Vr() * y_.getData()[static_cast<size_t>(MotorcmpInternalVariables::II)]; });
      monitor_->set(Variable::omega, [this]
                    { return y_.getData()[static_cast<size_t>(MotorcmpInternalVariables::OMEGA)]; });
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

    template <typename scalar_type, typename index_type>
    scalar_type& Motorcmp<scalar_type, index_type>::Vr()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Motorcmp<scalar_type, index_type>::Vi()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Motorcmp<scalar_type, index_type>::Ir()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Motorcmp<scalar_type, index_type>::Ii()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
    }
  } // namespace PhasorDynamics
} // namespace GridKit
