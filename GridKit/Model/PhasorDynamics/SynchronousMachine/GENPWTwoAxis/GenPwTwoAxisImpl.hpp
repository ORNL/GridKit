/**
 * @file GenPwTwoAxisImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the GENPWTwoAxis machine model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENPWTwoAxis/GenPwTwoAxis.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENPWTwoAxis/GenPwTwoAxisData.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Construct a GENPWTwoAxis machine from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    GenPwTwoAxis<scalar_type, index_type>::GenPwTwoAxis(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);
      initializeMonitor();
      size_ = static_cast<IdxT>(Utilities::enum_size<GenPwTwoAxisInternalVariables>());
    }

    template <typename scalar_type, typename index_type>
    GenPwTwoAxis<scalar_type, index_type>::~GenPwTwoAxis()
    {
    }

    /**
     * @brief Set the component ID
     */
    template <typename scalar_type, typename index_type>
    int GenPwTwoAxis<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /**
     * @brief Allocate the model vectors and link the output signals
     */
    template <typename scalar_type, typename index_type>
    int GenPwTwoAxis<scalar_type, index_type>::allocate()
    {
      const auto OMEGA = static_cast<size_t>(GenPwTwoAxisInternalVariables::OMEGA);
      const auto IR    = static_cast<size_t>(GenPwTwoAxisInternalVariables::IR);
      const auto II    = static_cast<size_t>(GenPwTwoAxisInternalVariables::II);
      const auto IFD   = static_cast<size_t>(GenPwTwoAxisInternalVariables::IFD);
      const auto PE    = static_cast<size_t>(GenPwTwoAxisInternalVariables::PE);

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

      const auto signal_size = Utilities::enum_size<GenPwTwoAxisExternalVariables>();
      ws_.resize(static_cast<IdxT>(signal_size));
      ws_.setToZero();
      ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

      for (IdxT j = 0; j < size_; ++j)
      {
        this->setVariableIndex(j, j);
        this->setResidualIndex(j, j);
      }

      auto* y = y_.getData();

      if (auto port = ports_.out.template get<GenPwTwoAxisSignalOutputs::speed>())
      {
        port.link(&y[OMEGA], &(this->getVariableIndex(static_cast<IdxT>(OMEGA))));
      }
      if (auto port = ports_.out.template get<GenPwTwoAxisSignalOutputs::ifd>())
      {
        port.link(&y[IFD], &(this->getVariableIndex(static_cast<IdxT>(IFD))));
      }
      if (auto port = ports_.out.template get<GenPwTwoAxisSignalOutputs::pelec>())
      {
        port.link(&y[PE], &(this->getVariableIndex(static_cast<IdxT>(PE))));
      }
      if (auto port = ports_.out.template get<GenPwTwoAxisSignalOutputs::ir>())
      {
        port.link(&y[IR], &(this->getVariableIndex(static_cast<IdxT>(IR))));
      }
      if (auto port = ports_.out.template get<GenPwTwoAxisSignalOutputs::ii>())
      {
        port.link(&y[II], &(this->getVariableIndex(static_cast<IdxT>(II))));
      }

      allocated_ = true;
      return 0;
    }

    /**
     * @brief Validate the GENPWTwoAxis configuration
     *
     * Operating-point feasibility is checked by initialize().
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks GenPwTwoAxis<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("GenPwTwoAxis");

      bus_ports_.verify(checks);

      checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
      checks.check(H_ > ZERO<RealT>, "H must be positive");
      checks.check(ZERO<RealT> < Xdp_ && Xdp_ <= Xd_, "Xdp must be positive and at most Xd");
      checks.check(ZERO<RealT> < Xqp_ && Xqp_ <= Xq_, "Xqp must be positive and at most Xq");

      auto check_attached_signal = [&]<GenPwTwoAxisSignalInputs variable>(const char* name)
      {
        if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
        {
          checks.fail(std::format("{} signal attached with no linked source", name));
        }
      };

      check_attached_signal.template operator()<GenPwTwoAxisSignalInputs::pmech>("pmech");
      check_attached_signal.template operator()<GenPwTwoAxisSignalInputs::efd>("efd");

      return checks;
    }

    /**
     * @brief Initialize the steady state from the terminal current
     *
     * @return Zero on success; nonzero when the configuration or operating point is rejected.
     */
    template <typename scalar_type, typename index_type>
    int GenPwTwoAxis<scalar_type, index_type>::initialize()
    {
      const auto DELTA = static_cast<size_t>(GenPwTwoAxisInternalVariables::DELTA);
      const auto OMEGA = static_cast<size_t>(GenPwTwoAxisInternalVariables::OMEGA);
      const auto EQP   = static_cast<size_t>(GenPwTwoAxisInternalVariables::EQP);
      const auto EDP   = static_cast<size_t>(GenPwTwoAxisInternalVariables::EDP);
      const auto TE    = static_cast<size_t>(GenPwTwoAxisInternalVariables::TE);
      const auto ID    = static_cast<size_t>(GenPwTwoAxisInternalVariables::ID);
      const auto IQ    = static_cast<size_t>(GenPwTwoAxisInternalVariables::IQ);
      const auto IR    = static_cast<size_t>(GenPwTwoAxisInternalVariables::IR);
      const auto II    = static_cast<size_t>(GenPwTwoAxisInternalVariables::II);
      const auto IFD   = static_cast<size_t>(GenPwTwoAxisInternalVariables::IFD);
      const auto PE    = static_cast<size_t>(GenPwTwoAxisInternalVariables::PE);

      bool ret = this->verifyAndLog();
      if (!ret)
      {
        Log::error() << "GenPwTwoAxis: cannot initialize with invalid configuration\n";
        return 1;
      }

      auto* y = y_.getData();

      const RealT vr = static_cast<RealT>(Vr());
      const RealT vi = static_cast<RealT>(Vi());
      const RealT ir = ir_;
      const RealT ii = ii_;

      ret = std::isfinite(vr) && std::isfinite(vi) && std::isfinite(ir) && std::isfinite(ii);
      if (!ret)
      {
        Log::error() << "GenPwTwoAxis: initial values must be finite\n";
        return 1;
      }

      ret = vr * vr + vi * vi > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "GenPwTwoAxis: initial bus voltage must be nonzero\n";
        return 1;
      }

      const RealT irm   = this->toComponentBase(ir);
      const RealT iim   = this->toComponentBase(ii);
      const RealT delta = std::atan2(vi + Ra_ * iim + Xq_ * irm, vr + Ra_ * irm - Xq_ * iim);
      const RealT omega = ZERO<RealT>;
      const RealT id    = irm * std::sin(delta) - iim * std::cos(delta);
      const RealT iq    = irm * std::cos(delta) + iim * std::sin(delta);
      const RealT vqt   = vr * std::cos(delta) + vi * std::sin(delta);
      const RealT edp   = (Xq_ - Xqp_) * iq;
      const RealT eqp   = vqt + Ra_ * iq + Xdp_ * id;
      const RealT te    = (eqp - Xdp_ * id) * iq + (edp + Xqp_ * iq) * id;
      const RealT ifd   = eqp + (Xd_ - Xdp_) * id;
      const RealT pe    = vr * ir + vi * ii;

      y[DELTA] = delta;
      y[OMEGA] = omega;
      y[EQP]   = eqp;
      y[EDP]   = edp;
      y[TE]    = te;
      y[ID]    = id;
      y[IQ]    = iq;
      y[IR]    = ir;
      y[II]    = ii;
      y[IFD]   = ifd;
      y[PE]    = pe;

      pmech_set_ = this->toSystemBase(te);
      if (auto port = ports_.in.template get<GenPwTwoAxisSignalInputs::pmech>())
      {
        port.writeValue(pmech_set_);
      }
      efd_set_ = ifd;
      if (auto port = ports_.in.template get<GenPwTwoAxisSignalInputs::efd>())
      {
        port.writeValue(efd_set_);
      }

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
    int GenPwTwoAxis<scalar_type, index_type>::tagDifferentiable()
    {
      const auto DELTA = static_cast<size_t>(GenPwTwoAxisInternalVariables::DELTA);
      const auto OMEGA = static_cast<size_t>(GenPwTwoAxisInternalVariables::OMEGA);
      const auto EQP   = static_cast<size_t>(GenPwTwoAxisInternalVariables::EQP);
      const auto EDP   = static_cast<size_t>(GenPwTwoAxisInternalVariables::EDP);

      std::fill(tag_.begin(), tag_.end(), false);
      tag_[DELTA] = true;
      tag_[OMEGA] = true;
      tag_[EQP]   = true;
      tag_[EDP]   = true;
      return 0;
    }

    /**
     * @brief Set every absolute tolerance to the solver relative tolerance
     */
    template <typename scalar_type, typename index_type>
    int GenPwTwoAxis<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /**
     * @brief Set the system variable indices of the connected signal inputs
     */
    template <typename scalar_type, typename index_type>
    int GenPwTwoAxis<scalar_type, index_type>::setSignalIndices()
    {
      const auto PMECH = static_cast<size_t>(GenPwTwoAxisExternalVariables::PMECH);
      const auto EFD   = static_cast<size_t>(GenPwTwoAxisExternalVariables::EFD);

      std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
      if (auto port = ports_.in.template get<GenPwTwoAxisSignalInputs::pmech>())
      {
        ws_indices_[PMECH] = port.signalVariableIndex();
      }
      if (auto port = ports_.in.template get<GenPwTwoAxisSignalInputs::efd>())
      {
        ws_indices_[EFD] = port.signalVariableIndex();
      }

      return 0;
    }

    /**
     * @brief Refresh the interface values and evaluate the residuals
     */
    template <typename scalar_type, typename index_type>
    int GenPwTwoAxis<scalar_type, index_type>::evaluateResidual()
    {
      const auto PMECH = static_cast<size_t>(GenPwTwoAxisExternalVariables::PMECH);
      const auto EFD   = static_cast<size_t>(GenPwTwoAxisExternalVariables::EFD);

      auto* ws = ws_.getData();

      ws[PMECH] = pmech_set_;
      ws[EFD]   = efd_set_;

      if (auto port = ports_.in.template get<GenPwTwoAxisSignalInputs::pmech>())
      {
        ws[PMECH] = port.readSignal();
      }
      if (auto port = ports_.in.template get<GenPwTwoAxisSignalInputs::efd>())
      {
        ws[EFD] = port.readSignal();
      }

      auto* wb = wb_.getData();
      wb[0]    = Vr();
      wb[1]    = Vi();

      const auto* y  = y_.getData();
      const auto* yp = yp_.getData();
      auto*       f  = f_.getData();

      evaluateInternalResidual(y, yp, wb, ws, f);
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
    const Model::VariableMonitorBase* GenPwTwoAxis<scalar_type, index_type>::getMonitor() const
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
     * @param[in] ws Signal values.
     * @param[out] f Internal residuals.
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int GenPwTwoAxis<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* wb,
        const ScalarT* ws,
        ScalarT*       f)
    {
      const auto DELTA = static_cast<size_t>(GenPwTwoAxisInternalVariables::DELTA);
      const auto OMEGA = static_cast<size_t>(GenPwTwoAxisInternalVariables::OMEGA);
      const auto EQP   = static_cast<size_t>(GenPwTwoAxisInternalVariables::EQP);
      const auto EDP   = static_cast<size_t>(GenPwTwoAxisInternalVariables::EDP);
      const auto TE    = static_cast<size_t>(GenPwTwoAxisInternalVariables::TE);
      const auto ID    = static_cast<size_t>(GenPwTwoAxisInternalVariables::ID);
      const auto IQ    = static_cast<size_t>(GenPwTwoAxisInternalVariables::IQ);
      const auto IR    = static_cast<size_t>(GenPwTwoAxisInternalVariables::IR);
      const auto II    = static_cast<size_t>(GenPwTwoAxisInternalVariables::II);
      const auto IFD   = static_cast<size_t>(GenPwTwoAxisInternalVariables::IFD);
      const auto PE    = static_cast<size_t>(GenPwTwoAxisInternalVariables::PE);

      const auto PMECH = static_cast<size_t>(GenPwTwoAxisExternalVariables::PMECH);
      const auto EFD   = static_cast<size_t>(GenPwTwoAxisExternalVariables::EFD);

      const ScalarT delta = y[DELTA];
      const ScalarT omega = y[OMEGA];
      const ScalarT eqp   = y[EQP];
      const ScalarT edp   = y[EDP];
      const ScalarT te    = y[TE];
      const ScalarT id    = y[ID];
      const ScalarT iq    = y[IQ];
      const ScalarT ir    = y[IR];
      const ScalarT ii    = y[II];
      const ScalarT ifd   = y[IFD];
      const ScalarT pe    = y[PE];

      const ScalarT delta_dot = yp[DELTA];
      const ScalarT omega_dot = yp[OMEGA];
      const ScalarT eqp_dot   = yp[EQP];
      const ScalarT edp_dot   = yp[EDP];

      const ScalarT pmech = this->toComponentBase(ws[PMECH]);
      const ScalarT efd   = ws[EFD];

      const ScalarT vr = wb[0];
      const ScalarT vi = wb[1];

      const ScalarT sind = std::sin(delta);
      const ScalarT cosd = std::cos(delta);
      const ScalarT vdt  = vr * sind - vi * cosd;
      const ScalarT vqt  = vr * cosd + vi * sind;

      f[DELTA] = -delta_dot + TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_ * omega;
      f[OMEGA] = -omega_dot + ((pmech - D_ * omega) / (ONE<RealT> + omega) - te) / (TWO<RealT> * H_);
      f[EQP]   = -eqp_dot + (efd - ifd) / Tdop_;
      f[EDP]   = -edp_dot + (-edp + (Xq_ - Xqp_) * iq) / Tqop_;
      f[TE]    = -te + (eqp - Xdp_ * id) * iq + (edp + Xqp_ * iq) * id;
      f[ID]    = -id + this->toComponentBase(ir * sind - ii * cosd);
      f[IQ]    = -iq + this->toComponentBase(ir * cosd + ii * sind);
      f[IR]    = -vdt + (ONE<RealT> + omega) * edp - Ra_ * id + Xqp_ * iq;
      f[II]    = -vqt + (ONE<RealT> + omega) * eqp - Ra_ * iq - Xdp_ * id;
      f[IFD]   = -ifd + eqp + (Xd_ - Xdp_) * id;
      f[PE]    = -pe + vr * ir + vi * ii;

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
    __attribute__((always_inline)) inline int GenPwTwoAxis<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        [[maybe_unused]] const ScalarT* wb,
        ScalarT*                        h)
    {
      const auto IR = static_cast<size_t>(GenPwTwoAxisInternalVariables::IR);
      const auto II = static_cast<size_t>(GenPwTwoAxisInternalVariables::II);

      h[0] = y[IR];
      h[1] = y[II];

      return 0;
    }

    //
    //  Private methods
    //

    /**
     * @brief Read the parameters out of the model data
     *
     * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    void GenPwTwoAxis<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "GenPwTwoAxis");
      const Model::ParameterReader    reader(data, "GenPwTwoAxis");

      ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);
      H_    = reader.readReal(Params::H).value_or(H_);
      D_    = reader.readReal(Params::D).value_or(D_);
      Ra_   = reader.readNonNegative(Params::Ra).value_or(Ra_);
      Tdop_ = reader.readNonNegative(Params::Tdop).value_or(Tdop_);
      Tqop_ = reader.readNonNegative(Params::Tqop).value_or(Tqop_);
      Xd_   = reader.readReal(Params::Xd).value_or(Xd_);
      Xdp_  = reader.readReal(Params::Xdp).value_or(Xdp_);
      Xq_   = reader.readReal(Params::Xq).value_or(Xq_);
      Xqp_  = reader.readReal(Params::Xqp).value_or(Xqp_);
      mva_  = reader.readReal(Params::mva).value_or(mva_);

      setDerivedParameters();
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void GenPwTwoAxis<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(Variable::ir, [this]
                    { return y_.getData()[static_cast<size_t>(GenPwTwoAxisInternalVariables::IR)]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[static_cast<size_t>(GenPwTwoAxisInternalVariables::II)]; });
      monitor_->set(Variable::p, [this]
                    { return y_.getData()[static_cast<size_t>(GenPwTwoAxisInternalVariables::PE)]; });
      monitor_->set(Variable::q, [this]
                    { return Vi() * y_.getData()[static_cast<size_t>(GenPwTwoAxisInternalVariables::IR)] - Vr() * y_.getData()[static_cast<size_t>(GenPwTwoAxisInternalVariables::II)]; });
      monitor_->set(Variable::delta, [this]
                    { return y_.getData()[static_cast<size_t>(GenPwTwoAxisInternalVariables::DELTA)]; });
      monitor_->set(Variable::omega, [this]
                    { return y_.getData()[static_cast<size_t>(GenPwTwoAxisInternalVariables::OMEGA)]; });
      monitor_->set(Variable::ifd, [this]
                    { return y_.getData()[static_cast<size_t>(GenPwTwoAxisInternalVariables::IFD)]; });
    }

    /**
     * @brief Log the time constant warning
     *
     * @note Printed at most once per model type.
     */
    template <typename scalar_type, typename index_type>
    void GenPwTwoAxis<scalar_type, index_type>::logTimeConstantWarning()
    {
      Log::warning() << "GenPwTwoAxis: Tdop and Tqop below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void GenPwTwoAxis<scalar_type, index_type>::setDerivedParameters()
    {
      if (Tdop_ < TIME_CONSTANT_MINIMUM || Tqop_ < TIME_CONSTANT_MINIMUM)
      {
        static std::atomic<bool> time_constant_warning_flag_{false};
        if (!time_constant_warning_flag_.exchange(true))
        {
          logTimeConstantWarning();
        }
      }

      Tdop_ = std::max(Tdop_, TIME_CONSTANT_MINIMUM);
      Tqop_ = std::max(Tqop_, TIME_CONSTANT_MINIMUM);

      this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
    }

    template <typename scalar_type, typename index_type>
    scalar_type& GenPwTwoAxis<scalar_type, index_type>::Vr()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& GenPwTwoAxis<scalar_type, index_type>::Vi()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& GenPwTwoAxis<scalar_type, index_type>::Ir()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& GenPwTwoAxis<scalar_type, index_type>::Ii()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
    }
  } // namespace PhasorDynamics
} // namespace GridKit
