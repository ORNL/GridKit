/**
 * @file PfqrgImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the PFQRG regulator model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PFQRG/Pfqrg.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PFQRG/PfqrgData.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a PFQRG regulator from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Pfqrg<scalar_type, index_type>::Pfqrg(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<PfqrgInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Pfqrg<scalar_type, index_type>::~Pfqrg()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Pfqrg<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Pfqrg<scalar_type, index_type>::allocate()
      {
        const auto VSS = static_cast<size_t>(PfqrgInternalVariables::VSS);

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

        const auto signal_size = Utilities::enum_size<PfqrgExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<PfqrgSignalOutputs::output>())
        {
          port.link(&y[VSS], &(this->getVariableIndex(static_cast<IdxT>(VSS))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the PFQRG configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Pfqrg<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Pfqrg");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(J_ == 0 || J_ == 1, "J must be zero or one");
        checks.check(Kp_ > ZERO<RealT> || Ki_ > ZERO<RealT>, "Kp and Ki must not both be zero");
        checks.check(Max_ > ZERO<RealT>, "Max must be positive");
        checks.check(ports_.in.template get<PfqrgSignalInputs::ir>().connected(), "ir input signal must be assigned");
        checks.check(ports_.in.template get<PfqrgSignalInputs::ii>().connected(), "ii input signal must be assigned");

        auto check_attached_signal = [&]<PfqrgSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<PfqrgSignalInputs::ir>("ir");
        check_attached_signal.template operator()<PfqrgSignalInputs::ii>("ii");
        check_attached_signal.template operator()<PfqrgSignalInputs::qref>("qref");
        check_attached_signal.template operator()<PfqrgSignalInputs::pfref>("pfref");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Pfqrg<scalar_type, index_type>::initialize()
      {
        const auto XI  = static_cast<size_t>(PfqrgInternalVariables::XI);
        const auto VSS = static_cast<size_t>(PfqrgInternalVariables::VSS);

        if (!this->verifyAndLog())
        {
          Log::error() << "Pfqrg: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        y[XI]  = ZERO<RealT>;
        y[VSS] = output_;

        ports_.in.template get<PfqrgSignalInputs::ir>().writeValue(ScalarT{ir_});
        ports_.in.template get<PfqrgSignalInputs::ii>().writeValue(ScalarT{ii_});
        ports_.in.template get<PfqrgSignalInputs::qref>().writeValue(ScalarT{qref_});
        ports_.in.template get<PfqrgSignalInputs::pfref>().writeValue(ScalarT{pfref_});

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
      int Pfqrg<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XI  = static_cast<size_t>(PfqrgInternalVariables::XI);
        const auto VSS = static_cast<size_t>(PfqrgInternalVariables::VSS);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XI]  = true;
        tag_[VSS] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Pfqrg<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Pfqrg<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR    = static_cast<size_t>(PfqrgExternalVariables::IR);
        const auto II    = static_cast<size_t>(PfqrgExternalVariables::II);
        const auto QREF  = static_cast<size_t>(PfqrgExternalVariables::QREF);
        const auto PFREF = static_cast<size_t>(PfqrgExternalVariables::PFREF);

        ws_indices_[IR]    = ports_.in.template get<PfqrgSignalInputs::ir>().signalVariableIndex();
        ws_indices_[II]    = ports_.in.template get<PfqrgSignalInputs::ii>().signalVariableIndex();
        ws_indices_[QREF]  = ports_.in.template get<PfqrgSignalInputs::qref>().signalVariableIndex();
        ws_indices_[PFREF] = ports_.in.template get<PfqrgSignalInputs::pfref>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Pfqrg<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR    = static_cast<size_t>(PfqrgExternalVariables::IR);
        const auto II    = static_cast<size_t>(PfqrgExternalVariables::II);
        const auto QREF  = static_cast<size_t>(PfqrgExternalVariables::QREF);
        const auto PFREF = static_cast<size_t>(PfqrgExternalVariables::PFREF);

        auto* ws = ws_.getData();

        ws[IR]    = ports_.in.template get<PfqrgSignalInputs::ir>().readSignal();
        ws[II]    = ports_.in.template get<PfqrgSignalInputs::ii>().readSignal();
        ws[QREF]  = ports_.in.template get<PfqrgSignalInputs::qref>().readSignal();
        ws[PFREF] = ports_.in.template get<PfqrgSignalInputs::pfref>().readSignal();

        auto* wb = wb_.getData();
        wb[0]    = Vr();
        wb[1]    = Vi();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, wb, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Pfqrg<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Pfqrg<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto XI  = static_cast<size_t>(PfqrgInternalVariables::XI);
        const auto VSS = static_cast<size_t>(PfqrgInternalVariables::VSS);

        const auto IR    = static_cast<size_t>(PfqrgExternalVariables::IR);
        const auto II    = static_cast<size_t>(PfqrgExternalVariables::II);
        const auto QREF  = static_cast<size_t>(PfqrgExternalVariables::QREF);
        const auto PFREF = static_cast<size_t>(PfqrgExternalVariables::PFREF);

        const ScalarT xi  = y[XI];
        const ScalarT vss = y[VSS];

        const ScalarT xi_dot  = yp[XI];
        const ScalarT vss_dot = yp[VSS];

        const ScalarT ir    = this->toComponentBase(ws[IR]);
        const ScalarT ii    = this->toComponentBase(ws[II]);
        const ScalarT qref  = this->toComponentBase(ws[QREF]);
        const ScalarT pfref = ws[PFREF];

        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT pt   = vtr * ir + vti * ii;
        const ScalarT qt   = vti * ir - vtr * ii;
        const ScalarT pa   = std::sqrt(pt * pt + EPS_ * EPS_);
        const ScalarT sa   = std::sqrt(pt * pt + qt * qt + EPS_ * EPS_);
        const ScalarT dt   = qt * std::sqrt(qt * qt + EPS_ * EPS_) / (sa * (sa + pa));
        const ScalarT dref = TWO<RealT> * Math::sigmoid(pfref) - ONE<RealT> - pfref;
        const ScalarT err  = q_on_ * (qref - qt) + (ONE<RealT> - q_on_) * (dref - dt);

        f[XI]  = -xi_dot + Ki_ * err;
        f[VSS] = -vss_dot + (Math::clamp(xi + Kp_ * err, -Max_, Max_) - vss) / Tout_;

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
      void Pfqrg<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Pfqrg");
        const Model::ParameterReader    reader(data, "Pfqrg");

        output_ = initial_values.readReal(InitialValue::output).value_or(output_);
        ir_     = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_     = initial_values.readReal(InitialValue::ii).value_or(ii_);
        qref_   = initial_values.readReal(InitialValue::qref).value_or(qref_);
        pfref_  = initial_values.readReal(InitialValue::pfref).value_or(pfref_);

        mva_ = reader.readReal(Params::mva).value_or(mva_);
        J_   = reader.readInteger(Params::J).value_or(J_);
        Kp_  = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_  = reader.readNonNegative(Params::Ki).value_or(Ki_);
        Max_ = reader.readReal(Params::Max).value_or(Max_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Pfqrg<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vss, [this]
                      { return y_.getData()[static_cast<size_t>(PfqrgInternalVariables::VSS)]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Pfqrg<scalar_type, index_type>::setDerivedParameters()
      {
        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        q_on_ = static_cast<RealT>(J_ == 1);
        EPS_  = static_cast<RealT>(1.0e-3);
        Tout_ = static_cast<RealT>(1.0e-3);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Pfqrg<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Pfqrg<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
