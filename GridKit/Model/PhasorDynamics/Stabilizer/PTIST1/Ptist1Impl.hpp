/**
 * @file Ptist1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the PTIST1 stabilizer model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PTIST1/Ptist1.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PTIST1/Ptist1Data.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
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
       * @brief Construct a PTIST1 stabilizer from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ptist1<scalar_type, index_type>::Ptist1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Ptist1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Ptist1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Ptist1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Ptist1<scalar_type, index_type>::~Ptist1() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ptist1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Ptist1SignalOutputs::output>())
        {
          port.link(&y[VSS], &indices[VSS]);
        }
        return 0;
      }

      /**
       * @brief Validate the PTIST1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ptist1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ptist1");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(ports_.in.template get<Ptist1SignalInputs::ir>().connected(), "ir input signal must be assigned");
        checks.check(ports_.in.template get<Ptist1SignalInputs::ii>().connected(), "ii input signal must be assigned");
        checks.check(ports_.in.template get<Ptist1SignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Ptist1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Ptist1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT vtr = w[VR];
        const ScalarT vti = w[VI];
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT pelec{this->toComponentBase(pelec_)};

        const ScalarT ei  = vti + Xq_ * ir;
        const ScalarT er  = vtr - Xq_ * ii;
        const ScalarT x1  = std::atan2(ei, er);
        const ScalarT cth = er * std::cos(x1) + ei * std::sin(x1);
        const ScalarT sth = ei * std::cos(x1) - er * std::sin(x1);
        const ScalarT dth{TWO<RealT> * std::atan(sth / (std::sqrt(sth * sth + cth * cth + static_cast<RealT>(1.0e-12)) + cth))};
        const ScalarT w0{static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_)};
        const ScalarT x2 = dth / (DeltaTc_ * w0);

        y[X1]  = x1;
        y[X2]  = x2;
        y[X3]  = x2;
        y[X4]  = pelec;
        y[X5]  = pelec;
        y[X6]  = ZERO<RealT>;
        y[X7]  = ZERO<RealT>;
        y[YC]  = ZERO<RealT>;
        y[VSS] = output_;

        w[IR]    = ScalarT{ir_};
        w[II]    = ScalarT{ii_};
        w[PELEC] = ScalarT{pelec_};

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
      int Ptist1<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = true;
        tag_[X2] = true;
        tag_[X3] = true;
        tag_[X4] = true;
        tag_[X5] = true;
        tag_[X6] = true;
        tag_[X7] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ptist1<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Ptist1<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Ptist1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ptist1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Ptist1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT x1  = y[X1];
        const ScalarT x2  = y[X2];
        const ScalarT x3  = y[X3];
        const ScalarT x4  = y[X4];
        const ScalarT x5  = y[X5];
        const ScalarT x6  = y[X6];
        const ScalarT x7  = y[X7];
        const ScalarT yc  = y[YC];
        const ScalarT vss = y[VSS];

        const ScalarT x1_dot = yp[X1];
        const ScalarT x2_dot = yp[X2];
        const ScalarT x3_dot = yp[X3];
        const ScalarT x4_dot = yp[X4];
        const ScalarT x5_dot = yp[X5];
        const ScalarT x6_dot = yp[X6];
        const ScalarT x7_dot = yp[X7];

        const ScalarT ir    = this->toComponentBase(w[IR]);
        const ScalarT ii    = this->toComponentBase(w[II]);
        const ScalarT pelec = this->toComponentBase(w[PELEC]);

        const ScalarT ec  = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vtr = w[VR];
        const ScalarT vti = w[VI];

        const ScalarT w0   = static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_);
        const ScalarT er   = vtr - Xq_ * ii;
        const ScalarT ei   = vti + Xq_ * ir;
        const ScalarT sth  = ei * std::cos(x1) - er * std::sin(x1);
        const ScalarT cth  = er * std::cos(x1) + ei * std::sin(x1);
        const ScalarT dth  = TWO<RealT> * std::atan(sth / (std::sqrt(sth * sth + cth * cth + static_cast<RealT>(1.0e-12)) + cth));
        const ScalarT pacc = M_ / Tf_ * (x2 - x3) + x5 - x4;
        const ScalarT v6   = Math::leadlag(K_ * pacc, x6, T1_, T2_);
        const ScalarT v7   = Math::leadlag(v6, x7, T3_, T4_);

        f[X1]  = -x1_dot + dth / DeltaTc_;
        f[X2]  = -x2_dot + (dth / (DeltaTc_ * w0) - x2) / DeltaTf_;
        f[X3]  = -x3_dot + (x2 - x3) / Tf_;
        f[X4]  = -x4_dot + (pelec - x4) / DeltaTp_;
        f[X5]  = -x5_dot + (x4 - x5) / Tp_;
        f[X6]  = -x6_dot + (K_ * pacc - x6) / T2_;
        f[X7]  = -x7_dot + (v6 - x7) / T4_;
        f[YC]  = -yc + v7;
        f[VSS] = -vss + ec * tap(yc);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Deviation of the selected tap from unity
       *
       * Smooth form of the tap selection table.
       *
       * @param[in] x Controller output.
       * @return One minus the tap.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Ptist1<scalar_type, index_type>::tap(ScalarT x)
      {
        const RealT   x1     = static_cast<RealT>(0.002);
        const RealT   x2     = static_cast<RealT>(0.005);
        const RealT   x3     = static_cast<RealT>(0.01);
        const RealT   x4     = static_cast<RealT>(0.02);
        const RealT   x5     = static_cast<RealT>(0.04);
        const RealT   x6     = static_cast<RealT>(0.1);
        const ScalarT raise1 = static_cast<RealT>(0.002) * Math::above(x, x1);
        const ScalarT lower1 = static_cast<RealT>(0.002) * Math::above(-x, x1);
        const ScalarT raise2 = static_cast<RealT>(0.003) * Math::above(x, x2);
        const ScalarT lower2 = static_cast<RealT>(0.003) * Math::above(-x, x2);
        const ScalarT raise3 = static_cast<RealT>(0.005) * Math::above(x, x3);
        const ScalarT lower3 = static_cast<RealT>(0.005) * Math::above(-x, x3);
        const ScalarT raise4 = static_cast<RealT>(0.01) * Math::above(x, x4);
        const ScalarT lower4 = static_cast<RealT>(0.01) * Math::above(-x, x4);
        const ScalarT raise5 = static_cast<RealT>(0.02) * Math::above(x, x5);
        const ScalarT lower5 = static_cast<RealT>(0.02) * Math::above(-x, x5);
        const ScalarT raise6 = static_cast<RealT>(0.06) * Math::above(x, x6);
        const ScalarT lower6 = static_cast<RealT>(0.06) * Math::above(-x, x6);
        return (raise1 + raise2 + raise3 + raise4 + raise5 + raise6) - (lower1 + lower2 + lower3 + lower4 + lower5 + lower6);
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Ptist1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Ptist1");
        const Model::ParameterReader    reader(data, "Ptist1");

        output_ = initial_values.requireReal(InitialValue::output);
        ir_     = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_     = initial_values.readReal(InitialValue::ii).value_or(ii_);
        pelec_  = initial_values.readReal(InitialValue::pelec).value_or(pelec_);

        mva_     = reader.readReal(Params::mva).value_or(mva_);
        DeltaTf_ = reader.readNonNegative(Params::DeltaTf).value_or(DeltaTf_);
        DeltaTp_ = reader.readNonNegative(Params::DeltaTp).value_or(DeltaTp_);
        DeltaTc_ = reader.readNonNegative(Params::DeltaTc).value_or(DeltaTc_);
        Xq_      = reader.readReal(Params::Xq).value_or(Xq_);
        M_       = reader.readReal(Params::M).value_or(M_);
        Tp_      = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Tf_      = reader.readNonNegative(Params::Tf).value_or(Tf_);
        K_       = reader.readReal(Params::K).value_or(K_);
        T1_      = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_      = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_      = reader.readNonNegative(Params::T3).value_or(T3_);
        T4_      = reader.readNonNegative(Params::T4).value_or(T4_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ptist1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vss, [this]
                      { return y_.getData()[VSS]; });
        monitor_->set(Variable::yc, [this]
                      { return y_.getData()[YC]; });
        monitor_->set(Variable::speed, [this]
                      { return y_.getData()[X2]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ptist1<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<PTIST1_MANIFEST>({&DeltaTf_, &DeltaTp_, &DeltaTc_, &Tp_, &Tf_, &T2_, &T4_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }

    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
