#pragma once

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZIP/LoadZIP.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZIP/LoadZIPData.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /**
     * @brief Constructor for a zip load
     *
     * Model size:
     * - Number of equations = 0
     * - Number of internal variables = 0
     */
    template <typename scalar_type, typename index_type>
    LoadZIP<scalar_type, index_type>::LoadZIP(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);
      initializeMonitor();
      size_ = 0;
    }

    template <typename scalar_type, typename index_type>
    LoadZIP<scalar_type, index_type>::~LoadZIP()
    {
    }

    template <typename scalar_type, typename index_type>
    void LoadZIP<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Parameter    = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::ParameterReader    parameters(data, "LoadZIP");
      const Model::InitialValueReader initial_values(data, "LoadZIP");

      ir_     = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_     = initial_values.readReal(InitialValue::ii).value_or(ii_);
      alphaI_ = parameters.readReal(Parameter::alphaI).value_or(alphaI_);
      alphaP_ = parameters.readReal(Parameter::alphaP).value_or(alphaP_);

      setDerivedParams();
    }

    /**
     * @brief Set the component ID
     */
    template <typename scalar_type, typename index_type>
    int LoadZIP<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /*!
     * @brief allocate method computes sparsity pattern of the Jacobian.
     */
    template <typename scalar_type, typename index_type>
    int LoadZIP<scalar_type, index_type>::allocate()
    {
      if (!allocated_)
      {
        this->allocateVectors(size_);
      }

      auto size = static_cast<size_t>(size_); // avoid compiler warnings

      variable_indices_.resize(size);
      residual_indices_.resize(size);

      allocated_ = true;
      return 0;
    }

    /**
     * Initialization of the load model
     *
     */
    template <typename scalar_type, typename index_type>
    int LoadZIP<scalar_type, index_type>::initialize()
    {
      const ScalarT vr = Vr();
      const ScalarT vi = Vi();

      const RealT vm0 = static_cast<RealT>(std::sqrt(vr * vr + vi * vi));
      if (!(vm0 > RealT{0}) || !std::isfinite(vm0))
      {
        return 1;
      }
      Vnom_ = vm0;

      G_ = -(static_cast<RealT>(vr) * ir_ + static_cast<RealT>(vi) * ii_) / (Vnom_ * Vnom_);
      B_ = (static_cast<RealT>(vi) * ir_ - static_cast<RealT>(vr) * ii_) / (Vnom_ * Vnom_);
      setDerivedParams();

      return 0;
    }

    /**
     * \brief Identify differential variables.
     */
    template <typename scalar_type, typename index_type>
    int LoadZIP<scalar_type, index_type>::tagDifferentiable()
    {
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int LoadZIP<scalar_type, index_type>::setAbsoluteTolerance(RealT)
    {
      return 0;
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int LoadZIP<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*, const ScalarT*, const ScalarT* wb, ScalarT* h)
    {
      const ScalarT vr  = wb[0];
      const ScalarT vi  = wb[1];
      // A pure impedance is defined even at zero voltage.
      const ScalarT v2  = this->hasLinearResidual() ? ScalarT{1.0} : vr * vr + vi * vi;
      const ScalarT zip = alphaZ_ + alphaI_ * Vnom_ / std::sqrt(v2) + alphaP_ * (Vnom_ * Vnom_) / v2;

      h[0] = -(G_ * vr - B_ * vi) * zip;
      h[1] = -(G_ * vi + B_ * vr) * zip;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    std::array<scalar_type, 2> LoadZIP<scalar_type, index_type>::currentInjection()
    {
      const ScalarT          wb[] = {Vr(), Vi()};
      std::array<ScalarT, 2> h;
      evaluateBusResidual(nullptr, nullptr, wb, h.data());
      return h;
    }

    template <typename scalar_type, typename index_type>
    int LoadZIP<scalar_type, index_type>::evaluateResidual()
    {
      const auto [ir, ii]  = currentInjection();
      Ir()                += ir;
      Ii()                += ii;
      if (auto bus = bus_ports_.template get<ModelDataT::Buses::bus>(); bus->size() > 0)
      {
        bus->getResidual().setDataUpdated();
      }
      return 0;
    }

    /**
     * @brief Derived parameters
     *
     */
    template <typename scalar_type, typename index_type>
    void LoadZIP<scalar_type, index_type>::setDerivedParams()
    {
      alphaZ_ = ONE<RealT> - alphaI_ - alphaP_;
      this->setLinearResidual(alphaI_ == ZERO<RealT> && alphaP_ == ZERO<RealT>);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* LoadZIP<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void LoadZIP<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(Variable::ir, [this]
                    { return currentInjection()[0]; });
      monitor_->set(Variable::ii, [this]
                    { return currentInjection()[1]; });
      monitor_->set(Variable::im, [this]
                    {
                      const auto [ir, ii] = currentInjection();
                      return std::sqrt(ir * ir + ii * ii); });
      monitor_->set(Variable::p, [this]
                    {
                      const auto [ir, ii] = currentInjection();
                      return Vr() * ir + Vi() * ii; });
      monitor_->set(Variable::q, [this]
                    {
                      const auto [ir, ii] = currentInjection();
                      return Vi() * ir - Vr() * ii; });
    }

  } // namespace PhasorDynamics
} // namespace GridKit
