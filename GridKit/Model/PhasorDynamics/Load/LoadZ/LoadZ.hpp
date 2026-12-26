#pragma once

#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZ/LoadZData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `LoadZ`
    enum class LoadZInternalVariables : size_t
    {
      IR, ///< \f$I_r\f$
      II, ///< \f$I_i\f$
    };

    /// Derived constants of `LoadZ`
    enum class LoadZDerivedParameters : size_t
    {
      g, ///< \f$g\f$ Conductance
      b, ///< \f$b\f$ Susceptance
    };

    /*!
     * @brief Implementation of a constant load.
     *
     */
    template <typename scalar_type, typename index_type>
    class LoadZ final : public Component<scalar_type, index_type>
    {
      using Component<scalar_type, index_type>::gridkit_component_id_;
      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::p_;
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::abs_tol_;
      using Component<scalar_type, index_type>::tag_;
      using Component<scalar_type, index_type>::wb_;
      using Component<scalar_type, index_type>::h_;
      using Component<scalar_type, index_type>::f_;
      using Component<scalar_type, index_type>::variable_indices_;
      using Component<scalar_type, index_type>::residual_indices_;
      using Component<scalar_type, index_type>::allocated_;

    public:
      using ComponentT         = Component<scalar_type, index_type>;
      using ScalarT            = scalar_type;
      using IdxT               = index_type;
      using RealT              = typename Component<ScalarT, IdxT>::RealT;
      using BusT               = BusBase<ScalarT, IdxT>;
      using ModelDataT         = LoadZData<RealT, IdxT>;
      using MonitorT           = Model::VariableMonitor<LoadZ, LoadZData>;
      using InternalVariablesT = LoadZInternalVariables;
      using DerivedParametersT = LoadZDerivedParameters;

      static constexpr bool NONLINEAR_VARIABLES  = false;
      static constexpr bool NONLINEAR_PARAMETERS = false;

      explicit LoadZ(const ModelDataT& data);

      BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts()
      {
        return bus_ports_;
      }

      const BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts() const
      {
        return bus_ports_;
      }

      virtual ~LoadZ();

      virtual int setGridKitComponentID(IdxT) override final;
      virtual int allocate() override final;
      virtual int initialize() override final;
      virtual int tagDifferentiable() override final;
      virtual int setAbsoluteTolerance(RealT) override final;
      virtual int evaluateResidual() override final;
      virtual int evaluateJacobian() override final;
      int         evaluateParameterJacobian() override final;
      int         evaluateHessian() override final;

      __attribute__((always_inline)) inline void setDerivedParameters(ScalarT* p) const override final;

      Model::ConfigurationChecks verify() const override final
      {
        Model::ConfigurationChecks checks("LoadZ");
        bus_ports_.verify(checks);
        return checks;
      }

    public:
      void setR(RealT R)
      {
        p_.getData()[static_cast<size_t>(LoadZParameters::R)] = R;
        this->applyParameters();
      }

      void setX(RealT X)
      {
        p_.getData()[static_cast<size_t>(LoadZParameters::X)] = X;
        this->applyParameters();
      }

    private:
      void initializeParameters(const ModelDataT& data);
      void initializeMonitor();

      ScalarT& Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      ScalarT& Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

      ScalarT& Ir()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
      }

      ScalarT& Ii()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
      }

      const Model::VariableMonitorBase* getMonitor() const override;

    public:
      __attribute__((always_inline)) inline int evaluateBusResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* p,
          ScalarT*       h) const override final;
      __attribute__((always_inline)) inline int evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          const ScalarT* p,
          ScalarT*       f) const override final;

    private:
      BusPorts<ScalarT, IdxT, ModelDataT> bus_ports_;

      std::unique_ptr<MonitorT> monitor_;
    };

  } // namespace PhasorDynamics
} // namespace GridKit
