#pragma once

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/PhasorDynamics/SignalSource/ConstantSignalSourceData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables for ConstantSignalSource
    enum class ConstantSignalSourceInternalVariables : size_t
    {
      SR, ///< Real signal value
      SI, ///< Imaginary signal value
    };

    /// No external variables for ConstantSignalSource
    enum class ConstantSignalSourceExternalVariables : size_t
    {
    };

    /**
     * @brief Constant signal source component
     *
     * This class emits a constant complex value on two output signals (real and
     * imaginary).
     */
    template <typename scalar_type, typename index_type>
    class ConstantSignalSource final : public Component<scalar_type, index_type>
    {
      using Component<scalar_type, index_type>::gridkit_component_id_;
      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::allocated_;
      using Component<scalar_type, index_type>::p_;
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::f_;
      using Component<scalar_type, index_type>::tag_;
      using Component<scalar_type, index_type>::abs_tol_;
      using Component<scalar_type, index_type>::variable_indices_;
      using Component<scalar_type, index_type>::residual_indices_;

    public:
      using ComponentT         = Component<scalar_type, index_type>;
      using ScalarT            = scalar_type;
      using IdxT               = index_type;
      using RealT              = typename Component<ScalarT, IdxT>::RealT;
      using ModelDataT         = ConstantSignalSourceData<RealT, IdxT>;
      using SignalNodeSetT     = SignalNodeSet<ScalarT, IdxT>;
      using SignalPortsT       = SignalPorts<ScalarT, ModelDataT>;
      using InternalVariablesT = ConstantSignalSourceInternalVariables;
      using DerivedParametersT = Utilities::EmptyEnum;

      ConstantSignalSource(const ModelDataT& data);
      ~ConstantSignalSource();

      int setGridKitComponentID(IdxT) override final;
      int allocate() override final;
      int initialize() override final;
      int tagDifferentiable() override final;
      int setAbsoluteTolerance(RealT) override final;
      int evaluateResidual() override final;
      int evaluateJacobian() override final;
      int evaluateParameterJacobian() override final;
      int evaluateHessian() override final;

      __attribute__((always_inline)) inline int evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          const ScalarT* p,
          ScalarT*       f) const override final;

      Model::ConfigurationChecks verify() const override final;

      SignalPortsT& getPorts()
      {
        return ports_;
      }

    private:
      /// Component ports
      SignalPortsT ports_;

      // Parameter initialization function
      void initializeParameters(const ModelDataT& data);
    };
  } // namespace PhasorDynamics
} // namespace GridKit
