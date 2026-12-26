#pragma once

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Objective/SignalObjectiveData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `SignalObjective`
    enum class SignalObjectiveInternalVariables : size_t
    {
    };

    /// External variables of a `SignalObjective`
    enum class SignalObjectiveExternalVariables : size_t
    {
      INPUT, ///< Signal of the objective
    };

    /**
     * @brief Integrand of the objective in the deviation of a signal from its reference
     */
    template <typename scalar_type, typename index_type>
    class SignalObjective final : public Component<scalar_type, index_type>
    {
      using Component<scalar_type, index_type>::allocated_;
      using Component<scalar_type, index_type>::g_;
      using Component<scalar_type, index_type>::gridkit_component_id_;
      using Component<scalar_type, index_type>::p_;
      using Component<scalar_type, index_type>::ws_;
      using Component<scalar_type, index_type>::ws_indices_;

    public:
      using ComponentT         = Component<scalar_type, index_type>;
      using ScalarT            = scalar_type;
      using IdxT               = index_type;
      using RealT              = typename Component<ScalarT, IdxT>::RealT;
      using ModelDataT         = SignalObjectiveData<RealT, IdxT>;
      using SignalPortsT       = SignalPorts<ScalarT, ModelDataT>;
      using InternalVariablesT = SignalObjectiveInternalVariables;
      using DerivedParametersT = Utilities::EmptyEnum;

      SignalObjective(const ModelDataT& data);
      ~SignalObjective() = default;

      int setGridKitComponentID(IdxT) override final;
      int allocate() override final;
      int setSignalIndices() override final;
      int initialize() override final;
      int tagDifferentiable() override final;
      int setAbsoluteTolerance(RealT) override final;
      int evaluateResidual() override final;
      int evaluateJacobian() override final;
      int evaluateParameterJacobian() override final;
      int evaluateHessian() override final;
      int evaluateIntegrandJacobian() override final;

      __attribute__((always_inline)) inline int evaluateInternalIntegrand(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          const ScalarT* p,
          ScalarT*       g) const override final;

      Model::ConfigurationChecks verify() const override final;

      SignalPortsT& getPorts()
      {
        return ports_;
      }

    private:
      void initializeParameters(const ModelDataT& data);

      SignalPortsT ports_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
