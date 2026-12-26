#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Objective/SignalObjective.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    SignalObjective<scalar_type, index_type>::SignalObjective(const ModelDataT& data)
      : ComponentT(std::type_identity<SignalObjective>{})
    {
      initializeParameters(data);
    }

    template <typename scalar_type, typename index_type>
    SignalObjective<scalar_type, index_type>::~SignalObjective() = default;

    template <typename scalar_type, typename index_type>
    void SignalObjective<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Parameters = typename ModelDataT::Parameters;

      const Model::ParameterReader reader(data, "SignalObjective");

      ScalarT* p = p_.getData();

      p[static_cast<size_t>(Parameters::Kl)]  = reader.readReal(Parameters::Kl).value_or(ZERO<RealT>);
      p[static_cast<size_t>(Parameters::Kq)]  = reader.readReal(Parameters::Kq).value_or(ONE<RealT>);
      p[static_cast<size_t>(Parameters::ref)] = reader.readReal(Parameters::ref).value_or(ZERO<RealT>);
    }

    template <typename scalar_type, typename index_type>
    int SignalObjective<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int SignalObjective<scalar_type, index_type>::allocate()
    {
      g_.resize(1);

      allocated_ = true;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks SignalObjective<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks;

      auto input_port = ports_.in.template get<SignalObjectiveSignalInputs::input>();
      checks.check(input_port.connected(), "required input signal is not attached");
      checks.check(!input_port.connected() || input_port.linked(), "input signal attached with no linked source");

      return checks;
    }

    /**
     * @brief Set the system variable index of the input signal
     */
    template <typename scalar_type, typename index_type>
    int SignalObjective<scalar_type, index_type>::setSignalIndices()
    {
      ws_indices_[0] = ports_.in.template get<SignalObjectiveSignalInputs::input>().signalVariableIndex();
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int SignalObjective<scalar_type, index_type>::initialize()
    {
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int SignalObjective<scalar_type, index_type>::tagDifferentiable()
    {
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int SignalObjective<scalar_type, index_type>::setAbsoluteTolerance(RealT)
    {
      return 0;
    }

    /**
     * @brief Read the input signal. There is no residual.
     */
    template <typename scalar_type, typename index_type>
    int SignalObjective<scalar_type, index_type>::evaluateResidual()
    {
      ws_.getData()[0] = ports_.in.template get<SignalObjectiveSignalInputs::input>().readSignal();
      return 0;
    }

    /**
     * @brief Evaluate the integrand of the objective
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int SignalObjective<scalar_type, index_type>::evaluateInternalIntegrand(
        [[maybe_unused]] const ScalarT* y,
        [[maybe_unused]] const ScalarT* yp,
        [[maybe_unused]] const ScalarT* wb,
        const ScalarT*                  ws,
        const ScalarT*                  p,
        ScalarT*                        g) const
    {
      const ScalarT Kl  = p[static_cast<size_t>(SignalObjectiveParameters::Kl)];
      const ScalarT Kq  = p[static_cast<size_t>(SignalObjectiveParameters::Kq)];
      const ScalarT ref = p[static_cast<size_t>(SignalObjectiveParameters::ref)];

      const ScalarT deviation = ws[static_cast<size_t>(SignalObjectiveExternalVariables::INPUT)] - ref;

      g[0] = (Kl + Kq * deviation) * deviation;
      return 0;
    }

    /**
     * @brief Construct the empty Jacobian of a component without a residual
     */
    template <typename scalar_type, typename index_type>
    int SignalObjective<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCoo();
    }

    template <typename scalar_type, typename index_type>
    int SignalObjective<scalar_type, index_type>::evaluateParameterJacobian()
    {
      return 0;
    }
  } // namespace PhasorDynamics
} // namespace GridKit
