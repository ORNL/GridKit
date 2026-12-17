
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalSource/ConstantSignalSource.hpp>
#include <GridKit/Model/PhasorDynamics/SignalSource/ConstantSignalSourceData.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Construct with values from input data
     */
    template <typename scalar_type, typename index_type>
    ConstantSignalSource<scalar_type, index_type>::ConstantSignalSource(const ModelDataT& data)
    {
      initializeParameters(data);
      if (!data.initial_values.empty())
      {
        using InitialValue = typename ModelDataT::InitialValues;
        const Model::InitialValueReader initial_values(data, "ConstantSignalSource");
        sr_                       = initial_values.requireReal(InitialValue::sr);
        si_                       = initial_values.requireReal(InitialValue::si);
        this->has_initial_values_ = true;
      }
      size_ = 0;
    }

    template <typename scalar_type, typename index_type>
    ConstantSignalSource<scalar_type, index_type>::~ConstantSignalSource()
    {
    }

    /**
     * @brief Set value from input data
     */
    template <typename scalar_type, typename index_type>
    void ConstantSignalSource<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Parameters = ModelDataT::Parameters;

      const Model::ParameterReader reader(data, "ConstantSignalSource");

      if (const auto sr = reader.readReal(Parameters::Sr))
      {
        s_real_ = *sr;
      }
      if (const auto si = reader.readReal(Parameters::Si))
      {
        s_imag_ = *si;
      }
    }

    /**
     * @brief Set the component ID
     */
    template <typename scalar_type, typename index_type>
    int ConstantSignalSource<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /**
     * @brief Link up assigned signal nodes
     */
    template <typename scalar_type, typename index_type>
    int ConstantSignalSource<scalar_type, index_type>::allocate()
    {
      using SignalOut = ConstantSignalSourceSignalOutputs;

      if (auto sr_port = ports_.out.template get<SignalOut::sr>())
      {
        sr_port.link(&s_real_, &sr_index_);
      }
      if (auto si_port = ports_.out.template get<SignalOut::si>())
      {
        si_port.link(&s_imag_, &si_index_);
      }

      allocated_ = true;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks ConstantSignalSource<scalar_type, index_type>::verify() const
    {
      return {};
    }

    template <typename scalar_type, typename index_type>
    int ConstantSignalSource<scalar_type, index_type>::initialize()
    {
      if (this->has_initial_values_
          && !(std::abs(static_cast<RealT>(s_real_) - sr_) <= INITIAL_STATE_TOLERANCE<RealT>
               && std::abs(static_cast<RealT>(s_imag_) - si_) <= INITIAL_STATE_TOLERANCE<RealT>) )
      {
        Log::error() << "ConstantSignalSource: supplied output disagrees with source\n";
        return 1;
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    template <class State>
    void ConstantSignalSource<scalar_type, index_type>::steadyState(State& state) const
    {
      using V = typename ModelDataT::InitialValues;
      state.fix(V::sr, s_real_);
      state.fix(V::si, s_imag_);
    }

    template <typename scalar_type, typename index_type>
    int ConstantSignalSource<scalar_type, index_type>::tagDifferentiable()
    {
      return 0;
    }

    template <class scalar_type, typename index_type>
    int ConstantSignalSource<scalar_type, index_type>::setAbsoluteTolerance(RealT)
    {
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int ConstantSignalSource<scalar_type, index_type>::evaluateResidual()
    {
      return 0;
    }

    /**
     * @brief Construct the empty Jacobian for this stateless source.
     */
    template <typename scalar_type, typename index_type>
    int ConstantSignalSource<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCoo();
    }

  } // namespace PhasorDynamics
} // namespace GridKit
