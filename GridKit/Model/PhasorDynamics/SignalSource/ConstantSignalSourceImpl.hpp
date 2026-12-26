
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
      : ComponentT(std::type_identity<ConstantSignalSource>{})
    {
      initializeParameters(data);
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

      ScalarT* p = p_.getData();

      p[static_cast<size_t>(Parameters::Sr)] = reader.readReal(Parameters::Sr).value_or(ZERO<RealT>);
      p[static_cast<size_t>(Parameters::Si)] = reader.readReal(Parameters::Si).value_or(ZERO<RealT>);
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
      const ScalarT* p = p_.getData();

      const RealT s_real = static_cast<RealT>(p[static_cast<size_t>(ConstantSignalSourceParameters::Sr)]);
      const RealT s_imag = static_cast<RealT>(p[static_cast<size_t>(ConstantSignalSourceParameters::Si)]);

      using SignalOut = ConstantSignalSourceSignalOutputs;

      if (!allocated_)
      {
        this->allocateVectors(size_);
      }

      const auto size = static_cast<size_t>(size_);
      tag_.assign(size, false);
      variable_indices_.resize(size);
      residual_indices_.resize(size);
      for (IdxT j = 0; j < size_; ++j)
      {
        this->setVariableIndex(j, j);
        this->setResidualIndex(j, j);
      }

      auto* y = y_.getData();
      y[0]    = s_real;
      y[1]    = s_imag;

      if (auto sr_port = ports_.out.template get<SignalOut::sr>())
      {
        sr_port.link(&y[0], &this->getVariableIndex(0), &p_.getData()[0]);
      }
      if (auto si_port = ports_.out.template get<SignalOut::si>())
      {
        si_port.link(&y[1], &this->getVariableIndex(1), &p_.getData()[1]);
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
      const ScalarT* p = p_.getData();

      const RealT s_real = static_cast<RealT>(p[static_cast<size_t>(ConstantSignalSourceParameters::Sr)]);
      const RealT s_imag = static_cast<RealT>(p[static_cast<size_t>(ConstantSignalSourceParameters::Si)]);

      auto* y = y_.getData();
      y[0]    = s_real;
      y[1]    = s_imag;
      y_.setDataUpdated();
      yp_.setToZero();

      if constexpr (std::is_same_v<ScalarT, DependencyTracking::Variable>)
      {
        this->initializeDependencyTrackingVariableNumbers();
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int ConstantSignalSource<scalar_type, index_type>::tagDifferentiable()
    {
      return 0;
    }

    template <class scalar_type, typename index_type>
    int ConstantSignalSource<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int ConstantSignalSource<scalar_type, index_type>::evaluateResidual()
    {
      evaluateInternalResidual(y_.getData(), yp_.getData(), nullptr, nullptr, p_.getData(), f_.getData());
      f_.setDataUpdated();
      return 0;
    }

    /**
     * @brief Set each signal to its parameter
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int ConstantSignalSource<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        [[maybe_unused]] const ScalarT* wb,
        [[maybe_unused]] const ScalarT* ws,
        const ScalarT*                  p,
        ScalarT*                        f) const
    {
      const ScalarT s_real = p[static_cast<size_t>(ConstantSignalSourceParameters::Sr)];
      const ScalarT s_imag = p[static_cast<size_t>(ConstantSignalSourceParameters::Si)];

      f[0] = -y[0] + s_real;
      f[1] = -y[1] + s_imag;
      return 0;
    }

  } // namespace PhasorDynamics
} // namespace GridKit
