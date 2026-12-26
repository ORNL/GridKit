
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
      size_ = 2;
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
      y[0]    = s_real_;
      y[1]    = s_imag_;

      if (auto sr_port = ports_.out.template get<SignalOut::sr>())
      {
        sr_port.link(&y[0], &this->getVariableIndex(0), &s_real_);
      }
      if (auto si_port = ports_.out.template get<SignalOut::si>())
      {
        si_port.link(&y[1], &this->getVariableIndex(1), &s_imag_);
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
      auto* y = y_.getData();
      y[0]    = s_real_;
      y[1]    = s_imag_;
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
      evaluateInternalResidual(y_.getData(), yp_.getData(), nullptr, f_.getData());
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
        ScalarT*                        f)
    {
      f[0] = -y[0] + s_real_;
      f[1] = -y[1] + s_imag_;
      return 0;
    }

  } // namespace PhasorDynamics
} // namespace GridKit
