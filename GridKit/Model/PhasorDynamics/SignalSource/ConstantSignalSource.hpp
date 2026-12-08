#pragma once

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/PhasorDynamics/SignalSource/ConstantSignalSourceData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    class SteadyStateLayout;

    /// Internal variables for ConstantSignalSource
    enum class ConstantSignalSourceInternalVariables : size_t
    {
    };

    /// No external variables for ConstantSignalSource
    enum class ConstantSignalSourceExternalVariables : size_t
    {
    };

    enum class ConstantSignalSourceSteadyStateEquations : size_t
    {
      REAL,
      IMAGINARY,
    };

    /**
     * @brief Constant signal source component
     *
     * This class emits a constant complex value on two output signals (real and
     * imaginary).
     */
    template <typename scalar_type, typename index_type>
    class ConstantSignalSource : public Component<scalar_type, index_type>
    {
      using Component<scalar_type, index_type>::gridkit_component_id_;
      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::allocated_;

    private:
      using ScalarT        = scalar_type;
      using IdxT           = index_type;
      using RealT          = typename Component<ScalarT, IdxT>::RealT;
      using ModelDataT     = ConstantSignalSourceData<RealT, IdxT>;
      using SignalNodeSetT = SignalNodeSet<ScalarT, IdxT>;
      using SignalPortsT   = SignalPorts<ScalarT, ModelDataT>;

    public:
      __attribute__((always_inline)) inline int evaluateSteadyStateResidual(
          const ScalarT*, const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);

      ConstantSignalSource(const ModelDataT& data);
      ~ConstantSignalSource();

      int setGridKitComponentID(IdxT) override final;
      int allocate() override final;
      int initialize() override final;
      int tagDifferentiable() override final;
      int setAbsoluteTolerance(RealT) override final;
      int evaluateResidual() override final;
      int evaluateJacobian() override final;

      Model::ConfigurationChecks verify() const override final;

      ScalarT real() const
      {
        return s_real_;
      }

      ScalarT imag() const
      {
        return s_imag_;
      }

      SignalPortsT& getPorts()
      {
        return ports_;
      }

    private:
      /// Real part of source value
      ScalarT s_real_{0.0};
      /// Imaginary part of source value
      ScalarT s_imag_{0.0};

      // Placeholders for variable indices
      IdxT sr_index_{INVALID_INDEX<IdxT>};
      IdxT si_index_{INVALID_INDEX<IdxT>};

      /// Component ports
      SignalPortsT ports_;

      // Parameter initialization function
      void initializeParameters(const ModelDataT& data);
    };

    void bindSteadyState(SteadyStateLayout& layout, ConstantSignalSource<double, size_t>& model, const ConstantSignalSourceData<double, size_t>& data);

  } // namespace PhasorDynamics
} // namespace GridKit
