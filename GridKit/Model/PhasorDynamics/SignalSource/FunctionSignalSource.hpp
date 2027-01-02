#pragma once

#include <functional>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SignalSource/FunctionSignalSourceData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorSet.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables for FunctionSignalSource
    enum class FunctionSignalSourceInternalVariables : size_t
    {
    };

    /// No external variables for FunctionSignalSource
    enum class FunctionSignalSourceExternalVariables : size_t
    {
    };

    /**
     * @brief Function signal source component
     *
     * This class emits the real and imaginary parts of a complex value as
     * functions of time.
     */
    template <typename scalar_type, typename index_type>
    class FunctionSignalSource : public Component<scalar_type, index_type>
    {
      using Component<scalar_type, index_type>::gridkit_component_id_;
      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::allocated_;

    private:
      using ScalarT             = scalar_type;
      using IdxT                = index_type;
      using RealT               = typename Component<ScalarT, IdxT>::RealT;
      using FuncT               = std::function<ScalarT(RealT)>;
      using ModelDataT          = FunctionSignalSourceData<RealT, IdxT>;
      using SignalConnectorSetT = Signals::SignalConnectorSet<ScalarT, IdxT>;
      using SignalOut           = FunctionSignalSourceSignalOutputs;
      using SignalPortsT        = Signals::SignalPorts<ScalarT, ModelDataT>;

    public:
      FunctionSignalSource(const ModelDataT& data = {});
      ~FunctionSignalSource();

      int setGridKitComponentID(IdxT) override final;
      int allocate() override final;
      int initialize() override final;
      int tagDifferentiable() override final;
      int setAbsoluteTolerance(RealT) override final;
      int evaluateResidual() override final;
      int evaluateJacobian() override final;

      Model::ConfigurationChecks verify() const override final;

      void updateTime(RealT t, RealT a) override;

      void setFunction(SignalOut output, FuncT f);

      SignalPortsT& getPorts()
      {
        return ports_;
      }

    private:
      const FuncT f_default_ = [](auto)
      { return static_cast<ScalarT>(0.0); };

      FuncT parseFunction(const std::string& expr);

      FuncT f_real_{f_default_};
      FuncT f_imag_{f_default_};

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
  } // namespace PhasorDynamics
} // namespace GridKit
