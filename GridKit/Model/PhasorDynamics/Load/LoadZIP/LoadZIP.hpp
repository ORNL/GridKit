#pragma once

#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZIP/LoadZIPData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `LoadZIP`
    enum class LoadZIPInternalVariables : size_t
    {
      IR, ///< \f$I_r\f$
      II, ///< \f$I_i\f$
    };

    /// External variables of a `LoadZIP`
    enum class LoadZIPExternalVariables : size_t
    {
      VR, ///< \f$V_r\f$
      VI, ///< \f$V_i\f$
    };

    /*!
     * @brief Implementation of a ZIP load.
     *
     */
    template <typename scalar_type, typename index_type>
    class LoadZIP : public Component<scalar_type, index_type>
    {
      using Component<scalar_type, index_type>::gridkit_component_id_;
      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::nnz_;
      using Component<scalar_type, index_type>::time_;
      using Component<scalar_type, index_type>::alpha_;
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::abs_tol_;
      using Component<scalar_type, index_type>::tag_;
      using Component<scalar_type, index_type>::wb_;
      using Component<scalar_type, index_type>::h_;
      using Component<scalar_type, index_type>::f_;
      using Component<scalar_type, index_type>::J_rows_buffer_;
      using Component<scalar_type, index_type>::J_cols_buffer_;
      using Component<scalar_type, index_type>::J_vals_buffer_;
      using Component<scalar_type, index_type>::variable_indices_;
      using Component<scalar_type, index_type>::residual_indices_;
      using Component<scalar_type, index_type>::allocated_;

    private:
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename Component<ScalarT, IdxT>::RealT;
      using BusT       = BusBase<ScalarT, IdxT>;
      using ModelDataT = LoadZIPData<RealT, IdxT>;
      using MonitorT   = Model::VariableMonitor<LoadZIP, LoadZIPData>;

    public:
      explicit LoadZIP(const ModelDataT& data);

      BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts()
      {
        return bus_ports_;
      }

      const BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts() const
      {
        return bus_ports_;
      }

      ~LoadZIP();

      int setGridKitComponentID(IdxT) override final;
      int allocate() override final;
      int initialize() override final;
      int tagDifferentiable() override final;
      int setAbsoluteTolerance(RealT rel_tol) override final;
      int evaluateResidual() override final;
      int evaluateJacobian() override final;
      int evaluateAdjointIntegrand() override final;
      int evaluateAdjointHessian() override final;

      std::vector<RealT*> parameters() override final
      {
        return {&alphaI_, &alphaP_};
      }

      void setDerivedParameters() override final;

      Model::ConfigurationChecks verify() const override final
      {
        Model::ConfigurationChecks checks("LoadZIP");
        bus_ports_.verify(checks);
        return checks;
      }

    public:
      void setAlphaI(RealT alphaI)
      {
        alphaI_ = alphaI;
        setDerivedParameters();
      }

      void setAlphaP(RealT alphaP)
      {
        alphaP_ = alphaP;
        setDerivedParameters();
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
          const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);
      __attribute__((always_inline)) inline int evaluateInternalResidual(
          const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);

    private:
      BusPorts<ScalarT, IdxT, ModelDataT> bus_ports_;
      /// Initial terminal current on system base
      RealT                               ir_{0};
      RealT                               ii_{0};
      /// ZIP anchor voltage, derived from the bus voltage at initialization
      RealT                               Vnom_{1.0};
      RealT                               alphaI_{0};
      RealT                               alphaP_{0};
      RealT                               G_{0};
      RealT                               B_{0};
      RealT                               alphaZ_{1.0};

      std::unique_ptr<MonitorT> monitor_;
    };

  } // namespace PhasorDynamics
} // namespace GridKit
