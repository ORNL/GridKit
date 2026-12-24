/**
 * @file GenClassical.hpp
 * @author Abdourahman Barry (abdourahman@vt.edu)
 * @author Slaven Peles (peless@ornl.gov)
 * @brief Declaration of a classical generator model.
 *
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GenClassical/GenClassicalData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `GenClassical`
    enum class GenClassicalInternalVariables : size_t
    {
      DELTA, ///< \f$\delta\f$ rotor angle
      OMEGA, ///< \f$\omega\f$ speed deviation
      TE,    ///< \f$T_e\f$ electrical torque
    };

    /// External variables of a `GenClassical`
    enum class GenClassicalExternalVariables : size_t
    {
      VR,  ///< \f$V_r\f$ network real voltage
      VI,  ///< \f$V_i\f$ network imaginary voltage
      PM,  ///< \f$P_m\f$ mechanical power
      EFD, ///< \f$E_{fd}\f$ field voltage
    };

    enum class GenClassicalCouplingTerms : size_t
    {
      IR,
      II,
    };

    template <typename scalar_type, typename index_type>
    class GenClassical : public Component<scalar_type, index_type>
    {
      using Component<scalar_type, index_type>::gridkit_component_id_;
      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::w_size_;
      using Component<scalar_type, index_type>::h_size_;
      using Component<scalar_type, index_type>::nnz_;
      using Component<scalar_type, index_type>::time_;
      using Component<scalar_type, index_type>::alpha_;
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::w_;
      using Component<scalar_type, index_type>::f_;
      using Component<scalar_type, index_type>::h_;
      using Component<scalar_type, index_type>::abs_tol_;
      using Component<scalar_type, index_type>::tag_;
      using Component<scalar_type, index_type>::y_indices_;
      using Component<scalar_type, index_type>::w_indices_;
      using Component<scalar_type, index_type>::f_indices_;
      using Component<scalar_type, index_type>::h_indices_;
      using Component<scalar_type, index_type>::J_rows_buffer_;
      using Component<scalar_type, index_type>::J_cols_buffer_;
      using Component<scalar_type, index_type>::J_vals_buffer_;
      using Component<scalar_type, index_type>::freq_system_base_;

    private:
      using ScalarT      = scalar_type;
      using IdxT         = index_type;
      using RealT        = typename Component<ScalarT, IdxT>::RealT;
      using ModelDataT   = typename GenClassicalData<RealT, IdxT>::View;
      using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
      using MonitorT     = Model::VariableMonitor<GenClassical, GenClassicalData>;

      static constexpr auto DELTA = static_cast<size_t>(GenClassicalInternalVariables::DELTA);
      static constexpr auto OMEGA = static_cast<size_t>(GenClassicalInternalVariables::OMEGA);
      static constexpr auto TE    = static_cast<size_t>(GenClassicalInternalVariables::TE);

      static constexpr auto VR  = static_cast<size_t>(GenClassicalExternalVariables::VR);
      static constexpr auto VI  = static_cast<size_t>(GenClassicalExternalVariables::VI);
      static constexpr auto PM  = static_cast<size_t>(GenClassicalExternalVariables::PM);
      static constexpr auto EFD = static_cast<size_t>(GenClassicalExternalVariables::EFD);

      static constexpr auto IR = static_cast<size_t>(GenClassicalCouplingTerms::IR);
      static constexpr auto II = static_cast<size_t>(GenClassicalCouplingTerms::II);

    public:
      static constexpr const auto& manifest = GENCLASSICAL_MANIFEST;

      explicit GenClassical(const ModelDataT& data);

      BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts()
      {
        return bus_ports_;
      }

      const BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts() const
      {
        return bus_ports_;
      }

      ~GenClassical();

      int  setGridKitComponentID(IdxT) override final;
      int  allocate() override final;
      int  initialize() override final;
      int  tagDifferentiable() override final;
      int  setAbsoluteTolerance(RealT rel_tol) override final;
      void gather() override final;
      int  evaluateResidual() override final;
      void scatter() override final;

      Model::ConfigurationChecks verify() const override final;
      int                        setIndices() override final;

      // Still to be implemented
      int evaluateJacobian() override final;

      SignalPortsT& getPorts()
      {
        return ports_;
      }

      const Model::VariableMonitorBase* getMonitor() const override;

    private:
      void initializeParameters(const ModelDataT& data);
      /// Associate variable getter functions with enum values
      void initializeMonitor();
      void setDerivedParams();

    public:
      __attribute__((always_inline)) inline int evaluateInternalResidual(
          const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);
      __attribute__((always_inline)) inline int evaluateCouplingResidual(
          const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);

    private:
      /* Identification */
      BusPorts<ScalarT, IdxT, ModelDataT> bus_ports_;

      /// Component signal ports
      SignalPortsT ports_;

      /* Initial terminal current on system base */
      RealT ir_{0.0};
      RealT ii_{0.0};

      /* Input parameters */
      RealT H_{3.0};
      RealT D_{0.0};
      RealT Ra_{0.0};
      RealT Xdp_{0.2};
      RealT mva_base_{100.0};

      /* Derived parameters */
      RealT G_;
      RealT B_;

      /* Setpoints for control variables (determined at initialization) */

      /// Variable monitor
      std::unique_ptr<MonitorT> monitor_;

      /// Device operating point on system base.
      RealT pmech_{0.0};
      RealT efd_{0.0};
      RealT speed_{ZERO<RealT>};
      bool  in_service_{true};
    };

  } // namespace PhasorDynamics
} // namespace GridKit
