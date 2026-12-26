/**
 * @file Branch.hpp
 * @author Slaven Peles (peless@ornl.gov)
 * @brief Declaration of a phasor dynamics branch model.
 *
 * The model uses Cartesian coordinates.
 *
 */
#pragma once

#include <GridKit/Model/PhasorDynamics/Branch/BranchData.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Derived constants of `Branch`
    enum class BranchDerivedParameters : size_t
    {
      g11, ///< \f$g_{11}\f$ Conductance from bus 1 to bus 1
      b11, ///< \f$b_{11}\f$ Susceptance from bus 1 to bus 1
      g12, ///< \f$g_{12}\f$ Conductance from bus 2 to bus 1
      b12, ///< \f$b_{12}\f$ Susceptance from bus 2 to bus 1
      g21, ///< \f$g_{21}\f$ Conductance from bus 1 to bus 2
      b21, ///< \f$b_{21}\f$ Susceptance from bus 1 to bus 2
      g22, ///< \f$g_{22}\f$ Conductance from bus 2 to bus 2
      b22, ///< \f$b_{22}\f$ Susceptance from bus 2 to bus 2
    };

    /**
     * @brief Implementation of a line or off-nominal transformer branch between two buses.
     *
     * The model is implemented in Cartesian coordinates. Positive current
     * direction is into the buses.
     *
     */
    template <typename scalar_type, typename index_type>
    class Branch final : public Component<scalar_type, index_type>
    {
      using Component<scalar_type, index_type>::gridkit_component_id_;
      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::p_;
      using Component<scalar_type, index_type>::wb_;
      using Component<scalar_type, index_type>::h_;
      using Component<scalar_type, index_type>::variable_indices_;
      using Component<scalar_type, index_type>::residual_indices_;
      using Component<scalar_type, index_type>::allocated_;

    public:
      using ComponentT         = Component<scalar_type, index_type>;
      using ScalarT            = scalar_type;
      using IdxT               = index_type;
      using RealT              = typename Component<ScalarT, IdxT>::RealT;
      using BusT               = BusBase<ScalarT, IdxT>;
      using ModelDataT         = BranchData<RealT, IdxT>;
      using MonitorT           = Model::VariableMonitor<Branch, BranchData>;
      using InternalVariablesT = Utilities::EmptyEnum;
      using DerivedParametersT = BranchDerivedParameters;

      static constexpr bool NONLINEAR_VARIABLES  = false;
      static constexpr bool NONLINEAR_PARAMETERS = false;

      explicit Branch(const ModelDataT& data);

      BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts()
      {
        return bus_ports_;
      }

      const BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts() const
      {
        return bus_ports_;
      }

      virtual ~Branch();

      virtual int setGridKitComponentID(IdxT) override final;
      virtual int allocate() override final;
      virtual int initialize() override final;
      virtual int tagDifferentiable() override final;
      virtual int setAbsoluteTolerance(RealT rel_tol) override final;
      virtual int evaluateResidual() override final;
      virtual int evaluateJacobian() override final;
      virtual int evaluateParameterJacobian() override final;
      virtual int evaluateHessian() override final;

      __attribute__((always_inline)) inline void setDerivedParameters(ScalarT* p) const override final;

      virtual Model::ConfigurationChecks verify() const override final;

      int setInService(bool in_service);

      void setR(RealT R)
      {
        p_.getData()[static_cast<size_t>(BranchParameters::R)] = R;
        this->applyParameters();
      }

      void setX(RealT X)
      {
        p_.getData()[static_cast<size_t>(BranchParameters::X)] = X;
        this->applyParameters();
      }

      void setG(RealT G)
      {
        p_.getData()[static_cast<size_t>(BranchParameters::G)] = G;
        this->applyParameters();
      }

      void setB(RealT B)
      {
        p_.getData()[static_cast<size_t>(BranchParameters::B)] = B;
        this->applyParameters();
      }

      void setTap(RealT tap)
      {
        tap_ = tap;
        this->applyParameters();
      }

      void setPhase(RealT phase)
      {
        phase_ = phase;
        this->applyParameters();
      }

      const Model::VariableMonitorBase* getMonitor() const override;

      __attribute__((always_inline)) inline int evaluateBusResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* p,
          ScalarT*       h) const override final;

    private:
      void initializeParameters(const ModelDataT& data);
      void initializeMonitor();

      /// Currents into the buses at the present bus voltages, in port order
      const ScalarT* terminalCurrents();

      ScalarT& Vr1()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus1>()->Vr();
      }

      ScalarT& Vi1()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus1>()->Vi();
      }

      ScalarT& Ir1()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus1>()->Ir();
      }

      ScalarT& Ii1()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus1>()->Ii();
      }

      ScalarT& Vr2()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus2>()->Vr();
      }

      ScalarT& Vi2()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus2>()->Vi();
      }

      ScalarT& Ir2()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus2>()->Ir();
      }

      ScalarT& Ii2()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus2>()->Ii();
      }

      BusPorts<ScalarT, IdxT, ModelDataT> bus_ports_;
      RealT                               tap_{1.0};
      RealT                               phase_{0.0};
      RealT                               in_service_{1.0}; ///< 1 in service, 0 out of service
      IdxT                                bus1_id_{0};
      IdxT                                bus2_id_{0};

      /// Variable monitor
      std::unique_ptr<MonitorT> monitor_;
    };

  } // namespace PhasorDynamics
} // namespace GridKit
