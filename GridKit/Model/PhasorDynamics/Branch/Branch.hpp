/**
 * @file Branch.hpp
 * @author Slaven Peles (peless@ornl.gov)
 * @brief Declaration of a phasor dynamics branch model.
 *
 * The model uses Cartesian coordinates.
 *
 */
#pragma once

#include <array>

#include <GridKit/Model/PhasorDynamics/Branch/BranchData.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/VariableMonitor.hpp>
#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    enum class BranchExternalVariables : size_t
    {
      VR1,
      VI1,
      VR2,
      VI2,
    };

    /// Current injections into the two terminal buses.
    enum class BranchTerminalCurrents : size_t
    {
      IR1,
      II1,
      IR2,
      II2,
    };

    /**
     * @brief Implementation of a line or off-nominal transformer branch between two buses.
     *
     * The model is implemented in Cartesian coordinates. Positive current
     * direction is into the buses.
     *
     */
    template <typename scalar_type, typename index_type>
    class Branch : public Component<scalar_type, index_type>
    {
      using Component<scalar_type, index_type>::gridkit_component_id_;
      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::nnz_;
      using Component<scalar_type, index_type>::time_;
      using Component<scalar_type, index_type>::alpha_;
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::tag_;
      using Component<scalar_type, index_type>::f_;
      using Component<scalar_type, index_type>::ws_;
      using Component<scalar_type, index_type>::ws_indices_;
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
      using ModelDataT = BranchData<RealT, IdxT>;
      using MonitorT   = Model::VariableMonitor<Branch, BranchData>;

      static constexpr auto VR1 = static_cast<size_t>(BranchExternalVariables::VR1);
      static constexpr auto VI1 = static_cast<size_t>(BranchExternalVariables::VI1);
      static constexpr auto VR2 = static_cast<size_t>(BranchExternalVariables::VR2);
      static constexpr auto VI2 = static_cast<size_t>(BranchExternalVariables::VI2);

      static constexpr auto IR1 = static_cast<size_t>(BranchTerminalCurrents::IR1);
      static constexpr auto II1 = static_cast<size_t>(BranchTerminalCurrents::II1);
      static constexpr auto IR2 = static_cast<size_t>(BranchTerminalCurrents::IR2);
      static constexpr auto II2 = static_cast<size_t>(BranchTerminalCurrents::II2);

      static constexpr auto NUM_CURRENTS = Utilities::enum_size<BranchTerminalCurrents>();
      using CurrentsT                    = std::array<ScalarT, NUM_CURRENTS>;

    public:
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

      int  setExternalVariableIndices() override final;
      void gather() override final;

      virtual int evaluateResidual() override final;
      virtual int evaluateJacobian() override final;

      virtual Model::ConfigurationChecks verify() const override final;

      __attribute__((always_inline)) inline int evaluateBusResidual(
          const ScalarT*, const ScalarT*, const ScalarT* ws, ScalarT* h);

      int setInService(bool in_service);

      void setR(RealT R)
      {
        R_ = R;
        setDerivedParams();
      }

      void setX(RealT X)
      {
        X_ = X;
        setDerivedParams();
      }

      void setG(RealT G)
      {
        G_ = G;
        setDerivedParams();
      }

      void setB(RealT B)
      {
        B_ = B;
        setDerivedParams();
      }

      void setTap(RealT tap)
      {
        tap_ = tap;
        setDerivedParams();
      }

      void setPhase(RealT phase)
      {
        phase_ = phase;
        setDerivedParams();
      }

      const Model::VariableMonitorBase* getMonitor() const override;

    private:
      void      initializeParameters(const ModelDataT& data);
      void      initializeMonitor();
      void      setDerivedParams();
      CurrentsT terminalCurrents();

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

    private:
      BusPorts<ScalarT, IdxT, ModelDataT> bus_ports_;
      RealT                               R_{0.0};
      RealT                               X_{0.01};
      RealT                               G_{0.0};
      RealT                               B_{0.0};
      RealT                               Gmag_{0.0};
      RealT                               Bmag_{0.0};
      RealT                               tap_{1.0};
      RealT                               phase_{0.0};
      RealT                               in_service_{1.0}; ///< 1 in service, 0 out of service
      IdxT                                bus1_id_{0};
      IdxT                                bus2_id_{0};

      RealT g11_{0.0};
      RealT b11_{0.0};
      RealT g12_{0.0};
      RealT b12_{0.0};
      RealT g21_{0.0};
      RealT b21_{0.0};
      RealT g22_{0.0};
      RealT b22_{0.0};

      /// Variable monitor
      std::unique_ptr<MonitorT> monitor_;
    };

  } // namespace PhasorDynamics
} // namespace GridKit
