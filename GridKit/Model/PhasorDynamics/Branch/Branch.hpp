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
#include <memory>

#include <GridKit/Model/PhasorDynamics/Branch/BranchData.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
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
      using Component<scalar_type, index_type>::J_rows_buffer_;
      using Component<scalar_type, index_type>::J_cols_buffer_;
      using Component<scalar_type, index_type>::J_vals_buffer_;
      using Component<scalar_type, index_type>::variable_indices_;
      using Component<scalar_type, index_type>::residual_indices_;
      using Component<scalar_type, index_type>::allocated_;

    private:
      using ScalarT      = scalar_type;
      using IdxT         = index_type;
      using RealT        = typename Component<ScalarT, IdxT>::RealT;
      using BusT         = BusBase<ScalarT, IdxT>;
      using ModelDataT   = BranchData<RealT, IdxT>;
      using SignalNodeT  = SignalNode<ScalarT, IdxT>;
      using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
      using MonitorT     = Model::VariableMonitor<Branch, BranchData>;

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

      SignalPortsT& getPorts()
      {
        return ports_;
      }

      const SignalPortsT& getPorts() const
      {
        return ports_;
      }

      virtual ~Branch();

      virtual int setGridKitComponentID(IdxT) override final;
      virtual int allocate() override final;
      virtual int initialize() override final;
      virtual int tagDifferentiable() override final;
      virtual int setAbsoluteTolerance(RealT rel_tol) override final;
      virtual int evaluateResidual() override final;
      virtual int evaluateJacobian() override final;

      virtual Model::ConfigurationChecks verify() const override final;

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
      void initializeParameters(const ModelDataT& data);
      void initializeMonitor();
      void setDerivedParams();
      void terminalCurrent1(ScalarT& Ir, ScalarT& Ii);
      void terminalCurrent2(ScalarT& Ir, ScalarT& Ii);

      enum TerminalInput : size_t
      {
        VR1,
        VI1,
        VR2,
        VI2,
        TRIP1,
        TRIP2
      };

      static constexpr size_t IR1          = static_cast<size_t>(BranchSignalOutputs::ir1);
      static constexpr size_t II1          = static_cast<size_t>(BranchSignalOutputs::ii1);
      static constexpr size_t IR2          = static_cast<size_t>(BranchSignalOutputs::ir2);
      static constexpr size_t II2          = static_cast<size_t>(BranchSignalOutputs::ii2);
      static constexpr size_t NUM_INPUTS   = Utilities::enum_size<TerminalInput>();
      static constexpr size_t NUM_CURRENTS = Utilities::enum_size<BranchSignalOutputs>();

      class CurrentOutput final : public SignalNodeT::ComputedOutput
      {
      public:
        CurrentOutput(Branch& branch, BranchSignalOutputs output)
          : branch_(branch), row_(static_cast<size_t>(output))
        {
        }

        const ScalarT& read() const override
        {
          value_ = branch_.terminalCurrents()[row_];
          return value_;
        }

        size_t maxNnz() const override
        {
          return NUM_INPUTS;
        }

        IdxT evaluateJacobian(IdxT* cols, RealT* vals) const override;

      private:
        Branch&         branch_;
        size_t          row_;
        mutable ScalarT value_{};
      };

      IdxT currentJacobian(const std::array<IdxT, NUM_CURRENTS>& rows, IdxT* row_indices, IdxT* col_indices, RealT* values);

      std::array<ScalarT, NUM_INPUTS> terminalInputs()
      {
        std::array<ScalarT, NUM_INPUTS> wb{Vr1(), Vi1(), Vr2(), Vi2()};
        if (const auto& trip1_port = ports_.in.template get<BranchSignalInputs::trip1>())
        {
          wb[TRIP1] = trip1_port.readSignal();
        }
        if (const auto& trip2_port = ports_.in.template get<BranchSignalInputs::trip2>())
        {
          wb[TRIP2] = trip2_port.readSignal();
        }
        return wb;
      }

      std::array<IdxT, NUM_INPUTS> terminalIndices() const
      {
        const auto [vr1, vi1] = bus_ports_.template get<ModelDataT::Buses::bus1>()->voltageIndices();
        const auto [vr2, vi2] = bus_ports_.template get<ModelDataT::Buses::bus2>()->voltageIndices();
        std::array<IdxT, NUM_INPUTS> cols{vr1, vi1, vr2, vi2, INVALID_INDEX<IdxT>, INVALID_INDEX<IdxT>};
        if (const auto& trip1_port = ports_.in.template get<BranchSignalInputs::trip1>())
        {
          cols[TRIP1] = trip1_port.signalVariableIndex();
        }
        if (const auto& trip2_port = ports_.in.template get<BranchSignalInputs::trip2>())
        {
          cols[TRIP2] = trip2_port.signalVariableIndex();
        }
        return cols;
      }

      std::array<ScalarT, NUM_CURRENTS> terminalCurrents()
      {
        const auto                        wb = terminalInputs();
        std::array<ScalarT, NUM_CURRENTS> h;
        evaluateBusResidual(nullptr, nullptr, wb.data(), h.data());
        return h;
      }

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

    public:
      __attribute__((always_inline)) inline int evaluateBusResidual(
          const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);

    private:
      BusPorts<ScalarT, IdxT, ModelDataT> bus_ports_;
      SignalPortsT                        ports_;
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

      RealT g1o_{0.0};
      RealT b1o_{0.0};
      RealT g2o_{0.0};
      RealT b2o_{0.0};

      Utilities::EnumMap<BranchSignalOutputs, std::unique_ptr<CurrentOutput>> currents_;

      /// Variable monitor
      std::unique_ptr<MonitorT> monitor_;
    };

  } // namespace PhasorDynamics
} // namespace GridKit
