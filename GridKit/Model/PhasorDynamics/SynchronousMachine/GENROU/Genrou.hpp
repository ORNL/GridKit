/**
 * @file Genrou.hpp
 * @author Adam Birchfield (abirchfield@tamu.edu)
 * @author Slaven Peles (peless@ornl.gov)
 * @brief Declaration of a GENROU generator model.
 *
 */

#pragma once

#include <array>

#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/GenrouData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    class SteadyStateLayout;

    /// Internal variables of a `Genrou`
    enum class GenrouInternalVariables : size_t
    {
      DELTA,  ///< \f$\delta\f$
      OMEGA,  ///< \f$\omega\f$
      EPQ,    ///< \f$E'_q\f$
      PSIPD,  ///< \f$\psi'_d\f$
      PSIPQ,  ///< \f$\psi'_q\f$
      EPD,    ///< \f$E'_d\f$
      PSIPPQ, ///< \f$\psi''_q\f$
      PSIPPD, ///< \f$\psi''_d\f$
      PSIPP,  ///< \f$\psi''\f$
      KSAT,   ///< \f$k_{sat}\f$
      VD,     ///< \f$V_d\f$
      VQ,     ///< \f$V_q\f$
      TE,     ///< \f$T_e\f$
      ID,     ///< \f$I_d\f$
      IQ,     ///< \f$I_q\f$
      IR,     ///< \f$I_r\f$
      II,     ///< \f$I_i\f$
    };

    /// External variables of a `Genrou`
    enum class GenrouExternalVariables : size_t
    {
      VR,  ///< \f$V_r\f$
      VI,  ///< \f$V_i\f$
      PM,  ///< \f$P_m\f$
      EFD, ///< \f$E_{fd}\f$
    };

    enum class GenrouSteadyStateEquations : size_t
    {
      FIELD,
      MECHANICAL,
      SPEED,
    };

    template <typename scalar_type, typename index_type>
    class Genrou : public Component<scalar_type, index_type>
    {
      using Component<scalar_type, index_type>::gridkit_component_id_;
      using Component<scalar_type, index_type>::alpha_;
      using Component<scalar_type, index_type>::f_;
      using Component<scalar_type, index_type>::nnz_;
      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::tag_;
      using Component<scalar_type, index_type>::abs_tol_;
      using Component<scalar_type, index_type>::time_;
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::wb_;
      using Component<scalar_type, index_type>::ws_;
      using Component<scalar_type, index_type>::ws_indices_;
      using Component<scalar_type, index_type>::h_;
      using Component<scalar_type, index_type>::J_rows_buffer_;
      using Component<scalar_type, index_type>::J_cols_buffer_;
      using Component<scalar_type, index_type>::J_vals_buffer_;
      using Component<scalar_type, index_type>::freq_system_base_;
      using Component<scalar_type, index_type>::variable_indices_;
      using Component<scalar_type, index_type>::residual_indices_;
      using Component<scalar_type, index_type>::allocated_;

    private:
      using ScalarT        = scalar_type;
      using IdxT           = index_type;
      using RealT          = typename Component<ScalarT, IdxT>::RealT;
      using BusT           = BusBase<ScalarT, IdxT>;
      using ModelDataT     = GenrouData<RealT, IdxT>;
      using SignalNodeSetT = SignalNodeSet<ScalarT, IdxT>;
      using SignalNodeT    = SignalNodeSetT::SignalNodeT;
      using SignalPortsT   = SignalPorts<ScalarT, ModelDataT>;
      using MonitorT       = Model::VariableMonitor<Genrou, GenrouData>;

    public:
      __attribute__((always_inline)) inline int evaluateSteadyStateResidual(
          const ScalarT*, const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);

      explicit Genrou(const ModelDataT& data);

      BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts()
      {
        return bus_ports_;
      }

      const BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts() const
      {
        return bus_ports_;
      }

      ~Genrou();

      struct Equilibrium
      {
        std::array<ScalarT, Utilities::enum_size<GenrouInternalVariables>()> y;
        ScalarT                                                              efd;
        ScalarT                                                              pmech;
      };

      /// Synchronous equilibrium at the supplied voltage and injected system-base current.
      Equilibrium equilibrium(ScalarT vr, ScalarT vi, ScalarT ir, ScalarT ii) const;

      int setGridKitComponentID(IdxT) override final;
      int allocate() override final;
      int initialize() override final;
      int tagDifferentiable() override final;
      int setAbsoluteTolerance(RealT) override final;
      int evaluateResidual() override final;

      Model::ConfigurationChecks verify() const override final;
      int                        setSignalIndices() override final;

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

    public:
      __attribute__((always_inline)) inline int evaluateInternalResidual(
          const ScalarT*, const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);
      __attribute__((always_inline)) inline int evaluateBusResidual(
          const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);

    private:
      /* Identification */
      BusPorts<ScalarT, IdxT, ModelDataT> bus_ports_;
      IdxT                                bus_id_{0};

      /* Component ports */
      SignalPortsT ports_;

      /* Initial terminal current on system base */
      RealT ir_{0.0};
      RealT ii_{0.0};

      /* Input parameters */
      RealT H_{3.0};
      RealT D_{0.0};
      RealT Ra_{0.0};
      RealT Tdop_{7.0};
      RealT Tdopp_{0.04};
      RealT Tqopp_{0.05};
      RealT Tqop_{0.75};
      RealT Xd_{2.1};
      RealT Xdp_{0.2};
      RealT Xdpp_{0.18};
      RealT Xq_{0.5};
      RealT Xqp_{0.5};
      RealT Xqpp_{0.18};
      RealT Xl_{0.15};
      RealT S10_{0.0};
      RealT S12_{0.0};
      RealT mva_base_{100.0};

      /* Derived parameters */
      RealT   SA_;
      RealT   SB_;
      RealT   Xd1_;
      RealT   Xd2_;
      RealT   Xd3_;
      RealT   Xd4_;
      RealT   Xd5_;
      RealT   Xq1_;
      RealT   Xq2_;
      RealT   Xq3_;
      RealT   Xq4_;
      RealT   Xq5_;
      RealT   Xqd_;
      RealT   G_;
      RealT   B_;
      /* Setpoints for control variables (determined at initialization) */
      ScalarT pmech_set_{0.0}; // TODO remove default initialization and ensure this gets set
      ScalarT efd_set_{0.0};   // TODO remove default initialization and ensure this gets set

      /// Variable monitor
      std::unique_ptr<MonitorT> monitor_;
    };

    void bindSteadyState(SteadyStateLayout& layout, Genrou<double, size_t>& model, const GenrouData<double, size_t>& data);

  } // namespace PhasorDynamics
} // namespace GridKit
