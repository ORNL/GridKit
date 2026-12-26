/**
 * @file Genrou.hpp
 * @author Adam Birchfield (abirchfield@tamu.edu)
 * @author Slaven Peles (peless@ornl.gov)
 * @brief Declaration of a GENROU generator model.
 *
 */

#pragma once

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

    /// Derived constants of `Genrou`
    enum class GenrouDerivedParameters : size_t
    {
      SA,  ///< \f$S_A\f$ Saturation threshold
      SB,  ///< \f$S_B\f$ Saturation coefficient
      Xd1, ///< \f$X_d - X'_d\f$
      Xd2, ///< \f$X'_d - X_l\f$
      Xd3, ///< \f$(X'_d - X''_d) / (X'_d - X_l)^2\f$
      Xd4, ///< \f$(X'_d - X''_d) / (X'_d - X_l)\f$
      Xd5, ///< \f$(X''_d - X_l) / (X'_d - X_l)\f$
      Xq1, ///< \f$X_q - X'_q\f$
      Xq2, ///< \f$X'_q - X_l\f$
      Xq3, ///< \f$(X'_q - X''_q) / (X'_q - X_l)^2\f$
      Xq4, ///< \f$(X'_q - X''_q) / (X'_q - X_l)\f$
      Xq5, ///< \f$(X''_q - X_l) / (X'_q - X_l)\f$
      Xqd, ///< \f$(X_q - X_l) / (X_d - X_l)\f$
      G,   ///< \f$G\f$ Stator conductance
      B,   ///< \f$B\f$ Stator susceptance
    };

    template <typename scalar_type, typename index_type>
    class Genrou final : public Component<scalar_type, index_type>
    {
      using Component<scalar_type, index_type>::gridkit_component_id_;
      using Component<scalar_type, index_type>::f_;
      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::tag_;
      using Component<scalar_type, index_type>::abs_tol_;
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::wb_;
      using Component<scalar_type, index_type>::p_;
      using Component<scalar_type, index_type>::ws_;
      using Component<scalar_type, index_type>::ws_indices_;
      using Component<scalar_type, index_type>::h_;
      using Component<scalar_type, index_type>::freq_system_base_;
      using Component<scalar_type, index_type>::variable_indices_;
      using Component<scalar_type, index_type>::residual_indices_;
      using Component<scalar_type, index_type>::allocated_;

    public:
      using ComponentT         = Component<scalar_type, index_type>;
      using ScalarT            = scalar_type;
      using IdxT               = index_type;
      using RealT              = typename Component<ScalarT, IdxT>::RealT;
      using BusT               = BusBase<ScalarT, IdxT>;
      using ModelDataT         = GenrouData<RealT, IdxT>;
      using SignalNodeSetT     = SignalNodeSet<ScalarT, IdxT>;
      using SignalNodeT        = SignalNodeSetT::SignalNodeT;
      using SignalPortsT       = SignalPorts<ScalarT, ModelDataT>;
      using MonitorT           = Model::VariableMonitor<Genrou, GenrouData>;
      using InternalVariablesT = GenrouInternalVariables;
      using DerivedParametersT = GenrouDerivedParameters;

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

      int setGridKitComponentID(IdxT) override final;
      int allocate() override final;
      int initialize() override final;
      int tagDifferentiable() override final;
      int setAbsoluteTolerance(RealT) override final;
      int evaluateResidual() override final;

      Model::ConfigurationChecks verify() const override final;
      int                        setSignalIndices() override final;

      int evaluateJacobian() override final;
      int evaluateParameterJacobian() override final;
      int evaluateHessian() override final;

      __attribute__((always_inline)) inline void setDerivedParameters(ScalarT* p) const override final;

      SignalPortsT& getPorts()
      {
        return ports_;
      }

      const Model::VariableMonitorBase* getMonitor() const override;

    private:
      void initializeParameters(const ModelDataT& data);
      /// Associate variable getter functions with enum values
      void initializeMonitor();

      /// Machine rating [MVA]
      RealT mva() const
      {
        return static_cast<RealT>(p_.getData()[static_cast<size_t>(GenrouParameters::mva)]);
      }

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
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          const ScalarT* p,
          ScalarT*       f) const override final;
      __attribute__((always_inline)) inline int evaluateBusResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* p,
          ScalarT*       h) const override final;

    private:
      /* Identification */
      BusPorts<ScalarT, IdxT, ModelDataT> bus_ports_;
      IdxT                                bus_id_{0};

      /* Component ports */
      SignalPortsT ports_;

      /* Initial terminal current on system base */
      RealT ir_{0.0};
      RealT ii_{0.0};

      /* Setpoints for control variables (determined at initialization) */
      ScalarT pmech_set_{0.0}; // TODO remove default initialization and ensure this gets set
      ScalarT efd_set_{0.0};   // TODO remove default initialization and ensure this gets set

      /// Variable monitor
      std::unique_ptr<MonitorT> monitor_;
    };

  } // namespace PhasorDynamics
} // namespace GridKit
