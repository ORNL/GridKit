/**
 * @file Gensal.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of a GENSAL generator model.
 *
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENSAL/GensalData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorSet.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `Gensal`
    enum class GensalInternalVariables : size_t
    {
      DELTA,  ///< \f$\delta\f$ rotor angle
      OMEGA,  ///< \f$\omega\f$ speed deviation
      EPQ,    ///< \f$E'_q\f$ q-axis transient voltage
      PSIPD,  ///< \f$\psi'_d\f$ d-axis transient flux
      PSIPPQ, ///< \f$\psi''_q\f$ q-axis subtransient flux
      PSIPPD, ///< \f$\psi''_d\f$ d-axis subtransient flux
      KSAT,   ///< \f$k_{sat}\f$ saturation factor
      VD,     ///< \f$V_d\f$ d-axis terminal voltage
      VQ,     ///< \f$V_q\f$ q-axis terminal voltage
      TE,     ///< \f$T_e\f$ electrical torque
      ID,     ///< \f$I_d\f$ d-axis current
      IQ,     ///< \f$I_q\f$ q-axis current
    };

    /// External variables of a `Gensal`
    enum class GensalExternalVariables : size_t
    {
      VR,  ///< \f$V_r\f$ network real voltage
      VI,  ///< \f$V_i\f$ network imaginary voltage
      PM,  ///< \f$P_m\f$ mechanical power
      EFD, ///< \f$E_{fd}\f$ field voltage
    };

    enum class GensalCouplingTerms : size_t
    {
      IR,  ///< \f$I_r\f$ terminal current, real component (system base)
      II,  ///< \f$I_i\f$ terminal current, imaginary component (system base)
      IFD, ///< \f$I_{fd}\f$ field current
      PE,  ///< \f$P_e\f$ terminal electrical power (system base)
    };

    template <typename scalar_type, typename index_type>
    class Gensal : public Component<scalar_type, index_type>
    {
      using Component<scalar_type, index_type>::gridkit_component_id_;
      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::w_size_;
      using Component<scalar_type, index_type>::h_size_;
      using Component<scalar_type, index_type>::in_service_;
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::w_;
      using Component<scalar_type, index_type>::h_;
      using Component<scalar_type, index_type>::abs_tol_;
      using Component<scalar_type, index_type>::tag_;
      using Component<scalar_type, index_type>::y_indices_;
      using Component<scalar_type, index_type>::w_indices_;
      using Component<scalar_type, index_type>::h_indices_;
      using Component<scalar_type, index_type>::freq_system_base_;

    private:
      using ScalarT             = scalar_type;
      using IdxT                = index_type;
      using RealT               = typename Component<ScalarT, IdxT>::RealT;
      using ModelDataT          = typename GensalData<RealT, IdxT>::View;
      using SignalConnectorSetT = Signals::SignalConnectorSet<ScalarT, IdxT>;
      using SignalConnectorT    = SignalConnectorSetT::SignalConnectorT;
      using SignalPortsT        = Signals::SignalPorts<ScalarT, ModelDataT>;
      using MonitorT            = Model::VariableMonitor<Gensal, GensalData>;

      static constexpr auto DELTA  = static_cast<size_t>(GensalInternalVariables::DELTA);
      static constexpr auto OMEGA  = static_cast<size_t>(GensalInternalVariables::OMEGA);
      static constexpr auto EPQ    = static_cast<size_t>(GensalInternalVariables::EPQ);
      static constexpr auto PSIPD  = static_cast<size_t>(GensalInternalVariables::PSIPD);
      static constexpr auto PSIPPQ = static_cast<size_t>(GensalInternalVariables::PSIPPQ);
      static constexpr auto PSIPPD = static_cast<size_t>(GensalInternalVariables::PSIPPD);
      static constexpr auto KSAT   = static_cast<size_t>(GensalInternalVariables::KSAT);
      static constexpr auto VD     = static_cast<size_t>(GensalInternalVariables::VD);
      static constexpr auto VQ     = static_cast<size_t>(GensalInternalVariables::VQ);
      static constexpr auto TE     = static_cast<size_t>(GensalInternalVariables::TE);
      static constexpr auto ID     = static_cast<size_t>(GensalInternalVariables::ID);
      static constexpr auto IQ     = static_cast<size_t>(GensalInternalVariables::IQ);

      static constexpr auto VR  = static_cast<size_t>(GensalExternalVariables::VR);
      static constexpr auto VI  = static_cast<size_t>(GensalExternalVariables::VI);
      static constexpr auto PM  = static_cast<size_t>(GensalExternalVariables::PM);
      static constexpr auto EFD = static_cast<size_t>(GensalExternalVariables::EFD);

      static constexpr auto IR  = static_cast<size_t>(GensalCouplingTerms::IR);
      static constexpr auto II  = static_cast<size_t>(GensalCouplingTerms::II);
      static constexpr auto IFD = static_cast<size_t>(GensalCouplingTerms::IFD);
      static constexpr auto PE  = static_cast<size_t>(GensalCouplingTerms::PE);

    public:
      static constexpr const auto& manifest = GENSAL_MANIFEST;

      explicit Gensal(const ModelDataT& data);

      BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts()
      {
        return bus_ports_;
      }

      const BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts() const
      {
        return bus_ports_;
      }

      ~Gensal();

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

      /// Field current from the direct axis flux linkages.
      __attribute__((always_inline)) inline ScalarT fieldCurrent(
          ScalarT Eqp, ScalarT psidp, ScalarT saturation, ScalarT id) const;

    public:
      __attribute__((always_inline)) inline int evaluateInternalResidual(
          const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);
      __attribute__((always_inline)) inline int evaluateCouplingResidual(
          const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);

    private:
      /* Identification */
      BusPorts<ScalarT, IdxT, ModelDataT> bus_ports_;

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
      RealT Xd_{2.1};
      RealT Xdp_{0.2};
      RealT Xdpp_{0.18};
      RealT Xq_{0.5};
      RealT Xl_{0.15};
      RealT S10_{0.0};
      RealT S12_{0.0};
      RealT mva_base_{100.0};

      /* Derived parameters */
      RealT SA_;
      RealT SB_;
      RealT Xd1_;
      RealT Xd2_;
      RealT Xd3_;
      RealT Xd4_;
      RealT Xd5_;
      RealT Xq2_;
      RealT G_;
      RealT B_;
      /* Setpoints for control variables (determined at initialization) */

      /// Variable monitor
      std::unique_ptr<MonitorT> monitor_;

      /// Device operating point on system base.
      RealT pmech_{0.0};
      RealT efd_{0.0};
      RealT speed_{ZERO<RealT>};
    };

  } // namespace PhasorDynamics
} // namespace GridKit
