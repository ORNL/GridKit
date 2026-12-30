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
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/GenrouData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorSet.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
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
    };

    /// External variables of a `Genrou`
    enum class GenrouExternalVariables : size_t
    {
      VR,  ///< \f$V_r\f$
      VI,  ///< \f$V_i\f$
      PM,  ///< \f$P_m\f$
      EFD, ///< \f$E_{fd}\f$
    };

    enum class GenrouCouplingTerms : size_t
    {
      IR,  ///< \f$I_r\f$ terminal current, real component (system base)
      II,  ///< \f$I_i\f$ terminal current, imaginary component (system base)
      IFD, ///< \f$I_{fd}\f$ field current
      PE,  ///< \f$P_e\f$ terminal electrical power (system base)
    };

    template <typename scalar_type, typename index_type>
    class Genrou : public Component<scalar_type, index_type>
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
      using ModelDataT          = typename GenrouData<RealT, IdxT>::View;
      using SignalConnectorSetT = Signals::SignalConnectorSet<ScalarT, IdxT>;
      using SignalConnectorT    = SignalConnectorSetT::SignalConnectorT;
      using SignalPortsT        = Signals::SignalPorts<ScalarT, ModelDataT>;
      using MonitorT            = Model::VariableMonitor<Genrou, GenrouData>;

      static constexpr auto DELTA  = static_cast<size_t>(GenrouInternalVariables::DELTA);
      static constexpr auto OMEGA  = static_cast<size_t>(GenrouInternalVariables::OMEGA);
      static constexpr auto EPQ    = static_cast<size_t>(GenrouInternalVariables::EPQ);
      static constexpr auto PSIPD  = static_cast<size_t>(GenrouInternalVariables::PSIPD);
      static constexpr auto PSIPQ  = static_cast<size_t>(GenrouInternalVariables::PSIPQ);
      static constexpr auto EPD    = static_cast<size_t>(GenrouInternalVariables::EPD);
      static constexpr auto PSIPPQ = static_cast<size_t>(GenrouInternalVariables::PSIPPQ);
      static constexpr auto PSIPPD = static_cast<size_t>(GenrouInternalVariables::PSIPPD);
      static constexpr auto PSIPP  = static_cast<size_t>(GenrouInternalVariables::PSIPP);
      static constexpr auto KSAT   = static_cast<size_t>(GenrouInternalVariables::KSAT);
      static constexpr auto VD     = static_cast<size_t>(GenrouInternalVariables::VD);
      static constexpr auto VQ     = static_cast<size_t>(GenrouInternalVariables::VQ);
      static constexpr auto TE     = static_cast<size_t>(GenrouInternalVariables::TE);
      static constexpr auto ID     = static_cast<size_t>(GenrouInternalVariables::ID);
      static constexpr auto IQ     = static_cast<size_t>(GenrouInternalVariables::IQ);

      static constexpr auto VR  = static_cast<size_t>(GenrouExternalVariables::VR);
      static constexpr auto VI  = static_cast<size_t>(GenrouExternalVariables::VI);
      static constexpr auto PM  = static_cast<size_t>(GenrouExternalVariables::PM);
      static constexpr auto EFD = static_cast<size_t>(GenrouExternalVariables::EFD);

      static constexpr auto IR  = static_cast<size_t>(GenrouCouplingTerms::IR);
      static constexpr auto II  = static_cast<size_t>(GenrouCouplingTerms::II);
      static constexpr auto IFD = static_cast<size_t>(GenrouCouplingTerms::IFD);
      static constexpr auto PE  = static_cast<size_t>(GenrouCouplingTerms::PE);

    public:
      static constexpr const auto& manifest = GENROU_MANIFEST;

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

      int  setGridKitComponentID(IdxT) override final;
      int  allocate() override final;
      int  initialize() override final;
      int  tagDifferentiable() override final;
      int  setAbsoluteTolerance(RealT) override final;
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
      RealT SA_;
      RealT SB_;
      RealT Xd1_;
      RealT Xd2_;
      RealT Xd3_;
      RealT Xd4_;
      RealT Xd5_;
      RealT Xq1_;
      RealT Xq2_;
      RealT Xq3_;
      RealT Xq4_;
      RealT Xq5_;
      RealT Xqd_;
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
