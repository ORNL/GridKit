/**
 * @file Ptist1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PTIST1 stabilizer model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PTIST1/Ptist1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Internal variables of a `Ptist1`.
      enum class Ptist1InternalVariables : size_t
      {
        X1,  ///< \f$x_1\f$ Lagged internal voltage angle
        X2,  ///< \f$x_2\f$ Estimated speed deviation
        X3,  ///< \f$x_3\f$ Speed derivative state
        X4,  ///< \f$x_4\f$ Measured electrical power (component base)
        X5,  ///< \f$x_5\f$ Lagged electrical power (component base)
        X6,  ///< \f$x_6\f$ First lead-lag state
        X7,  ///< \f$x_7\f$ Second lead-lag state
        YC,  ///< \f$y\f$ Controller output
        VSS, ///< \f$V_\mathrm{ss}\f$ Stabilizer signal
      };

      /// External variables of a `Ptist1`.
      enum class Ptist1ExternalVariables : size_t
      {
        IR,    ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,    ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        VR,
        VI,
      };

      enum class Ptist1CouplingTerms : size_t
      {
      };

      /**
       * @brief PTI microprocessor-based stabilizer model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ptist1 : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_indices_;
        using Component<scalar_type, index_type>::w_indices_;
        using Component<scalar_type, index_type>::freq_system_base_;
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Ptist1Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ptist1, Ptist1Data>;

        static constexpr auto X1  = static_cast<size_t>(Ptist1InternalVariables::X1);
        static constexpr auto X2  = static_cast<size_t>(Ptist1InternalVariables::X2);
        static constexpr auto X3  = static_cast<size_t>(Ptist1InternalVariables::X3);
        static constexpr auto X4  = static_cast<size_t>(Ptist1InternalVariables::X4);
        static constexpr auto X5  = static_cast<size_t>(Ptist1InternalVariables::X5);
        static constexpr auto X6  = static_cast<size_t>(Ptist1InternalVariables::X6);
        static constexpr auto X7  = static_cast<size_t>(Ptist1InternalVariables::X7);
        static constexpr auto YC  = static_cast<size_t>(Ptist1InternalVariables::YC);
        static constexpr auto VSS = static_cast<size_t>(Ptist1InternalVariables::VSS);

        static constexpr auto IR    = static_cast<size_t>(Ptist1ExternalVariables::IR);
        static constexpr auto II    = static_cast<size_t>(Ptist1ExternalVariables::II);
        static constexpr auto PELEC = static_cast<size_t>(Ptist1ExternalVariables::PELEC);
        static constexpr auto VR    = static_cast<size_t>(Ptist1ExternalVariables::VR);
        static constexpr auto VI    = static_cast<size_t>(Ptist1ExternalVariables::VI);

      public:
        static constexpr const auto& manifest = PTIST1_MANIFEST;

        explicit Ptist1(const ModelDataT& data);
        ~Ptist1() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;

        BusPortsT& getBusPorts()
        {
          return bus_ports_;
        }

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;

        __attribute__((always_inline)) inline int evaluateInternalResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* w,
            ScalarT*       f);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        /// Deviation of the selected tap from unity.
        static __attribute__((always_inline)) inline ScalarT tap(ScalarT x);

        RealT output_{ZERO<RealT>};
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT DeltaTf_{static_cast<RealT>(0.025)};
        RealT DeltaTp_{static_cast<RealT>(0.0125)};
        RealT DeltaTc_{static_cast<RealT>(0.025)};
        RealT Xq_{static_cast<RealT>(0.5)};
        RealT M_{static_cast<RealT>(7.0)};
        RealT Tp_{static_cast<RealT>(0.2)};
        RealT Tf_{static_cast<RealT>(0.2)};
        RealT K_{static_cast<RealT>(0.5)};
        RealT T1_{static_cast<RealT>(0.1)};
        RealT T2_{static_cast<RealT>(0.3)};
        RealT T3_{ZERO<RealT>};
        RealT T4_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
