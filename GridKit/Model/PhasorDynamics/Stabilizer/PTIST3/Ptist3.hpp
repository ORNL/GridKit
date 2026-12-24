/**
 * @file Ptist3.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PTIST3 stabilizer model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PTIST3/Ptist3Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Internal variables of a `Ptist3`.
      enum class Ptist3InternalVariables : size_t
      {
        X1,  ///< \f$x_1\f$ Lagged internal voltage angle
        X2,  ///< \f$x_2\f$ Estimated speed deviation
        X3,  ///< \f$x_3\f$ Speed derivative state
        X4,  ///< \f$x_4\f$ Measured electrical power (component base)
        X5,  ///< \f$x_5\f$ Lagged electrical power (component base)
        X6,  ///< \f$x_6\f$ First lead-lag state
        X7,  ///< \f$x_7\f$ Second lead-lag state
        X8,  ///< \f$x_8\f$ Third lead-lag state
        X9,  ///< \f$x_9\f$ First filter internal state
        X10, ///< \f$x_{10}\f$ First filter output state
        X11, ///< \f$x_{11}\f$ Second filter internal state
        X12, ///< \f$x_{12}\f$ Second filter output state
        YC,  ///< \f$y\f$ Controller output
        VSS, ///< \f$V_\mathrm{ss}\f$ Stabilizer signal
      };

      /// External variables of a `Ptist3`.
      enum class Ptist3ExternalVariables : size_t
      {
        IR,    ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,    ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        VR,
        VI,
      };

      enum class Ptist3CouplingTerms : size_t
      {
      };

      /**
       * @brief PTI microprocessor-based stabilizer model with digital and analog output.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ptist3 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Ptist3Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ptist3, Ptist3Data>;

        static constexpr auto X1  = static_cast<size_t>(Ptist3InternalVariables::X1);
        static constexpr auto X2  = static_cast<size_t>(Ptist3InternalVariables::X2);
        static constexpr auto X3  = static_cast<size_t>(Ptist3InternalVariables::X3);
        static constexpr auto X4  = static_cast<size_t>(Ptist3InternalVariables::X4);
        static constexpr auto X5  = static_cast<size_t>(Ptist3InternalVariables::X5);
        static constexpr auto X6  = static_cast<size_t>(Ptist3InternalVariables::X6);
        static constexpr auto X7  = static_cast<size_t>(Ptist3InternalVariables::X7);
        static constexpr auto X8  = static_cast<size_t>(Ptist3InternalVariables::X8);
        static constexpr auto X9  = static_cast<size_t>(Ptist3InternalVariables::X9);
        static constexpr auto X10 = static_cast<size_t>(Ptist3InternalVariables::X10);
        static constexpr auto X11 = static_cast<size_t>(Ptist3InternalVariables::X11);
        static constexpr auto X12 = static_cast<size_t>(Ptist3InternalVariables::X12);
        static constexpr auto YC  = static_cast<size_t>(Ptist3InternalVariables::YC);
        static constexpr auto VSS = static_cast<size_t>(Ptist3InternalVariables::VSS);

        static constexpr auto IR    = static_cast<size_t>(Ptist3ExternalVariables::IR);
        static constexpr auto II    = static_cast<size_t>(Ptist3ExternalVariables::II);
        static constexpr auto PELEC = static_cast<size_t>(Ptist3ExternalVariables::PELEC);
        static constexpr auto VR    = static_cast<size_t>(Ptist3ExternalVariables::VR);
        static constexpr auto VI    = static_cast<size_t>(Ptist3ExternalVariables::VI);

      public:
        static constexpr const auto& manifest = PTIST3_MANIFEST;

        explicit Ptist3(const ModelDataT& data);
        ~Ptist3() override;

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
        IdxT  ISW_{0};
        IdxT  NAV_{1};
        IdxT  NCL_{0};
        RealT DeltaTf_{static_cast<RealT>(0.025)};
        RealT DeltaTp_{static_cast<RealT>(0.0125)};
        RealT DeltaTc_{static_cast<RealT>(0.025)};
        RealT Xqp_{static_cast<RealT>(0.5)};
        RealT M_{static_cast<RealT>(7.0)};
        RealT Tp_{static_cast<RealT>(0.2)};
        RealT Tf_{static_cast<RealT>(0.2)};
        RealT K_{static_cast<RealT>(0.5)};
        RealT T1_{static_cast<RealT>(0.1)};
        RealT T2_{static_cast<RealT>(0.3)};
        RealT T3_{ZERO<RealT>};
        RealT T4_{ZERO<RealT>};
        RealT T5_{ZERO<RealT>};
        RealT T6_{ZERO<RealT>};
        RealT A0_{ONE<RealT>};
        RealT A1_{ZERO<RealT>};
        RealT A2_{ZERO<RealT>};
        RealT B0_{ONE<RealT>};
        RealT B1_{ZERO<RealT>};
        RealT B2_{ZERO<RealT>};
        RealT A3_{ONE<RealT>};
        RealT A4_{ZERO<RealT>};
        RealT A5_{ZERO<RealT>};
        RealT B3_{ONE<RealT>};
        RealT B4_{ZERO<RealT>};
        RealT B5_{ZERO<RealT>};
        RealT DL_{static_cast<RealT>(0.1)};
        RealT AL_{static_cast<RealT>(0.1)};
        RealT Pmin_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT an_on_{ZERO<RealT>};
        RealT pm_on_{ZERO<RealT>};
        RealT f12_on_{ZERO<RealT>};
        RealT f10_on_{ZERO<RealT>};
        RealT R12_{ZERO<RealT>};
        RealT R11_{ZERO<RealT>};
        RealT f22_on_{ZERO<RealT>};
        RealT f20_on_{ZERO<RealT>};
        RealT R22_{ZERO<RealT>};
        RealT R21_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
