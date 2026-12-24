/**
 * @file Wsccst.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WSCCST stabilizer model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/WSCCST/WsccstData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Internal variables of a `Wsccst`.
      enum class WsccstInternalVariables : size_t
      {
        X1,  ///< \f$x_1\f$ Voltage transducer state
        X2,  ///< \f$x_2\f$ Filtered input signal
        X3,  ///< \f$x_3\f$ Washout state
        X4,  ///< \f$x_4\f$ First lead-lag state
        X5,  ///< \f$x_5\f$ Second lead-lag state
        X6,  ///< \f$x_6\f$ Third lead-lag state
        X7,  ///< \f$x_7\f$ Voltage boost lag state
        X8,  ///< \f$x_8\f$ Voltage boost washout state
        VSS, ///< \f$V_\mathrm{ss}\f$ Limited stabilizer signal
      };

      /// External variables of a `Wsccst`.
      enum class WsccstExternalVariables : size_t
      {
        INPUT, ///< \f$u\f$ Stabilizer input
        BOOST, ///< \f$u_B\f$ Voltage boost switch position
        VR,
        VI,
      };

      enum class WsccstCouplingTerms : size_t
      {
      };

      /**
       * @brief WSCC power system stabilizer model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wsccst : public Component<scalar_type, index_type>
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

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename WsccstData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wsccst, WsccstData>;

        static constexpr auto X1  = static_cast<size_t>(WsccstInternalVariables::X1);
        static constexpr auto X2  = static_cast<size_t>(WsccstInternalVariables::X2);
        static constexpr auto X3  = static_cast<size_t>(WsccstInternalVariables::X3);
        static constexpr auto X4  = static_cast<size_t>(WsccstInternalVariables::X4);
        static constexpr auto X5  = static_cast<size_t>(WsccstInternalVariables::X5);
        static constexpr auto X6  = static_cast<size_t>(WsccstInternalVariables::X6);
        static constexpr auto X7  = static_cast<size_t>(WsccstInternalVariables::X7);
        static constexpr auto X8  = static_cast<size_t>(WsccstInternalVariables::X8);
        static constexpr auto VSS = static_cast<size_t>(WsccstInternalVariables::VSS);

        static constexpr auto INPUT = static_cast<size_t>(WsccstExternalVariables::INPUT);
        static constexpr auto BOOST = static_cast<size_t>(WsccstExternalVariables::BOOST);
        static constexpr auto VR    = static_cast<size_t>(WsccstExternalVariables::VR);
        static constexpr auto VI    = static_cast<size_t>(WsccstExternalVariables::VI);

      public:
        static constexpr const auto& manifest = WSCCST_MANIFEST;

        explicit Wsccst(const ModelDataT& data);
        ~Wsccst() override;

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

        RealT output_{ZERO<RealT>};
        RealT input_{ZERO<RealT>};
        RealT boost_{ONE<RealT>};
        RealT Kqv_{ZERO<RealT>};
        RealT Tqv_{static_cast<RealT>(0.02)};
        RealT Kqs_{static_cast<RealT>(20.0)};
        RealT Tqs_{static_cast<RealT>(0.02)};
        RealT Tq_{static_cast<RealT>(10.0)};
        RealT Tq1_{static_cast<RealT>(0.025)};
        RealT Tpq1_{static_cast<RealT>(0.15)};
        RealT Tq2_{static_cast<RealT>(0.025)};
        RealT Tpq2_{static_cast<RealT>(0.15)};
        RealT Tq3_{ZERO<RealT>};
        RealT Tpq3_{ZERO<RealT>};
        RealT Vsmax_{static_cast<RealT>(0.1)};
        RealT Vcutoff_{ZERO<RealT>};
        RealT Vslow_{static_cast<RealT>(-0.1)};
        RealT Kboost_{ZERO<RealT>};
        bool  Sw1_{false};
        RealT Td1_{static_cast<RealT>(0.1)};
        RealT Td2_{static_cast<RealT>(10.0)};
        RealT Vtl_{static_cast<RealT>(0.1)};
        RealT Vk_{static_cast<RealT>(0.1)};

        /// Derived from the parameters and the initial operating point
        RealT tq_on_{ZERO<RealT>};
        RealT sw_on_{ZERO<RealT>};
        RealT tb_on_{ZERO<RealT>};
        RealT cut_on_{ZERO<RealT>};
        RealT Vto_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
