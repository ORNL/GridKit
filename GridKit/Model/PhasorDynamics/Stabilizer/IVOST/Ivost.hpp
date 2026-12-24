/**
 * @file Ivost.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the IVOST stabilizer model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/IVOST/IvostData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Internal variables of a `Ivost`.
      enum class IvostInternalVariables : size_t
      {
        X1,  ///< \f$x_1\f$ First stage state (component base)
        X2,  ///< \f$x_2\f$ Second stage state
        X3,  ///< \f$x_3\f$ Third stage state
        VSS, ///< \f$V_\mathrm{ss}\f$ Limited stabilizer signal
      };

      /// External variables of a `Ivost`.
      enum class IvostExternalVariables : size_t
      {
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
      };

      enum class IvostCouplingTerms : size_t
      {
      };

      /**
       * @brief IVO power-sensitive stabilizer model with three gain and lead-lag stages.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ivost : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename IvostData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ivost, IvostData>;

        static constexpr auto X1  = static_cast<size_t>(IvostInternalVariables::X1);
        static constexpr auto X2  = static_cast<size_t>(IvostInternalVariables::X2);
        static constexpr auto X3  = static_cast<size_t>(IvostInternalVariables::X3);
        static constexpr auto VSS = static_cast<size_t>(IvostInternalVariables::VSS);

        static constexpr auto PELEC = static_cast<size_t>(IvostExternalVariables::PELEC);

      public:
        static constexpr const auto& manifest = IVOST_MANIFEST;

        explicit Ivost(const ModelDataT& data);
        ~Ivost() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;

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
        RealT pelec_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT K1_{ONE<RealT>};
        RealT A1_{ZERO<RealT>};
        RealT A2_{ONE<RealT>};
        RealT T1_{static_cast<RealT>(5.0)};
        RealT T2_{static_cast<RealT>(5.0)};
        RealT VMax1_{ONE<RealT>};
        RealT VMin1_{static_cast<RealT>(-1.0)};
        RealT K3_{ONE<RealT>};
        RealT A3_{ONE<RealT>};
        RealT A4_{ONE<RealT>};
        RealT T3_{ZERO<RealT>};
        RealT T4_{static_cast<RealT>(0.15)};
        RealT VMax3_{ONE<RealT>};
        RealT VMin3_{static_cast<RealT>(-1.0)};
        RealT K5_{static_cast<RealT>(-0.5)};
        RealT A5_{ONE<RealT>};
        RealT A6_{ONE<RealT>};
        RealT T5_{ZERO<RealT>};
        RealT T6_{static_cast<RealT>(0.02)};
        RealT VMax5_{static_cast<RealT>(0.05)};
        RealT VMin5_{static_cast<RealT>(-0.05)};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
