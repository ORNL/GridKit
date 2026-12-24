/**
 * @file Maxex2.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the MAXEX2 limiter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/MAXEX2/Maxex2Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Maxex2`.
      enum class Maxex2InternalVariables : size_t
      {
        VOEL, ///< \f$V_\mathrm{oel}\f$ Limiter output
        XT,   ///< \f$x_T\f$ Timer
      };

      /// External variables of a `Maxex2`.
      enum class Maxex2ExternalVariables : size_t
      {
        EFD, ///< \f$E_\mathrm{fd}\f$ Machine field voltage
        IFD, ///< \f$I_\mathrm{fd}\f$ Machine field current
      };

      enum class Maxex2CouplingTerms : size_t
      {
      };

      /**
       * @brief Over-excitation limiter model with an inverse-time characteristic.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Maxex2 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Maxex2Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Maxex2, Maxex2Data>;

        static constexpr auto VOEL = static_cast<size_t>(Maxex2InternalVariables::VOEL);
        static constexpr auto XT   = static_cast<size_t>(Maxex2InternalVariables::XT);

        static constexpr auto EFD = static_cast<size_t>(Maxex2ExternalVariables::EFD);
        static constexpr auto IFD = static_cast<size_t>(Maxex2ExternalVariables::IFD);

      public:
        static constexpr const auto& manifest = MAXEX2_MANIFEST;

        explicit Maxex2(const ModelDataT& data);
        ~Maxex2() override;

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

        RealT voel_{ZERO<RealT>};
        RealT efd_{ZERO<RealT>};
        RealT ifd_{ZERO<RealT>};
        bool  EorIField_{false};
        RealT FieldRated_{static_cast<RealT>(3.0)};
        RealT Field1_{static_cast<RealT>(1.1)};
        RealT Time1_{static_cast<RealT>(60.0)};
        RealT Field2_{static_cast<RealT>(1.2)};
        RealT Time2_{static_cast<RealT>(30.0)};
        RealT Field3_{static_cast<RealT>(1.5)};
        RealT Time3_{static_cast<RealT>(15.0)};
        RealT FieldDes_{static_cast<RealT>(1.05)};
        RealT Kmx_{static_cast<RealT>(0.01)};
        RealT Vlow_{static_cast<RealT>(-0.05)};

        /// Derived from the parameters and the initial operating point
        RealT ifd_on_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
