/**
 * @file Oel1b.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the OEL1B limiter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL1B/Oel1bData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Oel1b`.
      enum class Oel1bInternalVariables : size_t
      {
        IPU,  ///< \f$I_\mathrm{pu}\f$ Measured field current
        XT,   ///< \f$x_T\f$ Timer
        RT,   ///< \f$r_T\f$ Timer rate
        VOEL, ///< \f$V_\mathrm{oel}\f$ Ceiling of the field voltage
      };

      /// External variables of a `Oel1b`.
      enum class Oel1bExternalVariables : size_t
      {
        IFD, ///< \f$I_\mathrm{fd}\f$ Machine field current
      };

      enum class Oel1bCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE OEL1B over-excitation limiter model with inverse-time and instantaneous limits.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Oel1b : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Oel1bData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Oel1b, Oel1bData>;

        static constexpr auto IPU  = static_cast<size_t>(Oel1bInternalVariables::IPU);
        static constexpr auto XT   = static_cast<size_t>(Oel1bInternalVariables::XT);
        static constexpr auto RT   = static_cast<size_t>(Oel1bInternalVariables::RT);
        static constexpr auto VOEL = static_cast<size_t>(Oel1bInternalVariables::VOEL);

        static constexpr auto IFD = static_cast<size_t>(Oel1bExternalVariables::IFD);

      public:
        static constexpr const auto& manifest = OEL1B_MANIFEST;

        explicit Oel1b(const ModelDataT& data);
        ~Oel1b() override;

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
        RealT ifd_{ZERO<RealT>};
        RealT ITFpu_{static_cast<RealT>(1.05)};
        RealT IFDmax_{static_cast<RealT>(1.5)};
        RealT IFDlim_{static_cast<RealT>(1.05)};
        RealT HYST_{ZERO<RealT>};
        RealT KCD_{ONE<RealT>};
        RealT Kramp_{static_cast<RealT>(10.0)};
        RealT IFDrated_{static_cast<RealT>(2.7)};

        /// Derived from the parameters and the initial operating point
        RealT A_{ZERO<RealT>};
        RealT Tlow_{ZERO<RealT>};
        RealT Ttop_{ZERO<RealT>};
        RealT KL_{ZERO<RealT>};
        RealT Tm_{ZERO<RealT>};
        RealT Vopen_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
