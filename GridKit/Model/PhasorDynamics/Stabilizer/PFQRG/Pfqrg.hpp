/**
 * @file Pfqrg.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PFQRG regulator model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PFQRG/PfqrgData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Internal variables of a `Pfqrg`.
      enum class PfqrgInternalVariables : size_t
      {
        XI,  ///< \f$x_I\f$ Integral state
        VSS, ///< \f$V_\mathrm{ss}\f$ Limited supplementary signal
      };

      /// External variables of a `Pfqrg`.
      enum class PfqrgExternalVariables : size_t
      {
        IR,    ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,    ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        QREF,  ///< \f$Q^\mathrm{ref}\f$ Reactive power reference on system base
        PFREF, ///< \f$F^\mathrm{ref}\f$ Signed power factor reference
        VR,
        VI,
      };

      enum class PfqrgCouplingTerms : size_t
      {
      };

      /**
       * @brief Power factor and reactive power regulator model for the supplementary excitation signal.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Pfqrg : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename PfqrgData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Pfqrg, PfqrgData>;

        static constexpr auto XI  = static_cast<size_t>(PfqrgInternalVariables::XI);
        static constexpr auto VSS = static_cast<size_t>(PfqrgInternalVariables::VSS);

        static constexpr auto IR    = static_cast<size_t>(PfqrgExternalVariables::IR);
        static constexpr auto II    = static_cast<size_t>(PfqrgExternalVariables::II);
        static constexpr auto QREF  = static_cast<size_t>(PfqrgExternalVariables::QREF);
        static constexpr auto PFREF = static_cast<size_t>(PfqrgExternalVariables::PFREF);
        static constexpr auto VR    = static_cast<size_t>(PfqrgExternalVariables::VR);
        static constexpr auto VI    = static_cast<size_t>(PfqrgExternalVariables::VI);

      public:
        static constexpr const auto& manifest = PFQRG_MANIFEST;

        explicit Pfqrg(const ModelDataT& data);
        ~Pfqrg() override;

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
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT qref_{ZERO<RealT>};
        RealT pfref_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        IdxT  J_{1};
        RealT Kp_{static_cast<RealT>(0.05)};
        RealT Ki_{static_cast<RealT>(0.1)};
        RealT Max_{static_cast<RealT>(0.1)};

        /// Derived from the parameters and the initial operating point
        RealT q_on_{ZERO<RealT>};
        RealT EPS_{ZERO<RealT>};
        RealT Tout_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
