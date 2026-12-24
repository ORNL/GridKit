/**
 * @file Bpagsta.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the BPAGSTA governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BPAGSTA/BpagstaData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Bpagsta`.
      enum class BpagstaInternalVariables : size_t
      {
        PGV,   ///< \f$P_\mathrm{GV}\f$ Valve power (component base)
        XLL,   ///< \f$x_\mathrm{LL}\f$ Governor lead-lag state (component base)
        Y1,    ///< \f$y_1\f$ Steam chest power (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Bpagsta`.
      enum class BpagstaExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      enum class BpagstaCouplingTerms : size_t
      {
      };

      /**
       * @brief BPA type S steam governor with a nonreheat turbine.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Bpagsta : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename BpagstaData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Bpagsta, BpagstaData>;

        static constexpr auto PGV   = static_cast<size_t>(BpagstaInternalVariables::PGV);
        static constexpr auto XLL   = static_cast<size_t>(BpagstaInternalVariables::XLL);
        static constexpr auto Y1    = static_cast<size_t>(BpagstaInternalVariables::Y1);
        static constexpr auto PMECH = static_cast<size_t>(BpagstaInternalVariables::PMECH);

        static constexpr auto OMEGA = static_cast<size_t>(BpagstaExternalVariables::OMEGA);
        static constexpr auto PREF  = static_cast<size_t>(BpagstaExternalVariables::PREF);
        static constexpr auto PAUX  = static_cast<size_t>(BpagstaExternalVariables::PAUX);

      public:
        static constexpr const auto& manifest = BPAGSTA_MANIFEST;

        explicit Bpagsta(const ModelDataT& data);
        ~Bpagsta() override;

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

        RealT pmech_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT K1_{static_cast<RealT>(20.0)};
        RealT T1_{static_cast<RealT>(0.2)};
        RealT T2_{ZERO<RealT>};
        RealT T3_{static_cast<RealT>(0.1)};
        RealT Pup_{static_cast<RealT>(0.1)};
        RealT Pdown_{static_cast<RealT>(-0.2)};
        RealT Pmax_{ONE<RealT>};
        RealT Pmin_{ZERO<RealT>};
        RealT Tch_{static_cast<RealT>(0.3)};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
