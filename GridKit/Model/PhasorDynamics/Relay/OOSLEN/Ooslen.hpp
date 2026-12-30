/**
 * @file Ooslen.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the OOSLEN relay model.
 */

#pragma once

#include <array>
#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/OOSLEN/OoslenData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      /// Internal variables of a `Ooslen`.
      enum class OoslenInternalVariables : size_t
      {
        X1, ///< \f$x_1\f$ Normalized timer 1
        X2, ///< \f$x_2\f$ Normalized timer 2
        X3, ///< \f$x_3\f$ Normalized timer 3
        Y1, ///< \f$y_1\f$ First step of the sequence
        Y2, ///< \f$y_2\f$ Second step of the sequence
        SB, ///< \f$s_\mathrm{B}\f$ Trip command before the breaker time
        XB, ///< \f$x_\mathrm{B}\f$ Normalized breaker timer
        S,  ///< \f$s\f$ Trip command
      };

      /// External variables of a `Ooslen`.
      enum class OoslenExternalVariables : size_t
      {
        IR, ///< \f$I_r\f$ Measured current, real component
        II, ///< \f$I_i\f$ Measured current, imaginary component
        VR, ///< \f$V_r\f$ Terminal voltage, real component
        VI, ///< \f$V_i\f$ Terminal voltage, imaginary component
      };

      enum class OoslenCouplingTerms : size_t
      {
      };

      /**
       * @brief OOSLEN is an out-of-step relay that trips a line.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ooslen : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename OoslenData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ooslen, OoslenData>;

        static constexpr auto X1 = static_cast<size_t>(OoslenInternalVariables::X1);
        static constexpr auto X2 = static_cast<size_t>(OoslenInternalVariables::X2);
        static constexpr auto X3 = static_cast<size_t>(OoslenInternalVariables::X3);
        static constexpr auto Y1 = static_cast<size_t>(OoslenInternalVariables::Y1);
        static constexpr auto Y2 = static_cast<size_t>(OoslenInternalVariables::Y2);
        static constexpr auto SB = static_cast<size_t>(OoslenInternalVariables::SB);
        static constexpr auto XB = static_cast<size_t>(OoslenInternalVariables::XB);
        static constexpr auto S  = static_cast<size_t>(OoslenInternalVariables::S);

        static constexpr auto IR = static_cast<size_t>(OoslenExternalVariables::IR);
        static constexpr auto II = static_cast<size_t>(OoslenExternalVariables::II);
        static constexpr auto VR = static_cast<size_t>(OoslenExternalVariables::VR);
        static constexpr auto VI = static_cast<size_t>(OoslenExternalVariables::VI);

        /// Smallest squared voltage and power of the zone comparison
        static constexpr RealT EPS_S = static_cast<RealT>(1.0e-6);

      public:
        static constexpr const auto& manifest = OOSLEN_MANIFEST;

        explicit Ooslen(const ModelDataT& data);
        ~Ooslen() override;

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

        __attribute__((always_inline)) inline ScalarT pickup(ScalarT p, ScalarT q, ScalarT ec2, ScalarT im2, size_t k) const;
        __attribute__((always_inline)) inline ScalarT timerRate(ScalarT started, ScalarT x, RealT time) const;

        RealT trip_{ZERO<RealT>};
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        IdxT  NoTrip_{0};
        IdxT  Type_{0};
        RealT Tcb_{static_cast<RealT>(0.05)};
        RealT Ang1_{static_cast<RealT>(80.0)};
        RealT Rf1_{static_cast<RealT>(0.06)};
        RealT Rr1_{static_cast<RealT>(0.02)};
        RealT Wt1_{static_cast<RealT>(0.06)};
        RealT T1_{static_cast<RealT>(0.02)};
        RealT Ang2_{static_cast<RealT>(80.0)};
        RealT Rf2_{static_cast<RealT>(0.09)};
        RealT Rr2_{static_cast<RealT>(0.04)};
        RealT Wt2_{static_cast<RealT>(0.10)};
        RealT T2_{static_cast<RealT>(0.03)};
        RealT Ang3_{static_cast<RealT>(80.0)};
        RealT Rf3_{static_cast<RealT>(0.12)};
        RealT Rr3_{static_cast<RealT>(0.06)};
        RealT Wt3_{static_cast<RealT>(0.15)};
        RealT T3_{static_cast<RealT>(0.03)};

        /// Derived from the parameters and the initial operating point
        RealT s_trip_{ZERO<RealT>};
        RealT s_outward_{ZERO<RealT>};
        RealT s_whole_{ZERO<RealT>};

        /// Angle and geometry of the zones
        std::array<RealT, 3> cos_{};
        std::array<RealT, 3> sin_{};
        std::array<RealT, 3> r_{};
        std::array<RealT, 3> c_{};
        std::array<RealT, 3> kappa_{};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
