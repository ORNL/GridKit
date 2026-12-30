/**
 * @file Wt1pb.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WT1PB controller model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT1PB/Wt1pbData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Wt1pb`.
      enum class Wt1pbInternalVariables : size_t
      {
        VTFILT, ///< \f$V_\mathrm{tfilt}\f$ Filtered terminal voltage
        VDIP,   ///< \f$V_\mathrm{dip}\f$ Lowest filtered voltage of the dip
        XT,     ///< \f$x_T\f$ Time since the start of the dip
        S,      ///< \f$s\f$ Power reduction flag
        XP,     ///< \f$x_P\f$ Power integrator (component base)
        PMECH,  ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Wt1pb`.
      enum class Wt1pbExternalVariables : size_t
      {
        VR, ///< \f$V_r\f$ Terminal voltage, real component
        VI, ///< \f$V_i\f$ Terminal voltage, imaginary component
      };

      enum class Wt1pbCouplingTerms : size_t
      {
      };

      /**
       * @brief WT1PB is the WECC pitch-control model WT1P_B of type 1 and type 2 wind turbines with active stall.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wt1pb : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Wt1pbData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wt1pb, Wt1pbData>;

        static constexpr auto VTFILT = static_cast<size_t>(Wt1pbInternalVariables::VTFILT);
        static constexpr auto VDIP   = static_cast<size_t>(Wt1pbInternalVariables::VDIP);
        static constexpr auto XT     = static_cast<size_t>(Wt1pbInternalVariables::XT);
        static constexpr auto S      = static_cast<size_t>(Wt1pbInternalVariables::S);
        static constexpr auto XP     = static_cast<size_t>(Wt1pbInternalVariables::XP);
        static constexpr auto PMECH  = static_cast<size_t>(Wt1pbInternalVariables::PMECH);

        static constexpr auto VR = static_cast<size_t>(Wt1pbExternalVariables::VR);
        static constexpr auto VI = static_cast<size_t>(Wt1pbExternalVariables::VI);

      public:
        static constexpr const auto& manifest = WT1PB_MANIFEST;

        explicit Wt1pb(const ModelDataT& data);
        ~Wt1pb() override;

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

        RealT pmech_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Tr_{static_cast<RealT>(0.02)};
        RealT Rmax_{static_cast<RealT>(0.1)};
        RealT Rmin_{static_cast<RealT>(-0.3)};
        RealT T_{static_cast<RealT>(0.1)};
        RealT Pmin_{static_cast<RealT>(0.3)};
        RealT Pset_{static_cast<RealT>(0.9)};
        RealT Vt1_{static_cast<RealT>(0.2)};
        RealT T1_{static_cast<RealT>(1.5)};
        RealT Vt2_{static_cast<RealT>(0.4)};
        RealT T2_{static_cast<RealT>(1.2)};
        RealT Vt3_{static_cast<RealT>(0.6)};
        RealT T3_{ONE<RealT>};
        RealT Vt4_{static_cast<RealT>(0.85)};
        RealT T4_{static_cast<RealT>(0.8)};

        /// Derived from the parameters and the initial operating point
        RealT s_power_{ZERO<RealT>};
        RealT P0_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
